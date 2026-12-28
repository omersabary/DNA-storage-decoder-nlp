"""Decode sequencing reads back to the original file.

Steps: error-tolerant clustering by barcode, CPL reconstruction, then the
two-layer error correction in decoder.py. Reads that still have primers, or
that may be reverse complements, need --trim-primers. Without it, reads must
start at the barcode and be in the forward direction. Only the barcode column
of the strands CSV is used, never the sequences.
"""
import argparse
import csv
import glob
import os
import shutil
import subprocess
import sys

from primers import load_reads, trim_reads

HERE = os.path.dirname(os.path.abspath(__file__))
PAYLOAD = 128
AMBIGUOUS = -1


def cluster_reads(reads, barcodes):
    """Group reads by barcode, allowing one edit when only one barcode fits. Returns {row: [payload]}."""
    exact = {b: i for i, b in enumerate(barcodes)}
    substitution, deletion, insertion = {}, {}, {}

    def put(table, key, row):
        table[key] = row if table.get(key, row) == row else AMBIGUOUS

    for code, row in exact.items():
        for p in range(len(code)):
            put(deletion, code[:p] + code[p + 1:], row)
            for base in "ACGT":
                if base != code[p]:
                    put(substitution, code[:p] + base + code[p + 1:], row)
                put(insertion, code[:p] + base + code[p:], row)

    clusters, unassigned = {}, 0
    n = len(barcodes[0])
    for read in reads:
        row, cut = exact.get(read[:n]), n
        if row is None:
            found = {}
            for table, length in ((substitution, n), (deletion, n - 1), (insertion, n + 1)):
                candidate = table.get(read[:length])
                if candidate is not None:
                    found.setdefault(candidate, length)
            if len(found) != 1 or AMBIGUOUS in found:
                unassigned += 1
                continue
            (row, cut), = found.items()
        if read[cut:]:
            clusters.setdefault(row, []).append(read[cut:])
    print(f"clusters: {len(clusters)} of {len(barcodes)}, unassigned reads: {unassigned} of {len(reads)}")
    return clusters


def run_cpl(clusters):
    """Reconstruct one payload per cluster with the CPL algorithm in ../CPL."""
    build = os.path.join(HERE, "build")
    shutil.rmtree(build, ignore_errors=True)
    os.makedirs(build)
    program = os.path.join(build, "cpl")
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3", "-w", "-o", program]
                   + sorted(glob.glob(os.path.join(HERE, "..", "CPL", "*.cpp"))), check=True)
    rows = sorted(clusters)
    clusters_file = os.path.join(build, "clusters.txt")
    with open(clusters_file, "w") as f:
        for row in rows:
            # CPL expects a header with the true strand. It is unknown, so a dummy of the same length is given.
            f.write("A" * PAYLOAD + "\n" + "*" * 18 + "\n" + "\n".join(clusters[row]) + "\n\n\n")
    subprocess.run([program, clusters_file, build], stdout=subprocess.DEVNULL, check=True)
    result = {}
    for name in ("fail", "success"):
        with open(os.path.join(build, f"output-results-{name}.txt")) as f:
            lines = f.read().split("\n")
        for k in range(0, len(lines) - 4, 5):
            result[rows[int(lines[k].split(":")[1]) - 1]] = lines[k + 2].strip()
    return result


def error_correct(payloads, output, fractions):
    from decoder import decoder
    from syndrome_table import SyndromeTable
    for stale in ("c2_decoding_out.bin", "c1_decoding_out.bin"):
        if os.path.exists(stale):
            os.remove(stale)
    d = decoder(*fractions)
    d.data, d.erasures_lines = [], []
    for row in range(d.block_size):
        payload = payloads.get(row, "")
        if len(payload) == PAYLOAD:
            d.data.append(payload)
        else:
            d.data.append("A" * PAYLOAD)
            d.erasures_lines.append(row)
    d.generate_erasure_files_for_codec()
    d.convert_data_to_binary_in_format_for_c2_decoding("H_matrix_identity.npy")
    d.perform_c2_dec()
    d.syn_dic = SyndromeTable()
    d.get_syndromes_dict_after_c2_decoding()
    d.convert_binary_from_c2_decoding()
    d.convert_from_gc_content()
    d.convert_data_to_binary_in_format_for_c1_decoding()
    d.perform_c1_dec()
    d.convert_binary_from_c1_decoding()
    d.convert_binary_from_c1_decoding_data_B()
    d.convert_result_to_binary(output)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("reads", help="reads: plain text (one per line), FASTQ, or FASTA with one line per sequence")
    p.add_argument("strands", help="barcode,sequence CSV file written by encoder.py")
    p.add_argument("output", help="decoded file to write")
    p.add_argument("--fractions", type=float, nargs=3, default=(0.20, 0.055, 0.065),
                   metavar=("ERASURE", "SUBSTITUTION", "ALMOST_CORRECT"), help="must match the encoder")
    p.add_argument("--trim-primers", action="store_true",
                   help="trim primers (errors allowed) and turn reverse-complement reads forward")
    a = p.parse_args()
    reads = load_reads(a.reads)
    if a.trim_primers:
        reads = trim_reads(reads)
    with open(a.strands, newline="") as f:
        barcodes = sorted(row["barcode"] for row in csv.DictReader(f))
    output = os.path.abspath(a.output)
    os.chdir(HERE)
    try:
        error_correct(run_cpl(cluster_reads(reads, barcodes)), output, a.fractions)
    except (RuntimeError, TypeError) as e:
        sys.exit(f"DECODING FAILED: {e}")
    print("decoded file written to " + output)
