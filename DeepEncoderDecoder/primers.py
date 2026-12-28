"""Add primers to encoded strands, or trim them from sequencing reads.

  python primers.py add strands.csv strands_with_primers.txt
  python primers.py trim reads.txt trimmed_reads.txt

Trimming tolerates errors in the primers, and turns reverse-complement reads
back to the forward direction.
"""
import argparse
import csv

# The same primers as in indexr_primer.py
FRONT_PRIMER = "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"
BACK_PRIMER = "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC"
STRAND_LENGTH = 140
MAX_PRIMER_EDITS = 10
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def load_reads(path):
    """Plain text (one read per line), FASTQ, or FASTA with one line per sequence."""
    with open(path) as f:
        lines = [line.strip() for line in f]
    if lines and lines[0].startswith("@"):
        return lines[1::4]
    return [x for x in lines if x and not x.startswith(">")]


class PrimerFinder:
    """Finds the best approximate match of a pattern in a read (Myers' bit-parallel edit distance)."""

    def __init__(self, pattern):
        self.size = len(pattern)
        self.mask = (1 << self.size) - 1
        self.top = 1 << (self.size - 1)
        self.positions = {b: sum(1 << i for i, c in enumerate(pattern) if c == b) for b in "ACGT"}

    def find(self, text):
        """Return (edits, position just after the match). The earliest of equally good matches wins."""
        mask, top = self.mask, self.top
        pv, mv, score = mask, 0, self.size
        best = (score, 0)
        for i, c in enumerate(text, 1):
            eq = self.positions.get(c, 0)
            xv = eq | mv
            xh = (((eq & pv) + pv) ^ pv) | eq
            ph = mv | (~(xh | pv) & mask)
            mh = pv & xh
            if ph & top:
                score += 1
            elif mh & top:
                score -= 1
            ph = (ph << 1) & mask
            mh = (mh << 1) & mask
            pv = mh | (~(xv | ph) & mask)
            mv = ph & xv
            if score < best[0]:
                best = (score, i)
        return best


FRONT_FINDER = PrimerFinder(FRONT_PRIMER)
BACK_FINDER = PrimerFinder(BACK_PRIMER[::-1])       # searched from the end of the read


def trim_read(read):
    """Return the strand between the primers, in the forward direction, or None if the front primer is missing."""
    options = []
    for seq in (read, reverse_complement(read)):
        front_edits, start = FRONT_FINDER.find(seq)
        back_edits, from_end = BACK_FINDER.find(seq[::-1])
        options.append((front_edits + back_edits, front_edits, back_edits, start, len(seq) - from_end, seq))
    # The inner halves of the two primers are reverse complements of each other, so a primer can be found in
    # both directions. The better total match gives the direction.
    _, front_edits, back_edits, start, end, seq = min(options)
    if front_edits > MAX_PRIMER_EDITS:
        return None
    if back_edits > MAX_PRIMER_EDITS or end <= start:
        end = start + STRAND_LENGTH
    return seq[start:end] or None


def trim_reads(reads):
    trimmed = [t for t in map(trim_read, reads) if t]
    print(f"primers trimmed from {len(trimmed)} of {len(reads)} reads")
    return trimmed


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=["add", "trim"])
    p.add_argument("input", help="add: barcode,sequence CSV file. trim: reads as plain text, FASTQ or FASTA")
    p.add_argument("output", help="text file to write, one sequence per line")
    a = p.parse_args()
    if a.command == "add":
        with open(a.input, newline="") as f:
            result = [FRONT_PRIMER + row["sequence"] + BACK_PRIMER for row in csv.DictReader(f)]
    else:
        result = trim_reads(load_reads(a.input))
    with open(a.output, "w") as f:
        f.writelines(x + "\n" for x in result)
