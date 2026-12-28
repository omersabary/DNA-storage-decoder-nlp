# Genesis 1 and Al-Fatiha in 432 DNA strands

| File | Contents |
|---|---|
| `genesis_1_and_al_fatiha.txt` | The original text (8,604 bytes, UTF-8: English, Hebrew, Arabic) |
| `genesis_strands_432.csv` | The 432 encoded strands, as `barcode,sequence` |

## Strand layout

Each strand is 140 nt, with no primers:

| Bases | Length | Contents |
|---|---|---|
| 1-11 | 11 | Index, from `DeepEncoderDecoder/indices.txt` (the first 432, sorted) |
| 12 | 1 | Spacer, `G` or `T` |
| 13-140 | 128 | Data and parity |

The `barcode` column is the first 12 bases (index and spacer).

## Settings

| Setting | Value | Original repository |
|---|---|---|
| Block size (strands) | 432 | 55,000 |
| Erasure fraction | 0.20 | 0.04 |
| Substitution fraction | 0.055 | 0.0075 |
| Almost-correct fraction | 0.065 | 0.016 |

432 is the smallest block that holds this text at these fractions. The encoder and decoder must use the same
settings. The block size is `self.block_size` in `encoder.py` and `decoder.py`. The fractions are the defaults
of `encode()`, and the `--fractions` option of `decode_reads.py`.

## Setup

You need Python 3 (tested with 3.11) and a C++17 compiler. Commands run from the repository's main folder.
The compiler is `g++` unless you set `CXX`.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements-codec.txt
```

## How the strands were encoded

```bash
.venv/bin/python DeepEncoderDecoder/encoder.py genesis_432/genesis_1_and_al_fatiha.txt --csv strands.csv
```

This reproduces `genesis_strands_432.csv` exactly. The encoder:

1. Turns the file into bits and pads them to fill the block.
2. Adds the first Reed-Solomon code (C1) down the columns of the block.
3. Maps bits to bases with the tables in `gc_maps.py`, which balance GC content.
4. Adds the second code (C2), which protects a 16-symbol syndrome of every strand.
5. Puts an index and a spacer in front of each strand.

## How to decode

```bash
.venv/bin/python DeepEncoderDecoder/decode_reads.py reads.txt genesis_432/genesis_strands_432.csv decoded.txt
```

`reads.txt` can be plain text with one read per line, or FASTQ. **Reads must be trimmed so they start at the
index, and be in the forward direction.** Only the barcodes are taken from the CSV file, not the sequences.
The decoder:

1. Clusters reads by barcode, accepting one error when only one barcode fits. The exact matching in `binning.py`
   discards most reads at high error rates.
2. Reconstructs each cluster with the CPL algorithm in `CPL/`.
3. Treats missing or wrong-length strands as erasures and corrects the rest with C2, then C1.

It can repair the block while `missing strands + 2 x wrong strands` stays within 193. If it cannot, it stops
with `DECODING FAILED`.

## Try it with simulated noise

```bash
.venv/bin/python DeepEncoderDecoder/simulate_reads.py genesis_432/genesis_strands_432.csv reads.txt --coverage 20 --seed 1
.venv/bin/python DeepEncoderDecoder/decode_reads.py reads.txt genesis_432/genesis_strands_432.csv decoded.txt
cmp decoded.txt genesis_432/genesis_1_and_al_fatiha.txt && echo "recovered exactly"
```

The default noise is 5% deletions, 4% substitutions, 1% insertions, 0.5% long deletions and 5% of strands lost.

## Encoding another file

Set `self.block_size` in both `encoder.py` and `decoder.py`. If it is too small, the encoder stops with
`ERROR - file is too big`. At these fractions, each strand holds about 20 bytes of the file. The upper limit is
55,000 strands.
