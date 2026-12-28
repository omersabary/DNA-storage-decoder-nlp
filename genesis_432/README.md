# Genesis 1 and Al-Fatiha in 432 DNA strands

| File | Contents |
|---|---|
| `genesis_1_and_al_fatiha.txt` | The original text (8,604 bytes, UTF-8: English, Hebrew, Arabic) |
| `genesis_strands_432.csv` | The 432 encoded strands without primers, as `barcode,sequence` |
| `genesis_strands_432_with_primers.txt` | The same strands in the same order, with primers, one per line (207 nt each) |

## Strand layout

Without primers, each strand is 140 nt:

| Bases | Length | Contents |
|---|---|---|
| 1-11 | 11 | Index, from `DeepEncoderDecoder/indices.txt` (the first 432, sorted) |
| 12 | 1 | Spacer, `G` or `T` |
| 13-140 | 128 | Data and parity |

The `barcode` column is the first 12 bases (index and spacer).

With primers, each strand is 207 nt: front primer, the 140 nt above, back primer. The primers are the ones in
`indexr_primer.py`:

| Primer | Length | Sequence |
|---|---|---|
| Front | 33 | `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG` |
| Back | 34 | `CTGTCTCTTATACACATCTCCGAGCCCACGAGAC` |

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

## Error tolerance

The fractions set how many of the 432 strands can be missing or wrong after reconstruction. The code is designed
to correct all of these at the same time:

| Fraction | Value | Strands | What it covers |
|---|---|---|---|
| Erasure | 0.20 | 87 | Strands that are missing |
| Substitution | 0.055 | 24 | Strands with more than 3 substitution errors |
| Almost-correct | 0.065 | 29 | Strands with 1 to 3 substitution errors |

One kind can be traded for another, as long as both limits hold:
- `missing + 2 x (all wrong strands) <= 193`
- `missing + 2 x (strands with more than 3 errors) <= 135`

In simulation, the text was recovered at coverage 20 with these error rates per base: 5% deletions,
4% substitutions, 1% insertions and 0.5% long deletions, with 5% of strands lost.

## Code rate

The text is 8,604 bytes = 68,832 bits. A base can hold at most 2 bits, so rate = bits / (2 x bases).

| Counting | Bases | Bits per base | Code rate |
|---|---|---|---|
| **Total: whole strand, without primers (140 nt)** | 60,480 | **1.138** | **0.569** |
| Data and parity only (128 nt) | 55,296 | 1.245 | 0.622 |
| Including primers (207 nt) | 89,424 | 0.770 | 0.385 |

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

The primers were then added with:

```bash
.venv/bin/python DeepEncoderDecoder/primers.py add strands.csv strands_with_primers.txt
```

## How to decode

### Reads that still have primers

This is the normal case for sequencing data. Add `--trim-primers`:

```bash
.venv/bin/python DeepEncoderDecoder/decode_reads.py reads.txt genesis_432/genesis_strands_432.csv decoded.txt --trim-primers
```

`reads.txt` can be plain text with one read per line, FASTQ, or FASTA with one line per sequence. The CSV file is
the one **without** primers. Only its barcodes are used, not the sequences.

The trimmer:
- finds each primer with up to 10 errors (substitutions, insertions or deletions);
- turns reverse-complement reads back to the forward direction;
- drops reads where the front primer cannot be found;
- keeps 140 bases after the front primer when only the back primer cannot be found.

To only trim, and look at the result:

```bash
.venv/bin/python DeepEncoderDecoder/primers.py trim reads.txt trimmed_reads.txt
```

If you use other primers, change `FRONT_PRIMER` and `BACK_PRIMER` at the top of `primers.py`.

### Reads that are already trimmed

Leave out `--trim-primers`. Reads must then start at the index and be in the forward direction.

### What the decoder does

1. Trims the primers, if asked to.
2. Clusters reads by barcode, accepting one error when only one barcode fits. The exact matching in `binning.py`
   discards most reads at high error rates.
3. Reconstructs each cluster with the CPL algorithm in `CPL/`.
4. Treats missing or wrong-length strands as erasures and corrects the rest with C2, then C1.

If there are more errors than the code can correct, it stops with `DECODING FAILED`.

## Try it with simulated noise

This makes noisy reads with primers, half of them reverse complements, and decodes them:

```bash
.venv/bin/python DeepEncoderDecoder/simulate_reads.py genesis_432/genesis_strands_432_with_primers.txt reads.txt --coverage 20 --reverse 0.5 --seed 1
.venv/bin/python DeepEncoderDecoder/decode_reads.py reads.txt genesis_432/genesis_strands_432.csv decoded.txt --trim-primers
cmp decoded.txt genesis_432/genesis_1_and_al_fatiha.txt && echo "recovered exactly"
```

## Encoding another file

Set `self.block_size` in both `encoder.py` and `decoder.py`. If it is too small, the encoder stops with
`ERROR - file is too big`. At these fractions, each strand holds about 20 bytes of the file. The upper limit is
55,000 strands.
