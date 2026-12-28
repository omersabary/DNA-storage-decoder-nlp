"""Simulate noisy sequencing reads from encoded strands (default: high error rates, coverage 20)."""
import argparse
import csv
import random

LONG_DELETIONS = ([2, 3, 4, 5], [0.72, 0.20, 0.079, 0.001])


def add_noise(strand, rng, p_del, p_sub, p_ins, p_long):
    out, i = [], 0
    while i < len(strand):
        x = rng.random()
        if x < p_del:
            i += 1
            continue
        x -= p_del
        if x < p_long:
            i += rng.choices(*LONG_DELETIONS)[0]
            continue
        x -= p_long
        if x < p_sub:
            out.append(rng.choice([b for b in "ACGT" if b != strand[i]]))
        elif x < p_sub + p_ins:
            out.append(rng.choice("ACGT") + strand[i])
        else:
            out.append(strand[i])
        i += 1
    return "".join(out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("strands", help="barcode,sequence CSV file")
    p.add_argument("output", help="reads file to write, one read per line")
    p.add_argument("--coverage", type=float, default=20)
    p.add_argument("--deletion", type=float, default=0.05)
    p.add_argument("--substitution", type=float, default=0.04)
    p.add_argument("--insertion", type=float, default=0.01)
    p.add_argument("--long-deletion", type=float, default=0.005)
    p.add_argument("--dropout", type=float, default=0.05, help="fraction of strands lost completely")
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args()
    rng = random.Random(a.seed)
    with open(a.strands, newline="") as f:
        strands = [row["sequence"] for row in csv.DictReader(f)]
    kept = [s for s in strands if rng.random() >= a.dropout]
    reads = [add_noise(rng.choice(kept), rng, a.deletion, a.substitution, a.insertion, a.long_deletion)
             for _ in range(round(a.coverage * len(strands)))]
    with open(a.output, "w") as f:
        f.writelines(r + "\n" for r in reads)
    print(f"{len(reads)} reads from {len(kept)} of {len(strands)} strands")
