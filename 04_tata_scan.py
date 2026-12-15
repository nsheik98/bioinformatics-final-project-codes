import sys, math
import pandas as pd
from scipy.stats import fisher_exact

COUNTS = {"A": [16, 352, 3, 354, 268, 360, 222],
          "C": [46, 0, 10, 0, 0, 3, 2],
          "G": [18, 2, 2, 5, 0, 20, 44],
          "T": [309, 35, 374, 30, 121, 6, 121]}
W, PSEUDO, BG, UPSTREAM = 7, 1, 0.25, 100
N = [sum(COUNTS[b][i] for b in "ACGT") for i in range(W)]
PSSM = {b: [math.log2(((COUNTS[b][i] + PSEUDO) / (N[i] + 4 * PSEUDO)) / BG) for i in range(W)] for b in "ACGT"}
BEST = sum(max(PSSM[b][i] for b in "ACGT") for i in range(W))

def read_fasta(path):
    recs, name = [], None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split("|")[0]
        elif line:
            recs.append((name, line.upper()))
    return recs

def best_window(seq):
    scores = [(sum(PSSM[seq[j + i]][i] if seq[j + i] in "ACGT" else -99 for i in range(W)), j)
              for j in range(len(seq) - W + 1)]
    score, j = max(scores)
    return seq[j:j + W], score, j - UPSTREAM

if len(sys.argv) != 4:
    sys.exit("Usage: python3 04_tata_scan.py DOWN.fa UP.fa BACKGROUND.fa")
rows = []
for label, path in zip(["down", "up", "background"], sys.argv[1:4]):
    for gene, seq in read_fasta(path):
        win, sc, pos = best_window(seq)
        rows.append(dict(set=label, gene=gene, window=win, score=sc, start=pos))
d = pd.DataFrame(rows)
d.to_csv("tata_scan.csv", index=False)
print(f"max score: {BEST:.2f}")
for frac in (0.7, 0.8, 0.9):
    cut = frac * BEST
    n = {s: int((d[d.set == s].score >= cut).sum()) for s in ("down", "up", "background")}
    tot = {s: int((d.set == s).sum()) for s in n}
    def fe(a, b):
        o, p = fisher_exact([[n[a], tot[a] - n[a]], [n[b], tot[b] - n[b]]])
        return f"OR {o:.2f}, p = {p:.3f}"
    print(f"\n{int(frac*100)}% cutoff ({cut:.2f}): {n}")
    print("down vs bg:", fe("down", "background"))
    print("up vs bg:", fe("up", "background"))
    print("down vs up:", fe("down", "up"))
