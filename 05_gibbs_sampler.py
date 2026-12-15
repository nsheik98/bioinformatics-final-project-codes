import sys
import numpy as np

RESTARTS = 20
SWEEPS = 200
PSEUDOCOUNT = 1
SEED = 1

BASES = "ACGT"
INDEX = {b: i for i, b in enumerate(BASES)}


def read_fasta(path):
    seqs, current = [], []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current:
                    seqs.append("".join(current))
                current = []
            elif line:
                current.append(line.upper())
    if current:
        seqs.append("".join(current))
    return seqs


def encode(seq):
    rng = np.random.default_rng(0)
    return np.array([INDEX.get(b, rng.integers(4)) for b in seq], dtype=np.int8)


def windows(encoded, w):
    return np.lib.stride_tricks.sliding_window_view(encoded, w)


def build_pssm(sites, w, background):
    counts = np.full((4, w), PSEUDOCOUNT, dtype=float)
    for site in sites:
        counts[site, np.arange(w)] += 1
    probs = counts / counts.sum(axis=0)
    return np.log2(probs / background[:, None]), probs


def score_windows(win, pssm):
    return pssm[win, np.arange(win.shape[1])].sum(axis=1)


def run_once(all_windows, w, background, rng):
    n = len(all_windows)
    cols = np.arange(w)
    positions = np.array([rng.integers(len(win)) for win in all_windows])
    counts = np.zeros((4, w))
    for i in range(n):
        counts[all_windows[i][positions[i]], cols] += 1
    for _ in range(SWEEPS):
        for k in range(n):
            counts[all_windows[k][positions[k]], cols] -= 1
            probs = (counts + PSEUDOCOUNT) / (n - 1 + 4 * PSEUDOCOUNT)
            pssm = np.log2(probs / background[:, None])
            scores = score_windows(all_windows[k], pssm)
            weights = np.exp2(scores - scores.max())
            positions[k] = rng.choice(len(weights), p=weights / weights.sum())
            counts[all_windows[k][positions[k]], cols] += 1
    sites = [all_windows[i][positions[i]] for i in range(n)]
    pssm, probs = build_pssm(sites, w, background)
    total = float(sum(pssm[site, cols].sum() for site in sites))
    return total, positions, probs


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit("Usage: python3 05_gibbs_sampler.py MOTIF_SEQS.fa BACKGROUND_SEQS.fa WIDTH")
    fg_file, bg_file, w = sys.argv[1], sys.argv[2], int(sys.argv[3])

    seqs = read_fasta(fg_file)
    bg_seq = "".join(read_fasta(bg_file))
    background = np.array([bg_seq.count(b) for b in BASES], dtype=float)
    background /= background.sum()
    print(f"{len(seqs)} seqs, width {w}")
    print("bg freqs: " + ", ".join(f"{b}={p:.2f}" for b, p in zip(BASES, background)))

    all_windows = [windows(encode(s), w) for s in seqs]
    rng = np.random.default_rng(SEED)
    runs = []
    for r in range(RESTARTS):
        total, positions, probs = run_once(all_windows, w, background, rng)
        consensus = "".join(BASES[i] for i in probs.argmax(axis=0))
        runs.append((total, positions, probs, consensus))
        print(f"restart {r + 1}: {total:.1f} {consensus}")

    with open("gibbs_runs.csv", "w") as f:
        f.write("restart,score,consensus\n")
        for i, (total, _, _, cons) in enumerate(runs, 1):
            f.write(f"{i},{total:.2f},{cons}\n")

    best_total, best_pos, best_probs, best_cons = max(runs, key=lambda x: x[0])
    same = sum(1 for r in runs if r[3] == best_cons)
    print(f"\nbest: {best_cons} ({best_total:.1f}), {same}/{RESTARTS} restarts")

    with open("gibbs_motif.meme", "w") as f:
        f.write("MEME version 4\n\nALPHABET= ACGT\n\nstrands: +\n\n")
        f.write("Background letter frequencies\n")
        f.write(" ".join(f"{b} {p:.3f}" for b, p in zip(BASES, background)) + "\n\n")
        f.write(f"MOTIF gibbs_{best_cons}\n")
        f.write(f"letter-probability matrix: alength= 4 w= {w} nsites= {len(seqs)} E= 0\n")
        for col in best_probs.T:
            f.write(" ".join(f"{p:.4f}" for p in col) + "\n")
    with open("gibbs_sites.fasta", "w") as f:
        for i, (s, p) in enumerate(zip(seqs, best_pos), 1):
            f.write(f">site{i}_pos{p + 1}\n{s[p:p + w]}\n")
    print("wrote gibbs_motif.meme, gibbs_sites.fasta, gibbs_runs.csv")
