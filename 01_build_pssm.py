import math
import random

counts = {
    "A": [16, 352,   3, 354, 268, 360, 222],
    "C": [46,   0,  10,   0,   0,   3,   2],
    "G": [18,   2,   2,   5,   0,  20,  44],
    "T": [309, 35, 374,  30, 121,   6, 121],
}

BASES = ["A", "C", "G", "T"]
motif_length = len(counts["A"])
PSEUDOCOUNT = 1
BACKGROUND = 0.25


def counts_to_probabilities(counts):
    probs = {b: [] for b in BASES}
    for pos in range(motif_length):
        column_total = sum(counts[b][pos] for b in BASES)
        for b in BASES:
            p = (counts[b][pos] + PSEUDOCOUNT) / (column_total + 4 * PSEUDOCOUNT)
            probs[b].append(p)
    return probs


def probabilities_to_pssm(probs):
    pssm = {b: [] for b in BASES}
    for b in BASES:
        for p in probs[b]:
            pssm[b].append(math.log2(p / BACKGROUND))
    return pssm


def information_content(probs):
    ic = []
    for pos in range(motif_length):
        H = 0.0
        for b in BASES:
            p = probs[b][pos]
            if p > 0:
                H -= p * math.log2(p)
        ic.append(2 - H)
    return ic


def score_kmer(kmer, pssm):
    total = 0.0
    for pos, base in enumerate(kmer):
        total += pssm[base][pos]
    return total


def scan_sequence(sequence, pssm):
    sequence = sequence.upper()
    results = []
    for start in range(len(sequence) - motif_length + 1):
        kmer = sequence[start:start + motif_length]
        if any(base not in BASES for base in kmer):
            continue
        results.append((start + 1, kmer, score_kmer(kmer, pssm)))
    return results


def reverse_complement(seq):
    pairs = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
    return "".join(pairs[b] for b in reversed(seq.upper()))


def write_sequences_for_weblogo(counts, filename="tbp_sites_for_weblogo.fasta"):
    columns = []
    for pos in range(motif_length):
        column = []
        for b in BASES:
            column += [b] * counts[b][pos]
        random.shuffle(column)
        columns.append(column)
    n_seqs = len(columns[0])
    with open(filename, "w") as f:
        for i in range(n_seqs):
            f.write(f">site{i + 1}\n")
            f.write("".join(columns[pos][i] for pos in range(motif_length)) + "\n")
    return filename, n_seqs


def print_matrix(title, matrix, decimals=2):
    print(title)
    print("      " + "".join(f"{pos + 1:>8}" for pos in range(motif_length)))
    for b in BASES:
        print(f"  {b}   " + "".join(f"{v:>8.{decimals}f}" for v in matrix[b]))
    print()


if __name__ == "__main__":
    random.seed(1)

    probs = counts_to_probabilities(counts)
    print_matrix("probabilities (pseudocount 1)", probs)

    pssm = probabilities_to_pssm(probs)
    print_matrix("PSSM (log2 odds, bg 0.25)", pssm)

    ic = information_content(probs)
    print("IC (bits)")
    for pos, value in enumerate(ic, start=1):
        print(f"pos {pos}: {value:.2f}")
    print(f"total: {sum(ic):.2f}\n")

    consensus = "".join(max(BASES, key=lambda b: pssm[b][pos]) for pos in range(motif_length))
    max_score = sum(max(pssm[b][pos] for b in BASES) for pos in range(motif_length))
    min_score = sum(min(pssm[b][pos] for b in BASES) for pos in range(motif_length))
    print(f"consensus: {consensus}")
    print(f"max score: {max_score:.2f}, min score: {min_score:.2f}\n")

    fasta, n = write_sequences_for_weblogo(counts)
    print(f"wrote {n} seqs to {fasta}\n")

    test_seq = "GCGCGGCTGCAGGCGCTATAAAAGGCGCCGTCGACGCGTGCAGCTCGCCATG"
    threshold = 0.8 * max_score
    print(f"test seq ({len(test_seq)} bp), threshold {threshold:.2f}")
    hits = []
    for strand, seq in [("+", test_seq), ("-", reverse_complement(test_seq))]:
        for start, kmer, score in scan_sequence(seq, pssm):
            if score >= threshold:
                hits.append((strand, start, kmer, score))
    for strand, start, kmer, score in hits:
        print(f"hit {strand} {start} {kmer} {score:.2f}")
    if not hits:
        print("no hits")

    with open("scan_scores.tsv", "w") as f:
        f.write("position\tkmer\tscore\n")
        for start, kmer, score in scan_sequence(test_seq, pssm):
            f.write(f"{start}\t{kmer}\t{score:.3f}\n")
    print("\nwrote scan_scores.tsv")
