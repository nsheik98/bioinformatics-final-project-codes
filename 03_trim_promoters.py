import sys

UPSTREAM = 100
DOWNSTREAM = 50
LENGTH = UPSTREAM + DOWNSTREAM

if len(sys.argv) != 3:
    sys.exit("Usage: python3 03_trim_promoters.py BIOMART_FASTA OUTPUT_FASTA")
infile, outfile = sys.argv[1], sys.argv[2]

records, header, chunks = [], None, []
with open(infile) as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header, chunks = line[1:], []
        else:
            chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks)))

seen_genes = set()
kept = skipped_unavailable = skipped_short = skipped_duplicate = 0
with open(outfile, "w") as out:
    for header, seq in records:
        gene_id = header.split("|")[0]
        if "unavailable" in seq.lower():
            skipped_unavailable += 1
            continue
        if len(seq) < LENGTH:
            skipped_short += 1
            continue
        if gene_id in seen_genes:
            skipped_duplicate += 1
            continue
        seen_genes.add(gene_id)
        out.write(f">{header}\n{seq[:LENGTH].upper()}\n")
        kept += 1

print(f"read {len(records)} seqs from {infile}")
print(f"wrote {kept} x {LENGTH} bp to {outfile}")
print(f"skipped: {skipped_unavailable} unavailable, {skipped_short} short, {skipped_duplicate} duplicate gene")
