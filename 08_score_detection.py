import re, sys, math
import pandas as pd

if len(sys.argv) != 7:
    sys.exit("Usage: python3 08_score_detection.py SET tata_scan.csv PROMOTERS.fa GIBBS_DIR MEME_XML MOTIF_NUMBER")
gset, scan_csv, prom_fa, gdir, meme_xml, k = sys.argv[1:7]
k = int(k)
UPSTREAM, W_REF = 100, 7
BEST = 11.8015895518746

scan = pd.read_csv(scan_csv)
ref = scan[(scan.set == gset) & (scan.score >= 0.8 * BEST)]
ref = dict(zip(ref.gene, ref.start))

def score(sites, w):
    correct = [(g, p) for g, p in sites if g in ref and min(p + w, ref[g] + W_REF) - max(p, ref[g]) >= 4]
    found = {g for g, _ in correct}
    return len(found), len(ref), len(correct), len(sites)

ids = [l[1:].split("|")[0].strip() for l in open(prom_fa) if l.startswith(">")]
pos = [int(l.strip().split("_pos")[1]) - (UPSTREAM + 1) for l in open(f"{gdir}/gibbs_sites.fasta") if l.startswith(">")]
runs = pd.read_csv(f"{gdir}/gibbs_runs.csv")
gcons = runs.loc[runs.score.idxmax(), "consensus"]
gw = len(gcons)

x = open(meme_xml).read()
seqname = dict(re.findall(r'<sequence id="(sequence_\d+)" name="([^"]+)"', x))
m = re.split(r"<motif id=", x)[k]
attr = dict(re.findall(r'(\w+)="([^"]*)"', m.split(">")[0]))
msites = [(seqname[s].split("|")[0], int(p) - UPSTREAM)
          for s, p in re.findall(r'<contributing_site sequence_id="(sequence_\d+)" position="(\d+)"', m)]

print(f"{gset}: {len(ref)} TATA+ promoters")
for name, cons, sites, w in [("Gibbs sampler", gcons, list(zip(ids, pos)), gw),
                             ("MEME ZOOPS", attr["name"], msites, int(attr["width"]))]:
    f, n, c, s = score(sites, w)
    print(f"{name}: {cons}, found {f}/{n} ({f/n:.0%}), {s} sites, precision {c/s:.1%}")
