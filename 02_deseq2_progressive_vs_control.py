import sys
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference

counts_file, pheno_file, mart_file = sys.argv[1:4]
MS_GROUPS = ["PPMS", "SPMS"]
N_SET = 200
SEED = 1

c = pd.read_csv(counts_file, sep="\t", index_col=0)
chrom = c["Chr"].str.split(";").str[0]
main = [f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]]
on_main = chrom.isin(main) & ~c["Chr"].str.contains("_")
c = c.drop(columns=["Chr", "Start", "End", "Strand", "Length"])

p = pd.read_csv(pheno_file, sep="\t")
p["Sample_ID"] = p["Sample_ID"].str.strip()
p = p.set_index("Sample_ID")
p = p[p["Group"].isin(MS_GROUPS + ["Control"])].copy()
p["cond"] = np.where(p["Group"] == "Control", "CTL", "MS")
print("Samples:", p["cond"].value_counts().to_dict())

x = c.loc[on_main, p.index]
x = x[(x >= 10).sum(axis=1) >= 3]
print("Genes tested:", len(x))

inf = DefaultInference(n_cpus=2)
dds = DeseqDataSet(counts=x.T, metadata=p[["cond"]], design="~cond",
                   inference=inf, quiet=True)
dds.deseq2()
st = DeseqStats(dds, contrast=["cond", "MS", "CTL"], inference=inf, quiet=True)
st.summary()
res = st.results_df
res.to_csv("Progressive_vs_CTL_DESeq2_all.csv")
sig = res[res.padj < 0.05]
print("padj < 0.05: down", (sig.log2FoldChange < 0).sum(),
      "up", (sig.log2FoldChange > 0).sum())

m = pd.read_csv(mart_file, sep="\t", dtype=str).dropna()
m.columns = ["ensembl", "symbol", "chr"]
m = m[m["chr"].isin([str(i) for i in range(1, 23)] + ["X", "Y"])]
m = m.drop_duplicates(["ensembl", "symbol"])
m = m[~m["symbol"].duplicated(keep=False)]
res["ensembl"] = res.index.map(m.set_index("symbol")["ensembl"])

ms_cols = p.index[p.cond == "MS"]
ct_cols = p.index[p.cond == "CTL"]
zero_group = (c.loc[res.index, ms_cols].sum(axis=1) == 0) | (c.loc[res.index, ct_cols].sum(axis=1) == 0)
r = res[~zero_group & res.ensembl.notna() & res.padj.notna() & (res.baseMean >= 20)]
sig = r[r.padj < 0.05]
print("After filters:", len(r), "genes; down", (sig.log2FoldChange < 0).sum(),
      "up", (sig.log2FoldChange > 0).sum())

down = sig[sig.log2FoldChange < 0].sort_values("stat").head(N_SET)
up = sig[sig.log2FoldChange > 0].sort_values("stat", ascending=False).head(N_SET)
lo, hi = np.percentile(pd.concat([down, up]).baseMean, [10, 90])
pool = r[(r.padj > 0.5) & (r.log2FoldChange.abs() < 0.2) & r.baseMean.between(lo, hi)]
bg = pool.sample(N_SET, random_state=SEED)

for name, t in [("down", down), ("up", up), ("background", bg)]:
    t.to_csv(f"Progressive_vs_CTL_{name}.csv")
    with open(f"Progressive_vs_CTL_{name}_ids.txt", "w") as f:
        f.write("\n".join(t.ensembl) + "\n")
print("Top down:", list(down.index[:8]))
print("Top up:", list(up.index[:8]))
print("Wrote gene sets and ID lists")
