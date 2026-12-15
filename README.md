# Code for: Gibbs sampling vs. EM (MEME ZOOPS) for TATA-box detection in progressive MS

Run the steps in order. Python 3.9 or newer.
Install: `pip install pydeseq2==0.7.0 pandas numpy scipy`

| Step | Script | What it does | Result |
|---|---|---|---|
| 1 | `01_build_pssm.py` | TBP PSSM from JASPAR MA0108.3 counts (pseudocount 1, bg 0.25), max score, consensus, test scan on a planted TATA box | Consensus TATAAAA, max 11.80, cutoffs 8.26 / 9.44 / 10.62 |
| 2 | `02_deseq2_progressive_vs_control.py` | PyDESeq2 on GSE214334 raw counts, progressive MS (PPMS + SPMS, n=8) vs control (n=7), gene filters, picks 200 down / 200 up / 200 background | 27,827 genes tested, 404 down and 2,132 up after filters, 3 gene lists |
| - | Ensembl BioMart (web) | Unspliced (Transcript), upstream flank 100, Ensembl Canonical, release 116 | Raw promoter files |
| 3 | `03_trim_promoters.py` | First 150 bp of each BioMart sequence (-100 to +50 around the TSS) | `down/up/background_promoters.fa` |
| 4 | `04_tata_scan.py` | PSSM scan, best window per promoter, Fisher's exact tests at 70/80/90% cutoffs | Table 1 (11 / 19 / 4 at 80%, ORs, p-values) |
| 5 | `05_gibbs_sampler.py` | Gibbs sampler, width 8, one site per promoter, bg base frequencies, 20 restarts x 200 sweeps, seed 1 | AGGAAGAG (down, 8/20), GGGGCGGC (up, 1/20) |
| 6 | `06_meme_zoops_tomtom.sh` | MEME ZOOPS (3 motifs, width 6-12, 1st-order Markov bg) + Tomtom vs JASPAR 2026. Run on the MEME Suite web server for the paper, this is the command-line version | Table 2 motifs, E-values, Tomtom matches |
| 7 | `07_meme_xml_to_meme.py` | meme.xml to MEME motif format for Tomtom | Tomtom input |
| 8 | `08_score_detection.py` | Sensitivity and precision of each method vs the reference TATA boxes (overlap >= 4 bp) | Table 3 (3/11 and 9/11 down, 0/19 and 19/19 up) |

Steps 1, 4, 5, 7 and 8 re-run on the project files and match the paper.

## How to run

Install the Python packages once:

```
pip install pydeseq2==0.7.0 pandas numpy scipy
```

Run everything from the folder that holds the scripts and data files.

### 1. Build the PSSM

```
python3 01_build_pssm.py
```

No inputs and no packages needed. Prints the PSSM, information content, consensus and best score, and scans a test sequence. Writes `tbp_sites_for_weblogo.fasta` and `scan_scores.tsv`.

### 2. Differential expression

```
python3 02_deseq2_progressive_vs_control.py \
    GSE214334_countmatrix_MJ.txt.gz \
    GSE214334_Phenodata_GEOsubmission.txt.gz \
    mart_gene_names.txt
```

`mart_gene_names.txt` is a BioMart export (Ensembl Genes 116, Human genes, no filters) with the attributes Gene stable ID, Gene name and Chromosome/scaffold name, in that order. Export as TSV with "Unique results only" ticked.

Writes `Progressive_vs_CTL_DESeq2_all.csv`, `Progressive_vs_CTL_{down,up,background}.csv` and `Progressive_vs_CTL_{down,up,background}_ids.txt`.

To compare PPMS only against control, set `MS_GROUPS = ["PPMS"]` near the top of the script.

### BioMart download

Paste each `_ids.txt` list into BioMart and download "Unspliced (Transcript)" sequences with an upstream flank of 100, the Ensembl Canonical filter, release 116.

### 3. Trim promoters

```
python3 03_trim_promoters.py biomart_down.txt down_promoters.fa
python3 03_trim_promoters.py biomart_up.txt up_promoters.fa
python3 03_trim_promoters.py biomart_background.txt background_promoters.fa
```

### 4. TATA scan

```
python3 04_tata_scan.py down_promoters.fa up_promoters.fa background_promoters.fa
```

The files must be given in this order (down, up, background). Prints the Fisher's exact tests at the 70, 80 and 90% cutoffs and writes `tata_scan.csv`.

### 5. Gibbs sampler

```
mkdir gibbs_down gibbs_up
cd gibbs_down
python3 ../05_gibbs_sampler.py ../down_promoters.fa ../background_promoters.fa 8
cd ../gibbs_up
python3 ../05_gibbs_sampler.py ../up_promoters.fa ../background_promoters.fa 8
cd ..
```

Arguments are the motif sequences, the background sequences and the motif width. The output file names are fixed (`gibbs_motif.meme`, `gibbs_sites.fasta`, `gibbs_runs.csv`), so each set runs in its own folder. Step 8 expects the folders `gibbs_down/` and `gibbs_up/`.

### 6. MEME ZOOPS and Tomtom

Needs the MEME Suite installed. The folder must also contain the three promoter files, `07_meme_xml_to_meme.py`, and `JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt` (from JASPAR).

```
cp gibbs_down/gibbs_motif.meme gibbs_down.meme
bash 06_meme_zoops_tomtom.sh
```

Results go to `meme_zoops_down/`, `meme_zoops_up/`, `meme_zoops_background/` and `tomtom_out/`.

### 7. Convert meme.xml

Step 6 calls this script itself. Run it by hand only for a `meme.xml` downloaded from the MEME web server:

```
python3 07_meme_xml_to_meme.py meme_zoops_down/meme.xml down_zoops.meme down_zoops
```

Arguments are the input file, the output file and a label added to each motif name.

### 8. Score detection

```
python3 08_score_detection.py down tata_scan.csv down_promoters.fa gibbs_down/ meme_zoops_down/meme.xml 1
python3 08_score_detection.py up tata_scan.csv up_promoters.fa gibbs_up/ meme_zoops_up/meme.xml 3
```

The last argument is the number of the MEME motif that Tomtom matched to TBP (1 for the down set, 3 for the up set).
