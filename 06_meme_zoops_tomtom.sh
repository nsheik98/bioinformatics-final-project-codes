#!/usr/bin/env bash
set -e
JASPAR=JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt

fasta-get-markov -m 1 -dna background_promoters.fa background.markov

for SET in down up background; do
  meme ${SET}_promoters.fa -dna -oc meme_zoops_${SET} -mod zoops \
       -nmotifs 3 -minw 6 -maxw 12 -bfile background.markov -nostatus
done

for SET in down up background; do
  python3 07_meme_xml_to_meme.py meme_zoops_${SET}/meme.xml ${SET}_zoops.meme ${SET}_zoops
done
cat down_zoops.meme > all_motifs.meme
for f in up_zoops.meme background_zoops.meme gibbs_down.meme; do
  sed -n '/^MOTIF/,$p' $f >> all_motifs.meme
done
tomtom -no-ssc -oc tomtom_out -min-overlap 5 -dist pearson -evalue -thresh 10 \
       all_motifs.meme $JASPAR
