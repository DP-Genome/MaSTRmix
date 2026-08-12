# assets

What the pipeline reads, and what is here for provenance.

| path | used by |
|---|---|
| `panels/grand_panel_hg38.tsv` | the flank SNP panel every run uses, unless `--panel` says otherwise |
| `panels/gnomad_panel_hg38.tsv` | the gnomAD side of the merge, kept so the merge can be traced |
| `panels/1kgp_panel_hg38.tsv` | the 1000 Genomes side, with the five superpopulation AFs |
| `database/loci/` | per-locus reference fasta, catalogue and bed. `classify` maps to these |
| `database/DB.bed` | locus coordinates, and the chromosome each locus sits on |
| `database/amelogenin.bed` | the X and Y windows the sex call counts reads in |
| `single_source/combined_summary_sup5.2.tsv` | the run the shipped calibration is measured on |
| `single_source/combined_summary_hyp5.*.tsv` | the same libraries under other basecaller settings, kept for comparison |
| `truth/` | one profile per reference sample, plus the combined table |

The panels are written by `analysis/build_panels.py`, which streams range queries from
gnomAD v4.1 genomes (GRCh38, 76,215 genomes) and the 1000 Genomes 30x high-coverage GRCh38
release (the 20220422 phased SNV panel, 3,202 samples). SNVs only, one row per alt, within 2 kb
of each repeat in `database/DB.bed`, with sites inside the repeat left out. The grand panel says
which release each site came from in its `source` column; where both carry a site, the global
frequency is gnomAD's. The 1000 Genomes release has no chrY file, so the Y loci carry gnomAD
sites alone.

The two source panels and the two extra single-source tables are kept because they say where the
live ones came from. Nothing reads them.
