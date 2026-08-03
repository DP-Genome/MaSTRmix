# assets

What the pipeline reads, and what is here for provenance.

| path | used by |
|---|---|
| `panels/final_panel_hg38.tsv` | the flank SNP panel every run uses, unless `--panel` says otherwise |
| `panels/merged_panel_hg38.tsv` | the superset the final panel was cut from, kept so the cut can be traced |
| `panels/1kgp_panel_hg38.tsv` | the 1000 Genomes sites before the in-amplicon filter |
| `panels/y_panel_1kgp_hg38.tsv` | Y sites, not currently read by any run |
| `database/loci/` | per-locus reference fasta, catalogue and bed. `classify` maps to these |
| `database/DB.bed` | locus coordinates, and the chromosome each locus sits on |
| `database/amelogenin.bed` | the X and Y windows the sex call counts reads in |
| `single_source/combined_summary_sup5.2.tsv` | the run the shipped calibration is measured on |
| `single_source/combined_summary_hyp5.*.tsv` | the same libraries under other basecaller settings, kept for comparison |
| `truth/` | one profile per reference sample, plus the combined table |

The three unused panels and the two extra single-source tables are kept because they say where the
live ones came from. Nothing reads them.
