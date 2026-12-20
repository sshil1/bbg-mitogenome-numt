# v3 additions (after "adopt D")

New in this package (v2 -> v3). Everything from v2 is unchanged except where stated.

| What | Where | Tests |
|---|---|---|
| Consensus-level threshold grid under the SENSITIVE search (50 bp/70 %, 500 bp/80 %, 100 bp/90 %) | main pipeline, stage `S03c_threshold_grid` (config `D_GRID_ARMS`) | `test_integration.py` 07c, 07d |
| Annotation check of the repeat window (GenBank/GFF for NC_005044.2) | `run_v3_followups.sh` V01 | `test_v3_tools.py`, `test_v3_driver.py` |
| Minor-allele scan, all animals, arms D and C (is 584f different from the others?) | V02 | same |
| Poly-A run-length test at 11,559-11,567 (9 A vs 8 A) | V03 | same |
| Read-origin test: were the minor-allele reads primary-aligned to a nuclear locus in the ORIGINAL BAM? | V04 | same |
| Arm D for 3237m from the newer BAM (`/data/bam_redo`), compared with the July-BAM result | V05 | same |
| Trees, haplogroup calls, haplotype/diversity tables from the final 22 sequences | V06 (`lib/phylo_tools.py`, `lib/final_tables.py`, `lib/popgen_final.R`) | `test_phylo_tools.py`, `test_final_tables.py` |
| Numt Parser inputs from the 32 sensitive loci, all animals | V07 | (needs bwa; not run in the sandbox) |

Run:  `bash launch_in_tmux.sh pipeline CFG --from S03c --force S06_compare,S99_report`   and   `bash launch_in_tmux.sh followups CFG`

Tests: `python3 -m pytest -q tests` (82 tests; needs samtools, minimap2, mafft, bcftools, pysam, dendropy).

Notes
* V06 never overwrites: if `07_followup/phylo` exists the stage stops. The manuscript's trees are not touched.
* Numt Parser itself is NOT run by this package yet: its command line has to be read from the repository README first (V07 writes NEXT_STEPS.txt).
* Position 11,559 is treated as a homopolymer-length question (9 A in the Illumina consensus, 8 A in the 803M HiFi), not as a paralog.


## v3.1 addition: poly-A indel correction (V03b) and corrected re-run of V06

Why: the substitution-only consensus keeps the reference's 9th A at 11559-11567, but 20 of 22 animals have 8 A in the
reads (189f and 849m have 9 A). V03b deletes one A per animal only when the reads decide it
(frac_8 >= POLYA_MIN_FRAC and frac_8 > frac_9 and spanning reads >= POLYA_MIN_READS); otherwise the block is kept
and flagged `undecided`. It refuses to touch a run that contains a real non-A base.

Outputs (`07_followup/polyA_fix/`): `final_polyA_ungapped.fasta` (true lengths: 16,642 or 16,643 bp),
`final_polyA_aligned.fasta` (16,643 columns, `-` where the A was deleted), `polyA_report.tsv`, `tables/`.

Corrected re-run of the trees and tables (the old `phylo/` folder is never overwritten):

    FINAL_FASTA=<...>/polyA_fix/final_polyA_ungapped.fasta
    FINAL_ALIGNED=<...>/polyA_fix/final_polyA_aligned.fasta
    PHYLO_TAG=phylo_polyA

Complete-genome and world trees use the ungapped sequences; the D-loop slice and the tables/pi use the aligned file
(`-` = missing, so the deleted column is excluded from pairwise comparisons).

## v3.2 addition: Numt Parser run (V08)
`V07_numtparser_prep` builds `numtparser/{cymt,numt}_reference.fa` and `<id>.cymt.sam` / `<id>.numt.sam` (bwa mem, MAPQ>=30).
`V08_numtparser_run` then calls, per animal (usage taken from the tool's README):

    python3 numt_parser.py --mt-fasta cymt_reference.fa --numt-fasta numt_reference.fa --mt-sam <id>.cymt.sam --numt-sam <id>.numt.sam --outfile <id>.numtparser.tsv

Set `NUMT_PARSER_BIN=/abs/path/to/NuMt_parser/bin/numt_parser.py` in the config. The output summary step is added once the TSV layout has been seen on real output.

## v3.3 addition: Numt Parser comparison (V09)
Real output layout (seen on 116f): `#read_ID, read_in_pair, mt_aln_bp, mt_mismatch, mt_identity, numt_aln_bp, numt_mismatch, numt_identity, candidate`
with candidate in cymt / numt / undetermined. V09 writes, in `07_followup/numtparser/compare/`:
- `read_classes.tsv`: per animal counts and fractions of the three classes (and names with mixed calls);
- `consensus_vs_D.tsv`: for strict (cymt reads only) and lenient (cymt + undetermined) filtering, a majority consensus from the retained reads (same caller, depth and quality rules as arm D, linear mt reference) compared with arm D.

## v3.4 addition: leave-one-out (V10)
`V10_leave_one_out` drops `LOO_ANIMALS` (default `584f`) from the aligned final FASTA (`FINAL_ALIGNED`, else `07_followup/polyA_fix/final_polyA_aligned.fasta`)
and regenerates the tables (and Hd / Tajima's D when Rscript is available) for both sets. `summary_compare.tsv` lists each metric for all animals,
without the left-out animals, and the numeric difference. Results go to `07_followup/leave_out_<ids>/`; nothing is overwritten.
The haplogroup/tree check without 584f is a separate run of V06 and is not part of V10.
