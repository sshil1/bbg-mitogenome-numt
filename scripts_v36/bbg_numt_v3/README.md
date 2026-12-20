# BBG mitogenome revision workflow (GDNA-FLRP-2026-0068.R1, Mitochondrial DNA Part A)

Answers Reviewer 2: *why remap to the mt reference only? what if nuclear+mt combined? is the HiFi needed? how does it compare to Numt Parser? are 100 bp / 80% justified?*

## Run (all long jobs inside tmux)
1. Copy the package to the server (commands in the chat message) and `tar xzf` it under /data/bbg_mito_revision/pkg.
2. `bash launch_in_tmux.sh discover`  -> read-only survey, writes report.md + config.env.draft under /data/bbg_mito_revision/00_discovery/<time>/
3. Review the draft, save as config.env, then `bash launch_in_tmux.sh pipeline /abs/path/config.env`
4. It runs unattended and stops ONLY at gates (exit 10, file ROOT/STOPPED explains why). Fix, then re-run the same command: finished stages are skipped (use `--from S03` / `--force`).

## Stages and gates
| Stage | What | Stops when |
|---|---|---|
| S00 | preflight: tools, REF+.fai, 22 BAMs+index, IDs, disk, saves BAM @PG header | **G0** any input missing/invalid |
| S01 | NUMT loci: manuscript settings (-p 0.1 -N 200) AND sensitive (-p 0 -N 1000) | **G1** 0 or >5000 loci |
| S02 | arms P (published), A (conventional), B (combined ref, nuclear reads excluded, MAPQ sweep) | - |
| S03 | arm C: NUMT-aware re-derivation, per animal, resumable | - |
| S04 | arm E: HiFi-free masking of recurrent mixed sites | - |
| S05 | reproducibility vs published for the HiFi animal outside curated sites | **G2** > REPRO_MAX_DIFF differences |
| S06 | comparison tables + SUMMARY.md | - |
| S07 | NUMT-threshold sweep (none / p0 / grid) | - |
| S08 | Numt Parser inputs; runs only if NUMT_PARSER_BIN set, else ACTION_REQUIRED.txt (non-blocking) | - |
| S99 | manifest.sha256, results tarball, COPY_RESULTS_BACK.txt | - |

## Honest limits
- Tested only on synthetic data + public repo files; never on the real server/reads.
- Numt Parser's command line was not verifiable: stage S08 is an adapter, not a validated run.
- Arm A falls back to a bcftools approximation if the original conventional FASTA is not supplied.
- Original BAM aligner is unknown until S00 saves the @PG header.
