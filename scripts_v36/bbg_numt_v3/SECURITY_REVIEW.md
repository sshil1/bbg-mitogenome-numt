# Security review (pen-test mindset) - bbg_numt_revision

| Threat | Control | Tested by |
|---|---|---|
| Command injection via config (`$()`, backticks, `;|&>`) | config is parsed, never sourced/eval'ed; value whitelist | integration test_config_injection |
| Unknown / relative / `..` paths | key allow-list; absolute paths only, no `..` | integration tests |
| Dangerous ROOT (`/`, `/etc`, `/data` itself ...) | `validate_root` blocklist before any write/rm | integration test_system_dir_root |
| Malicious sample IDs (`../x`, `a;b`, spaces) | ID regex validation; arrays + quoted args; canary-file test | integration test_bad_ids |
| Destructive rm | `safe_rm`: single files inside ROOT only | integration |
| Inputs altered | BAM/REF opened read-only; checksum test | integration test_inputs_unmodified |
| Network use / secrets | none; discovery never reads history, keys, tokens | code review + fake-tree test |
| Static analysis | shellcheck clean (pipeline, common.sh, discovery, launcher*), pyflakes + bandit clean | CI-style run |
| Shared-server exposure | umask 027, logs 750, tmux run-scripts 700 | launcher test |

\*launcher: only SC2016 (intentional single-quote echo) is suppressed.
Residual risk: discovery `find` over /data may be slow (nice + timeout); results tarball excludes BAM/FASTQ.

## v3 addendum (pen-test pass on the new code)
Attack surface added: 11 new config keys, 3 Python modules, 1 driver script, symlinking a user-supplied BAM, `find` over the reference folder.
* Config injection (`;`, `$(...)`, backticks, `..`, relative paths) in every new key: rejected before any use (tests v3_driver 20; marker file never created).
* Position/window/ID values are re-validated by regex in the driver and again in Python (`safe_id`, `parse_window`, integer parsing) - two independent layers.
* No shell is used by the Python tools (`subprocess` with argument lists; bandit reports only the expected "subprocess used" Low findings).
* Outputs are opened with mode `x` in Python and `fresh()` (delete only plain files inside ROOT) in the driver; an existing results folder (`phylo`) stops the stage instead of being overwritten.
* The redo BAM is only symlinked and read; the index is written next to the symlink inside ROOT. The original `/data/bam_redo/...` is never modified.
* Annotation search is read-only and limited to the reference folder and its parent; file names are passed after `--`.
* Residual risks: a hostile GenBank/GFF is parsed with Biopython/regex only (no eval); IQ-TREE/MAFFT/Rscript paths come from the config and run with the user's own rights - keep the config file private (mode 600).


## v3.1 addendum (fix-polya, PHYLO_TAG, FINAL_ALIGNED)
- PHYLO_TAG is validated against ^[A-Za-z0-9_]+$ (no path traversal); POLYA_MIN_READS / POLYA_MIN_FRAC are numeric-only; FINAL_ALIGNED / POLYA_INPUT go through the absolute-path, no-".." check. Tested with hostile values.
- fix-polya opens outputs with mode 'x' (never overwrites); animal IDs from the table are validated (safe_id); a name mismatch between FASTA and table aborts.
- It only ever deletes one A, and only inside the A/IUPAC-containing-A run; any other base in the run aborts (ValueError) rather than guessing.
- build-inputs --final-aligned is checked base-for-base against --final (gaps removed) and refuses otherwise, so the two files cannot silently diverge.

## v3.2 addendum (V08)
NUMT_PARSER_BIN must be an absolute path without '..' (same check as other path keys), is run through the configured Python with fixed argument vector (no shell, no eval); animal IDs are validated; outputs are removed (inside ROOT only) before each run. Stderr/stdout go to a per-animal log.

## v3.3 addendum (V09)
np-filter/np-summary only read the parser's TSV (rows must have 9 columns and a known class, otherwise abort) and write with mode 'x'; animal IDs in --pair are validated by safe_id; no shell evaluation of data.

## v3.4 addendum (V10)
LOO_ANIMALS entries are validated like animal IDs (no shell metacharacters, tested); drop-seqs refuses unknown names or an empty result; outputs use mode 'x' and an existing folder stops the stage at a gate.

## Addendum v3.5 - selection analysis on the corrected alignment (run_selection_corrected.sh, lib/selection_tools.py)

Reviewed as an attacker would: hostile FASTA content, hostile IDs, hostile arguments, overwrite and path tricks.

| Risk | Test / mitigation |
|---|---|
| Path traversal or option injection through sequence IDs when writing per-animal files | `split_per_animal` accepts only `^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$`; `../evil`, `a/b`, `.hidden`, spaces and empty IDs are refused (test_split_refuses_unsafe_ids). Files are created with mode 'x', never overwritten. |
| Overwriting earlier results | Output directory must not exist or be empty (exit 73); tested. |
| Shell injection through the width argument | Argument must be digits only (exit 64); tested with `16 643; rm -rf x`. No `eval`, every expansion is quoted, shellcheck clean. |
| Hostile FASTA (duplicate IDs, digits, control characters, data before a header) | `read_fasta` rejects duplicates, any character outside IUPAC plus gap, and sequence before the first header. |
| Silent frameshift (the scientific "attack" on this step) | `check` stops with exit 3 if the width is wrong, rows are unequal, or any gap column lies inside one of the 13 protein-coding genes; the runner stops before computing any statistic (tested). A unit test documents why fixed coordinates on ungapped sequences shift ND5/ND6/CYTB. |
| Interpreter hijack from the working directory | All Python calls use `-I`. |
| Static analysis | pyflakes clean, bandit no findings, shellcheck clean. |
Residual: the copied scripts selection/dnds_analysis.py and selection/variant_codons.py are the author's existing, previously used code; they were not rewritten, only run behind the frame check.

## Addendum v3.6 - results items (run_results_items.sh, lib/results_items.py)
Reviewed as an attacker would: hostile IDs, labels, paths, FASTA content, helper programs, overwrite.

| Risk | Test / mitigation |
|---|---|
| Path traversal / option injection through animal IDs or `--label` | IDs and labels must match `^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$` before they touch a file name (test_unsafe_ids_are_rejected, test_label_with_path_characters_is_refused). |
| Shell injection through `--blast-db`, `--rnafold`, `--only` | The driver whitelists characters (`[A-Za-z0-9_./-]`, `R1..R5`); tested with `x; rm -rf /` and `$(id)`. Every expansion is quoted; shellcheck -x clean; no eval. |
| Overwriting earlier results | Output files are opened with mode 'x' after an up-front existence check; a rerun fails with exit 1 (test_rerun_fails_instead_of_overwriting). |
| Hostile FASTA (illegal characters, duplicate IDs, two HiFi records) | `read_fasta` of selection_tools rejects them; the HiFi file must hold exactly one record (tested). |
| Hostile or missing helper program (`--mafft`, `--rnafold`) | Run with an argument list, never through a shell, with a timeout; a missing program gives a clean error, not a traceback (tested). bandit B603 on these two calls is expected and accepted: the program path is operator-supplied and character-checked. |
| Silent frameshift (scientific attack) | `organisation` stops with exit 3 unless width and gap columns pass the same frame check as the selection step; arm A goes through the same check before its codons are counted. |
| One failing stage hiding the others | Each stage runs in a subshell with errexit on; the driver reports every failed stage and exits 1 (test_a_failed_stage_does_not_hide_the_others). |
| Network | The package makes none. `--blast-remote` calls NCBI only when the operator passes it explicitly; otherwise queries are only written to disk. |
| Interpreter hijack | All Python calls use `-I`. |
Residual: BLAST results from NCBI are taken at face value (database content changes over time); the report records the database name and run date.
