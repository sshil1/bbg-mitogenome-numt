# Software versions recorded for the BBG mitogenome NUMT-aware revision

Confirmed on gmbluserserver (20 Dec 2026):

| Tool | Version | Evidence |
|---|---|---|
| minimap2 | 2.31-r1302 | `minimap2 --version` (base environment; not installed in `variants`) |
| bwa-mem2 | 2.2.1 | @PG line of the sorted BAM headers |
| MAFFT | 7.525 (2024/Mar/13) | `mafft --version` (base and `variants`) |
| IQ-TREE | 3.1.3 (built Jul 26 2026) | `variants` environment; matches the .iqtree files |
| RNAfold | 2.8.0 | `results_tools` environment |
| hifiasm (genome assemblies) | 0.25.0-r726 | `hifiasm --version` |
| hifiasm (inside MitoHiFi v2 image 304837767b19) | 0.16.1 | MitoHiFi container |
| Numt Parser | version not recorded | |
| samtools | not traced (1.16.1 on the interactive PATH; 1.6 in `variants`) | |
| bcftools | not traced (1.17 in `variants`) | |
| fastp | not traced (0.22.0 in `variants`; 1.4.0 in `qc`); no fastp reports found | |
| BLAST+ | 2.17.0+ in `blast_env` and `mitos2`; `results_tools` copy not queried | |
