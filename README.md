# AmpVarPro v2 (Nextflow)

ONT *P. falciparum* amplicon panel variant calling. Each barcode runs as its own parallel branch.

Run directly from GitHub: `nextflow run ajinkyakhilari/ampvarpro -r v2.0.0 -profile docker ...`
(the earlier Python version, v1, is in `legacy/AmpVarPro.py`).

```
FASTQs ─ chopper ─ minimap2 ─ [samtools -L] ─ [iVar trim] ─ per-amplicon downsampling
       ─ samtools coverage ─ Clair3 ─ snpEff
                                             └─ run summary (amplicon depth, read filtering)
```

## Layout
```
AmpVarPro-nf/
├── main.nf                 workflow and processes
├── nextflow.config         parameters, resources, profiles
├── params.example.yaml     example parameter file
├── bin/amplicon_tools.py   amplicon definition + downsampling (pysam, numpy)
├── nextflow_schema.json    parameter descriptions (drives the EPI2ME Desktop form)
└── containers/             Dockerfile + environment.yml for the ampvarpro image
```
Nextflow puts `bin/` on the PATH of every task, so `amplicon_tools.py` must stay executable (`chmod +x bin/amplicon_tools.py`).

## Run
```bash
nextflow run main.nf -params-file params.yaml -profile <software>[,slurm] [-resume]
```
`-resume` reuses finished steps after an interruption or a fix.

Wiring test without running any tool: add `-stub-run`.

## Choosing how the software is provided
| Profile | What it uses | Setup |
|---|---|---|
| `standard` (default, no `-profile`) | Docker: same as `docker` below. This is what EPI2ME Desktop uses | Build the image once (below) |
| `local` | Tools already on your PATH (chopper, minimap2, samtools, ivar, run_clair3.sh, snpEff, python with pysam + numpy) | Activate your environment before running |
| `conda` | Nextflow creates a conda env per tool from bioconda | Needs conda (or mamba: `-profile conda,mamba`) |
| `conda` + `--conda_env` | Your existing env for every step; `--clair3_conda_env` for Clair3 | e.g. `--conda_env /opt/envs/ampvarpro --clair3_conda_env clair3` |
| `docker` | `ampvarpro:latest` image for all steps + official `hkubal/clair3:latest` for Clair3 | Build once: `docker build -t ampvarpro:latest containers/` |
| `singularity` / `apptainer` | Same two images | Build a .sif (below) or point to a registry |
| `wave,docker` | Containers built on the fly from the conda packages | Needs internet access to Seqera Wave |

**Docker**
```bash
docker build -t ampvarpro:latest containers/
nextflow run main.nf -profile docker -params-file params.yaml
```

**Singularity / Apptainer** (no registry needed)
```bash
docker build -t ampvarpro:latest containers/                       # on a machine with Docker
singularity build ampvarpro.sif docker-daemon://ampvarpro:latest
singularity build clair3.sif docker://hkubal/clair3:latest
nextflow run main.nf -profile singularity -params-file params.yaml \
  --ampvarpro_container $PWD/ampvarpro.sif --clair3_container $PWD/clair3.sif
```
If you push the image to a registry, set `--ampvarpro_container <registry>/ampvarpro:<tag>` instead.

**Notes for containers**
- Pin the Clair3 image to a version (`--clair3_container hkubal/clair3:<version>`) for reproducible runs.
- `--clair3_model <name>` uses a model shipped inside the Clair3 image or env (the image keeps them in `/opt/models`). `--clair3_model_dir` or `--clair3_models_root` use a model folder on your machine; Nextflow mounts it into the task.
- Your custom snpEff database (e.g. pf3d7-61) is not inside the image. Pass `--snpeff_config /path/snpEff.config`; its `data/` folder is mounted automatically (or set `--snpeff_datadir`).

## Parallelism
- `--threads` sets the CPUs for each heavy task (chopper, minimap2, Clair3). Lighter tasks take 1–4 CPUs.
- With the local executor, Nextflow runs as many barcodes at once as the machine's CPUs allow. For example, `--threads 8` on a 32-core machine runs about 4 Clair3 jobs at the same time.
- To leave CPUs free on a shared server, add `executor.cpus = 24` to the config.
- A task never asks for more CPUs than the machine has (`--max_cpus`, default = all cores of the machine launching Nextflow).
- `-profile slurm` submits each task as a cluster job; set `--max_cpus` to your node size there.

## Key options
| Option | Default | Notes |
|---|---|---|
| `--min_qual` / `--min_len` / `--max_len` | 10 / 1000 / 2500 | chopper mean read quality and length; `--max_len 0` disables the maximum |
| `--headcrop` / `--tailcrop` | 0 | bases trimmed from each read end |
| `--cap_depth` | 0 (off) | maximum reads kept **per amplicon**, split evenly between strands |
| `--min_amplicon_frac` | 0.5 | a read must cover this fraction of its amplicon to be kept |
| `--amplicon_bed` | – | explicit amplicons; otherwise taken from primer names (`X_LEFT`/`X_RIGHT`), then from `--regions` |
| `--clair3_model` | – | model name, found next to `run_clair3.sh` or in `--clair3_models_root` |
| `--clair3_model_dir` | – | full path to a model folder (use instead of `--clair3_model`) |
| `--clair3_ploidy` | haploid_sensitive | `haploid_sensitive` keeps 0/1 calls (mixed infections); `haploid_precise` reports 1/1 only; `diploid` = Clair3 default |
| `--snpeff_config` / `--snpeff_datadir` | – | needed when the snpEff database is a custom one (e.g. pf3d7-61) outside the default snpEff install |
| `--skip_failed` | true | a failing barcode is retried once, then skipped while the others finish |

To list installed Clair3 models: `ls $(dirname $(readlink -f $(which run_clair3.sh)))/models`

## Outputs (`--out_dir` or `--outdir`)
```
<barcode>/
  <bc>.calls.bam(.bai)             BAM used for calling
  <bc>.amplicon_downsample.tsv     reads available / kept per amplicon and strand
  <bc>.coverage.txt                samtools coverage
  <bc>.clair3.vcf.gz(.tbi)         Clair3 calls (sample name = barcode)
  <bc>.ann.vcf                     snpEff-annotated calls
  <bc>.snpEff_summary.html
  <bc>.chopper.counts.tsv / .log
summary/
  amplicons.bed                    amplicons used for downsampling
  amplicon_depth_summary.tsv       all barcodes × amplicons; spot dropouts here
  read_filter_summary.tsv          reads before/after chopper, per barcode
pipeline_info/                     Nextflow timeline, report, trace
```
Add `--publish_intermediate true` to also keep the alignment, region and primer-clipped BAMs.

## Running in EPI2ME Desktop
EPI2ME Desktop imports workflows from GitHub and runs them with Docker.

1. **The pipeline lives at** `https://github.com/ajinkyakhilari/ampvarpro`. Its files (`main.nf`,
   `nextflow.config`, `nextflow_schema.json`, `bin/`, `containers/`) must be at the top level of the
   repository. The earlier Python version is kept in `legacy/AmpVarPro.py`.
2. **Make the tool image available** on the computer running EPI2ME:
   - Same computer: `docker build -t ampvarpro:latest containers/`
   - Several computers: push it to a registry and set the default of `ampvarpro_container`
     in `nextflow.config` to that path, e.g.
     ```bash
     docker tag ampvarpro:latest <dockerhub-user>/ampvarpro:2.0.0
     docker push <dockerhub-user>/ampvarpro:2.0.0
     ```
   The Clair3 image (`hkubal/clair3`) is downloaded automatically.
3. **Import:** in EPI2ME Desktop open *Workflows → Import workflow* and paste
   `https://github.com/ajinkyakhilari/ampvarpro` (all lowercase: EPI2ME on Linux can fail to import
   a repository path with capital letters).
4. **Run:** fill in the form. Required: FASTQ folder, reference FASTA, snpEff database, and a Clair3
   model (name or folder). For a custom snpEff database also select its `snpEff.config`.
   EPI2ME chooses the output folder itself.

When you change the pipeline, raise `version` in `nextflow.config` (e.g. 2.0.1), push, and update the workflow in EPI2ME.
