[README ENS Spatial Code.md](https://github.com/user-attachments/files/37039226/README.ENS.SPatial.Code.md)
# Enteric ganglion spatial transcriptomics · v1.7

Code for analyzing spatial RNA expression in mouse jejunum after irradiation and examining neuronal and mesenchymal marker co-detection in human ileum. The workflows connect native 2 µm capture positions with H&E images, reviewed ganglion boundaries and cellular masks.

**This is the code-only edition.** It includes analysis scripts and editor templates. Data, annotations, study-specific configuration files, manuscripts, figures and results are distributed separately or must be supplied by the user. The ZIP alone cannot reproduce the study.

## Where to start

| Task | Entry point |
|---|---|
| Reconstruct mouse counts from prepared reads | [upstream/counts](upstream/counts/) |
| Inspect registration, search for ganglia and prepare review editors | [upstream](upstream/) and [editor templates](upstream/editors/) |
| Recalculate mouse transcript assignments and marker classes | [pipeline/spatial.py](pipeline/spatial.py) |
| Run mouse expression, pathway and sensitivity analyses from reviewed inputs | [run.sh](run.sh) and [pipeline](pipeline/) |
| Prepare human images and native counts | [human/shared](human/shared/) |
| Validate human counts, register images and process reviewed masks | [human/specimens](human/specimens/) |
| Explore human expression differences and UMI-depth matching | [exploratory](exploratory/) |

## Data sources

- [GSE303705 on GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303705) covers the mouse arrays. The analysis groups are D0, D1+D2, D3 and D5.
- [GSE302569 on GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302569) covers the human sections CD1 (GSM9106293) and CD2 (GSM9106294).

GEO supplies source material. Exact replay also requires the reviewed geometry, registration choices, input manifests and reference files used by the investigators. Retain the original directory structure and file names. Several scripts resolve paths from their working directory.

## Mouse analysis

Use Linux and Bash. The recorded environment used Python 3.12.12, R 4.5.3, edgeR 4.8.2, limma 3.66.0, statmod 1.5.3 and locfit 1.5-9.12. Install R and its packages separately. From the repository root, prepare the Python environment and check R dependencies.

```bash
python3.12 -m venv ../analysis-env
source ../analysis-env/bin/activate
python -m pip install -r upstream/requirements.txt
Rscript -e 'for (p in c("edgeR","limma","statmod","locfit")) print(packageVersion(p))'
```

The mouse launcher starts with reviewed inputs. It does not download reads, reconstruct counts or perform manual review. For study replay, start with the extracted input directory from `GSE303705-replay-inputs-v1.5.zip`. Check for the following paths before running.

| Path relative to the input directory | Purpose |
|---|---|
| `04_Master_Datasets/` and `geometry.json` | Study tables, reviewed geometry and spatial inputs |
| `MEN/published.csv` | Published marker definitions |
| `reference/dataset/05_Analysis/` | Reference analyses for comparison |
| `inputs.sha256` | Trusted input manifest with paths relative to this directory |
| `genes.txt` | Gene list for the targeted 50-gene analysis |

In this edition, copy the full release's `tools/inputs.sha256` and `pipeline/MEN_NEN_50genes_v1/genes.txt` into the input directory under their original filenames. Use a new output directory that does not already exist.

```bash
bash run.sh ../inputs ../results
```

The launcher checks input hashes before analysis. Outputs go under `../results/shared/` and `../results/contrasts/`. Some internal paths retain earlier version numbers for compatibility. The optional output checksum manifest is absent from this edition, so successful execution alone does not verify agreement with published outputs.

Upstream reconstruction requires compatible Space Ranger software, reads, reference files, probe sets and per-array JSON configurations alongside the count templates. The native count check reads the expected total from `EXPECTED_NATIVE_UMIS`. Spatial review also requires image assets and the corresponding spatial inputs. The HTML files are templates that the scripts populate with local data.

## Human analysis

The human workflow uses separate specimen directories and has no single launcher in this edition. Inspect paths in each script before running it. Some scripts assume Space Ranger 4.1.0 under the user's home directory. Human processing also uses packages such as pandas, OpenCV and threadpoolctl beyond the mouse requirements.

1. Prepare images, spatial metadata and counts with the scripts in `human/shared/`. Review download destinations and storage requirements before starting a job.
2. Run each specimen's validation scripts from its `validation_v1/` directory. Supply `registration_fields.json` as a list of image pixel coordinate pairs for the registration panels.
3. Use the H&E and cellular editor templates with the corresponding image and transcript inputs. Supply the reviewed boundaries, masks, registration offsets and audit tables separately.
4. Run `analyze.py` from the corresponding `CD1_final_v1/` or `CD2_final_v1/` directory. Each review directory must contain `expected_totals.json`, an ordered array of three independently established totals for all assigned UMIs, primary neuronal UMIs inside masks and primary neuronal UMIs including expansion.
5. For exploratory comparisons, stage the analysis subdirectory under `CD1_final_v1/` so its relative paths resolve. Check each script's required tables before running.

## Interpretation

The mouse code uses MEN (mesenchymal enteric neuron) and NEN (neural crest-derived enteric neuron) as operational marker classes. Two or more distinct core markers define the MEN class. Zero detected core markers define the NEN class. Profiles with one marker remain unclassified. The provisional 3 µm expansion affects transcript assignment.

Human profiles were selected for neuronal marker detection. The exploratory human split uses at least one core marker for positivity. These labels are not interchangeable with the mouse classes. Spatial co-detection alone cannot establish developmental lineage. With one human section per condition, the CD1–CD2 comparison cannot establish a fibrosis effect.

## Citation and license

Please cite the associated publication when available, identify this software as *Enteric ganglion spatial transcriptomics, v1.7*, and cite the source datasets used in your analysis.

The [Academic Use License 1.0](LICENSE) permits free noncommercial academic use under its terms. **Commercial use requires prior written permission.** Contact the corresponding author or repository maintainer for licensing requests. Third-party software and datasets retain their own terms.
