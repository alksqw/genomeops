# genomeops

[![Pipeline Smoke Test](https://github.com/alksqw/genomeops/actions/workflows/pipeline-smoke-test.yml/badge.svg?branch=main)](https://github.com/alksqw/genomeops/actions/workflows/pipeline-smoke-test.yml)

![Workflow: Validate samples, then Align and review, then Call variants](docs/workflow.svg)

A reproducible Nextflow development workflow for germline sequencing analysis. The repository includes an artificial test fixture and focused tests so the data path can be checked without patient data.

## Workflow

- Validate the sample sheet and summarize supplied reads.
- Run read quality checks, align with BWA-MEM2, and process alignments with SAMtools.
- Optionally call germline variants with DeepVariant.

## Quick start: synthetic QC and alignment

Requirements: Java 21, Python 3.12+, a working Docker installation, Bash, and Git (including Git LFS if prompted). From a fresh clone:

```bash
git clone https://github.com/alksqw/genomeops.git
cd genomeops
git lfs pull
bash scripts/install_nextflow.sh
export PATH="$HOME/.local/bin:$PATH"

nextflow run main.nf \
  --input assets/samplesheet.example.csv \
  --reference tests/data/reference/test_reference.fa \
  --outdir results \
  --check_files true \
  -profile docker \
  -ansi-log false
```

This is the QC and alignment invocation exercised by the [Pipeline Smoke Test](.github/workflows/pipeline-smoke-test.yml), including checks of the validated sample sheet, FastQC reports, MultiQC report, reference indexes, and alignment outputs. The [verified successful run for the source revision before this documentation change](https://github.com/alksqw/genomeops/actions/runs/47672554350) records the execution evidence.

Run the Python sample-sheet tests in a Python 3.12+ environment:

```bash
python -m pip install -e '.[dev]'
python -m pytest
```

## Optional: synthetic variant calling

The separate [DeepVariant smoke workflow](.github/workflows/deepvariant-smoke-test.yml) generates its own deterministic fixture first and runs an optional caller test. Follow that workflow rather than using the minimal QC fixture as a variant benchmark. Its first input command is:

```bash
python scripts/generate_synthetic_variant_data.py
```

## References and limitations

- [Example sample sheet](assets/samplesheet.example.csv)
- [Synthetic test fixture and truth data](tests/data/README.md)
- [Pipeline CI checks](https://github.com/alksqw/genomeops/actions/workflows/pipeline-smoke-test.yml)
- [Optional DeepVariant checks](https://github.com/alksqw/genomeops/actions/workflows/deepvariant-smoke-test.yml)

The default example uses an artificial reference. All example reads and variants are synthetic; their sample label is a fixture identifier, not patient data. This development workflow is **not clinically validated**. The smoke tests establish that the documented workflow executes and produces expected fixture outputs, not sensitivity, specificity, or clinical utility in human data.
