# genomeops

![Workflow: Validate samples, then Align and review, then Call variants](docs/workflow.svg)

A Nextflow development workflow for germline sequencing analysis. The repository includes a synthetic fixture and focused tests so the data path can be checked without patient data.

## Workflow

- Validate the sample sheet and summarize supplied reads.
- Run read quality checks, align with BWA-MEM2, and process alignments with SAMtools.
- Optionally call germline variants with DeepVariant. The synthetic test fixture includes a small reference and expected variants for a smoke test.

## Start here

- [Example sample sheet](assets/samplesheet.example.csv)
- [Synthetic test fixture](tests/data/README.md)
- [Pipeline smoke test](.github/workflows/pipeline-smoke-test.yml)
- [DeepVariant smoke test](.github/workflows/deepvariant-smoke-test.yml)

Run the Python sample-sheet tests in a Python 3.12+ environment:

```bash
python -m pip install -e '.[dev]'
python -m pytest
```

The pinned tool setup and Nextflow commands are in the linked CI workflows. The default configuration targets a synthetic reference; provide a suitable reference and explicit configuration for your own data. This repository is a development workflow, not a clinically validated pipeline.
