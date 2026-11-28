# TALLBMDeconv

Reference-based paediatric T-ALL bone-marrow bulk RNA-seq deconvolution with
optional audited flow-cytometry observations and paired single-cell evaluation.

## What is delivered

1. **An evaluated default workflow:** fixed-reference BayesPrism 2.2.3 initial
   read allocation, with two chains (40,000 iterations; 20,000 burn-in; thin 4;
   seeds 123 and 20261110; alpha 1e-8), and no reference updating.
2. **An optional user-flow mode:** add your own audited point values, lower bounds
   or intervals during fitting. Missing observations remain unknown. The package
   does not transfer our patients' flow values to your samples.
3. **Separate composition and expression outputs:** RNA contribution, cell-scale
   proxies, within-group CPM, RNA source attribution, low-contribution flags,
   chain diagnostics and patient-level paired evaluation.

The default resource selector is now `finalAtlas73_20261128`, a fixed,
versioned malignant-total and normal-lineage reference. Explicit legacy selectors
remain available. Resource access and code installation are separate steps.

## Code and reference are separate

The GPL-3 code and examples contain no patient data, FCS or patient-derived atlas.
The default reference is a separately authorised resource, not a public download.
See [REFERENCE_ACCESS.md](REFERENCE_ACCESS.md) for access and SHA256 verification.
Users can also build and evaluate their own reference.

```r
loadNamespace("BayesPrism")
library(TALLBMDeconv)
Sys.setenv(TALLBMDECONV_REFERENCE_DIR="/secure/reference_bundle")
ref <- tall_load_reference()
rna_only <- tall_deconv(bulk_raw_counts, ref, out_dir="new_rna_only")
assisted <- tall_add_flow(rna_only, my_audited_flow, out_dir="new_flow_assisted")
```

`bulk_raw_counts` and `my_audited_flow` are user inputs. Full modeled-gene coverage
is required; missing genes are not silently filled with zero. Flow fractions are
0--1, with explicit cell identities, denominator scope and measurement error.
See `examples/USER_BULK_AND_FLOW.R` and `examples/FLOW_SCHEMA_SYNTHETIC.tsv`.

## Reproducible examples and tests

The supported environment is Linux/amd64, R 4.5.2, Bioconductor 3.22 and
BayesPrism 2.2.3. The Docker image and dependency-source hashes remain pinned.
Run `docker build --platform linux/amd64 --progress=plain -t tallbmdeconv-code:0.1.2 .`
or `bash release/run_linux_apptainer.sh /new/empty/workdir`.
`examples/PUBLIC_EXAMPLE.R` is entirely synthetic and exercises custom references,
RNA-only, flow-assisted and disabled-flow fits, paired evaluation, extraction and
QA. Short example chains test functionality, not convergence. See the actual CI
and release acceptance records for test outcomes; historical v0.1.1 acceptance
is not evidence that a new source revision has passed.

## Evaluation and output interpretation

Use `tall_benchmark` with your own matched single-cell and bulk samples to assess
composition separately from within-group expression. Exclude evaluation patients
from reference training. Retain a donor-reference-mean comparator and report both
prediction coverage and expression error. Input flow gates are calibration
targets, not independent validation. Keep RNA-only and assisted arms separate
rather than splicing different methods across patients.

Research evaluation results and controlled cohort outputs are distributed
separately from this code. Public package tests use synthetic inputs.

## Upstream diagnostics and citation

Load BayesPrism at top level before the example. Historical nested/lazy namespace
startup can emit native stack-imbalance diagnostics. This startup workaround
does not claim an upstream memory-safety fix; diagnostics remain visible.
Cite this package, BayesPrism and any reference data used. See CITATION.cff,
inst/CITATION and inst/THIRD_PARTY.md. No DOI is claimed without an assigned archive.
