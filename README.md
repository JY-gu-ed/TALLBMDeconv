# TALLBMDeconv: three independent modules

Version 0.1.3. Published v0.1.2 remains available unchanged.

The workflow has three choices: **reference**, **paired assessment/calibration**,
and **flow input**. The inference engine remains fixed-reference BayesPrism 2.2.3.

| Module | Use the evaluated default | Use your own data |
|---|---|---|
| 1. Reference | Load the separately authorised default bundle | Load an RDS or build from raw single-cell counts, annotations and donor IDs |
| 2. Paired anchors | Use default settings without local tuning | Assess with tall_benchmark; compare declared settings with tall_calibrate, choose explicitly, then assess on separate patients |
| 3. Flow | Run RNA-only with flow=NULL | Supply audited values, lower bounds or intervals; missing groups remain unknown |

An **anchor** is a patient with matched single-cell and bulk measurements. It is
not a Seurat integration-anchor object. The choices can be combined: a custom
reference does not require flow, and a default reference can be evaluated on new
paired patients.

## 1. Choose a reference

```r
loadNamespace("BayesPrism")
library(TALLBMDeconv)
# Choose one alternative:
Sys.setenv(TALLBMDECONV_REFERENCE_DIR="/secure/reference_bundle")
ref <- tall_load_reference()
ref <- tall_load_reference(path="/secure/my_reference.rds")
ref <- tall_build_reference(scrna_counts, cell_annotations, patient_ids,
  reference_id="my_reference_v1", save_path="/secure/my_reference.rds")
```

`scrna_counts` is genes by cells; annotations contain `cell_id` and `group`;
donor IDs identify biological patients. See [REFERENCE_ACCESS.md](REFERENCE_ACCESS.md).
The code contains no patient-derived reference. Each reference retains its own
provenance and evaluation scope.

## 2. Choose assessment or calibration

**No local paired data:** use `config=list()` and proceed to module 3.

**Assessment only:** `tall_benchmark(paired_bulk, paired_truth, ref, ...)` evaluates
the supplied settings without changing them.

**Development calibration:** compare settings you declare, then select explicitly.

```r
cal <- tall_calibrate(development_bulk, development_truth, ref,
  configs=list(without_flow=list(flow_strength=0),with_flow=list(flow_strength=1)),
  flow=development_flow, split="independent", out_dir="new_calibration")
cal$composition_comparison
cal$expression_comparison
cfg <- cal$configurations[["with_flow"]]  # user decision
assessment <- tall_benchmark(separate_bulk, separate_truth, ref,
  flow=separate_flow, config=cfg, split="independent",out_dir="new_assessment")
```

The reference, genes, patients and seeds are shared across candidates. Expression
coverage and common-patient errors are reported separately; input gates retain
their calibration role. The helper generates no search grid and selects no
winner. Assess a selected configuration on different paired patients.

`split="independent"` requires anchors already absent from the reference.
`split="holdout"` excludes all anchors together; `split="lopo"` excludes the
evaluated patient in each fit. These reference splits and development/test
splitting are separate design choices.

## 3. Choose the flow input

```r
rna_only <- tall_deconv(bulk_raw_counts, ref,config=list(),out_dir="new_rna_only")
assisted <- tall_add_flow(rna_only,my_audited_flow,out_dir="new_user_flow")
enabled <- tall_add_flow(disabled_result,my_audited_flow,
  config=list(flow_strength=1),out_dir="new_enabled")
```

Flow fractions are 0--1 with explicit identity, denominator and measurement error.
Kinds are `point`, `lower`, `interval`, and `unknown`. Omit unmeasured groups or
mark them unknown. `flow_strength=0` records but does not use observations.
`tall_add_flow` inherits the parent settings unless overrides are supplied;
overrides are recorded in `metadata/parent_run.json`. The package does not
transfer our patients' flow values into user samples.

Keep RNA-only and assisted cohort arms separate. Read RNA composition with
`tall_extract(result,"composition_rna")`, expression with
`tall_extract(result,"expression",group)`, and run `tall_qc` and `tall_verify`.

## Installed executable example and guides

```r
source(system.file("examples","THREE_MODULES_SYNTHETIC.R",package="TALLBMDeconv"))
```

Run in a fresh writable directory. The installed example covers custom-reference
loading, development calibration, separate paired assessment and all flow
switches with synthetic data. Short chains test functionality. An editable
`USER_THREE_MODULES_TEMPLATE.R` is installed alongside it.

- [Chinese guide](inst/guides/THREE_MODULES_zh.md)
- [English guide](inst/guides/THREE_MODULES_en.md)

## Runtime and outputs

Supported runtime: Linux/amd64, R 4.5.2, Bioconductor 3.22, BayesPrism 2.2.3.
Defaults remain 40,000 iterations, 20,000 burn-in, thin 4, two chains with seeds
123 and 20261110, alpha 1e-8; reference updating is disabled. Inputs are raw
integer counts covering the modeled genes. Outputs separate RNA contribution,
cell-scale proxies, group CPM, gene-source attribution, coverage and diagnostics.

GPL-3 code and synthetic examples are separate from controlled reference and
research data. Load BayesPrism at top level in the supported startup. Known
upstream native namespace diagnostics remain visible and are not claimed fixed.
Release acceptance is recorded separately from historical release acceptance.
This code release does not rerun or publish clinical data.
