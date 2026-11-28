# Three-module user guide

Version 0.1.3 preserves published v0.1.2.

## 1. Reference

Choose the authorised default with `tall_load_reference()`, your saved reference
with `tall_load_reference(path=...)`, or build one with `tall_build_reference`.
The default resource directory is supplied through `TALLBMDECONV_REFERENCE_DIR`.
Code installation does not install the controlled atlas.

Raw counts are genes by cells with unique IDs. Annotations contain `cell_id` and
`group`; donor IDs identify biological patients. Map annotations to the intended
components before fitting or evaluating them.

## 2. Paired anchors

An anchor is a patient with matched single-cell and bulk measurements, not a
Seurat integration-anchor object.

- No local paired data: use `config=list()`.
- Assessment only: `tall_benchmark` evaluates settings without changing them.
- Development calibration: `tall_calibrate` compares user-declared settings,
  followed by explicit user selection and assessment on separate patients.

```r
cal <- tall_calibrate(dev_bulk,dev_truth,ref,
  configs=list(off=list(flow_strength=0),on=list(flow_strength=1)),
  flow=dev_flow,split="independent",out_dir="new_calibration")
cfg <- cal$configurations[["on"]] # user decision
test <- tall_benchmark(test_bulk,test_truth,ref,config=cfg,flow=test_flow,
  split="independent",out_dir="new_test")
```

Truth is a list of `counts`, `cell_annotations`, `patient_ids`, or the audited
pseudobulk form in `?tall_benchmark`. Bulk columns identify paired patients.
Truth groups use reference component IDs. Effective N is reported by group.

Reference splitting is separate from development/test splitting:
`independent` requires anchors absent from the reference; `holdout` excludes all
anchors together; `lopo` excludes each evaluated patient in turn.

Calibration shares reference, genes, patients and seeds. It generates no search
grid, selects no winner and does not retrain the atlas. Tables separate input-gate
calibration, expression coverage, available-case RMSE, common-patient RMSE and
the reference-mean comparator. Empty common sets give NA errors. Input parent
gates may also constrain child components indirectly.

Save the selected configuration, reference hash and selection reason before
cohort application. Use different paired patients for the final assessment.
No clinical outcomes enter these interfaces.

## 3. Flow input

`flow=NULL` fits RNA-only. Supply audited 0--1 proportions with group identity,
denominator and measurement error to use flow. Types are `point`, `lower`,
`interval` and `unknown`. Omit missing groups or mark them unknown; missing is not
a measured zero. The interface accepts audited tables, not raw FCS files.

`flow_strength=0` records but does not use supplied observations. `tall_add_flow`
inherits parent settings; explicitly override to enable a disabled parent:

```r
enabled <- tall_add_flow(disabled_result,my_flow,config=list(flow_strength=1),
  out_dir="new_enabled")
```

Overrides and effective settings are recorded in `metadata/parent_run.json`.
Keep consistent cohort settings and separate RNA-only/assisted arms. Evaluate
RNA contribution, cell-scale proxies and expression separately.

## Installed examples

```r
source(system.file("examples","THREE_MODULES_SYNTHETIC.R",package="TALLBMDeconv"))
```

Use a fresh writable directory. The synthetic example covers all modules with
short software-test chains. The adjacent `USER_THREE_MODULES_TEMPLATE.R` can be
adapted to user data. Use `tall_extract`, `tall_qc` and `tall_verify` for extraction,
numeric QA and integrity. Supported runtime and frozen sampling defaults remain
unchanged.
