# TALLBMDeconv 0.1.3

* Organise reference, paired assessment/calibration and optional user flow into three modules.
* Add user-declared configuration comparison with common-patient expression errors and explicit user selection.
* Allow explicit sampler overrides in tall_add_flow; parent settings remain the default.
* Install executable synthetic examples and Chinese/English guides.
* Numerical kernels, default reference and published v0.1.2 remain unchanged.

# TALLBMDeconv 0.1.2

* Align the default resource selection with finalAtlas73_20261128; retain explicit
  legacy selections. Add controlled resource-directory loading and SHA256 checks.
* Document reference access, user-owned flow input, frozen gene/scale settings,
  and the distinction between expression availability and paired accuracy.
* Add final-profile resource and missing-flow regression tests. Numerical kernels,
  sampler defaults and the completed 125-patient fits remain unchanged.

# TALLBMDeconv 0.1.1

* Verify modeled counts and effective flow inputs before reusing benchmark fits;
  missing supplied fits are not silently recomputed.
* Handle partial/empty per-patient flow tables. Strength-zero observations are
  recorded as requested but unused.
* Fix and record the frozen RNG kind and restore caller RNG state.
* Reject parent/component namespace collisions, invalid truth mappings and
  incomplete pseudobulk truth. Export truth coverage and propagate file errors.
* Mark completion only after QA; reject incomplete result reads.
* Frozen references, numerical sampler kernels and 125-patient matrices unchanged.

# TALLBMDeconv 0.1.0

* First functional package: default/custom reference, two-chain fixed-reference
  initial allocation, typed optional flow, file-backed source/expression output,
  same-fit conservation QA and patient-level paired benchmark.
* Distinct benchmark73 and fullAtlas81 resources in the authorised distribution.
* Standardised TALL125_DECONV_V1 released separately without refitting125.
* Public reference redistribution remains subject to author/source approval.
