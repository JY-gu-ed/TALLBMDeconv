# Reference access and version selection

## Two separate resources

The public repository contains code and synthetic examples. It contains no
patient bulk, FCS, clinical table, donor expression cube or patient-derived atlas.

The default selector `finalAtlas73_20261128` identifies a separately controlled,
versioned malignant-total and normal-lineage reference. Historical `benchmark73`
and `fullAtlas81` remain explicit legacy selections; they are not silently used
as substitutes. Reference-specific scientific provenance and validation results
are supplied separately with authorised research resources.

## Obtaining the reference

Contact the maintainer listed in DESCRIPTION to request the authorised reference
bundle. Access depends on institutional and source-data permissions; there is no
public reference-download endpoint or automatic entitlement. A donor-aggregated
reference remains patient-derived data and is not licensed by the code's GPL-3.

The authorised bundle contains `finalAtlas73_20261128.rds`, a SHA256 manifest,
group/gene dictionaries and provenance. Keep it outside the public repository.

```r
Sys.setenv(TALLBMDECONV_REFERENCE_DIR = "/secure/reference_bundle")
ref <- tall_load_reference()       # verifies file hash, schema and final identity
# Or: options(TALLBMDeconv.reference_dir = "/secure/reference_bundle")
# Explicit custom reference; no inherited atlas-validation claim:
custom <- tall_load_reference(path = "/secure/my_reference.rds")
```

Missing resources fail with an actionable error; the code does not fabricate a
reference, fetch controlled data or fall back to the legacy full atlas.
Users without atlas permission can build a reference with `tall_build_reference`
and evaluate it using their own matched patients with `tall_benchmark`.
