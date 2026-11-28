# TALLBMDeconv v0.1.3

Three interoperable modules for reference selection, user paired assessment/calibration, and optional user flow.

- Load an authorised default reference or import/build a custom reference.
- New `tall_calibrate()` compares declared configurations on shared inputs and common eligible patients; users explicitly select settings and assess them on separate patients.
- `tall_add_flow()` accepts audited configuration overrides, including re-enabling flow after a disabled run. Missing observations stay unknown.
- Fix disabled-flow audit handling for patients with zero observation rows.
- Installed Chinese/English guides and an executable synthetic three-module example.

The numerical inference kernel and default scientific configuration are unchanged. v0.1.2 remains available. This release contains code and synthetic examples only; no patient data or single-cell reference is included.
