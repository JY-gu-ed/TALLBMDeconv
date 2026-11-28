# Non-executed deployment template; paths below are user-supplied inputs.
# See PUBLIC_EXAMPLE.R for a fully executable synthetic workflow.
loadNamespace("BayesPrism")
library(TALLBMDeconv)
Sys.setenv(TALLBMDECONV_REFERENCE_DIR = "/secure/reference_bundle")
ref <- tall_load_reference()
bulk <- as.matrix(read.delim("/secure/bulk_raw_counts.tsv", row.names=1,
                              check.names=FALSE))
# Default parameters are the frozen 40,000/20,000/thin4, two-chain profile.
rna_only <- tall_deconv(bulk, reference=ref, out_dir="new_rna_only")
flow <- read.delim("/secure/my_audited_flow.tsv", check.names=FALSE)
# Values and bounds must be fractions from 0 to 1, not percentages.
# Group IDs must match ref$groups$component_id or ref$groups$coarse_group.
# Populate measured point/lower/interval observations only; omit missing rows
# or mark them unknown. Confirm identity and denominator before fitting.
assisted <- tall_add_flow(rna_only, flow, out_dir="new_flow_assisted")
tall_extract(rna_only, "composition_rna")
tall_extract(assisted, "composition_rna")
tall_extract(rna_only, "expression", "Malignant_total")
tall_extract(assisted, "expression", "Malignant_total")
# Keep the two arms separate for cohort analysis; do not splice patients.
tall_qc(rna_only)
tall_qc(assisted)
