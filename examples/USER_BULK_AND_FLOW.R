# Deployment template: replace paths and supply your own data.
loadNamespace("BayesPrism")
library(TALLBMDeconv)

# MODULE 1 -- choose ONE reference path.
Sys.setenv(TALLBMDECONV_REFERENCE_DIR="/secure/authorised_reference_bundle")
ref <- tall_load_reference()
# Alternative: ref <- tall_load_reference(path="/secure/my_reference.rds")
# Alternative: ref <- tall_build_reference(scrna_counts,cell_annotations,
#   patient_ids,reference_id="my_reference_v1",save_path="/secure/my_reference.rds")

# MODULE 2 -- default configuration needs no local paired data.
cfg <- list()
# Optional paired assessment, without changing settings:
# assessment <- tall_benchmark(paired_bulk,paired_truth,ref,split="independent",
#   flow=paired_flow_or_NULL,out_dir="new_paired_assessment")
# Use split="holdout" when all anchor patients must be removed from reference.
# Optional development calibration, then EXPLICIT selection:
# cal <- tall_calibrate(development_bulk,development_truth,ref,
#   configs=list(without_flow=list(flow_strength=0),with_flow=list(flow_strength=1)),
#   flow=development_flow,split="independent",out_dir="new_calibration")
# cfg <- cal$configurations[["with_flow"]]  # user decision, not automatic
# final_assessment <- tall_benchmark(separate_paired_bulk,separate_paired_truth,
#   ref,split="independent",flow=separate_flow,config=cfg,
#   out_dir="new_separate_assessment")

# MODULE 3 -- run each target cohort consistently; keep the two arms separate.
rna_only <- tall_deconv(bulk_raw_counts,ref,config=cfg,out_dir="new_rna_only")
assisted <- tall_add_flow(rna_only,my_audited_flow,
  config=list(flow_strength=1),out_dir="new_user_flow")
# No flow data: stop after rna_only. Missing groups in a supplied table are
# omitted or marked unknown; never turn missing values into measured zeros.
tall_extract(rna_only,"composition_rna")
tall_extract(assisted,"expression","Malignant_total")
tall_qc(rna_only)
tall_qc(assisted)
