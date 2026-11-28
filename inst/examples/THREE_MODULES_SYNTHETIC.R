# Entirely synthetic software example. Short chains exercise interfaces only.
library(TALLBMDeconv)
root <- file.path(getwd(), "three_modules_synthetic")
if(dir.exists(root) || file.exists(root)) stop("Use a fresh example working directory")
dir.create(root)

# MODULE 1: choose a reference. This public example builds a custom reference.
# The separately authorised default is loaded with tall_load_reference().
x <- matrix(c(20,4,8,3,5,1,18,5,9,3,4,2,2,18,1,16,2,8,
              3,17,2,15,3,9,19,4,8,2,6,1,2,19,1,15,2,9),nrow=6)
rownames(x)<-paste0("G",1:6);colnames(x)<-paste0("REF_CELL_",1:6)
ann <- data.frame(cell_id=colnames(x),group=c("M","M","B","B","M","B"),
  coarse_group=c("Malignant_total","Malignant_total","B_total","B_total","Malignant_total","B_total"),
  compartment=c("malignant","malignant","nonmalignant","nonmalignant","malignant","nonmalignant"))
ref <- tall_build_reference(x,ann,c("REF1","REF2","REF1","REF2","REF3","REF3"),
  reference_id="SYNTHETIC_THREE_MODULES_REFERENCE",
  save_path=file.path(root,"custom_reference.rds"))
ref <- tall_load_reference(path=file.path(root,"custom_reference.rds"))

# MODULE 2: paired development anchors, then separate paired assessment.
dev <- cbind(c(15,5,7,2,4,1),c(2,14,2,12,2,6),
             c(19,3,9,4,5,2),c(4,16,1,13,3,7))
rownames(dev)<-rownames(x);colnames(dev)<-paste0("DEV_CELL_",1:4)
dev_ann<-data.frame(cell_id=colnames(dev),group=c("M","B","M","B"))
dev_truth<-list(counts=dev,cell_annotations=dev_ann,patient_ids=c("DEV1","DEV1","DEV2","DEV2"))
dev_bulk<-cbind(DEV1=rowSums(dev[,1:2]),DEV2=rowSums(dev[,3:4]))
dev_flow<-data.frame(sample_id=c("DEV1","DEV2"),group="B_total",kind="point",
  value=c(.25,.30),measurement_error=.05,denominator_scope="modeled_nucleated",
  original_denominator="synthetic modeled nucleated cells",gate_identity="synthetic B gate")
short <- list(iterations=120L,burnin=40L,thin=4L)
configs <- list(without_flow=utils::modifyList(short,list(flow_strength=0)),
                with_flow=utils::modifyList(short,list(flow_strength=1)))
calibration <- tall_calibrate(dev_bulk,dev_truth,reference=ref,configs=configs,
  split="independent",flow=dev_flow,min_cells=1L,
  groups=c("Malignant_total","B_total"),out_dir=file.path(root,"development_calibration"))
# Explicit illustrative choice; the helper never selects a winner.
chosen_id <- "with_flow"
chosen <- calibration$configurations[[chosen_id]]
saveRDS(list(candidate_id=chosen_id,config=chosen,reference_hash=ref$reference_hash,
  reason="Explicit software-example choice; not an accuracy or optimization claim"),
  file.path(root,"selected_profile.rds"))
test <- cbind(c(16,4,8,3,5,1),c(3,17,2,14,2,8))
rownames(test)<-rownames(x);colnames(test)<-paste0("TEST_CELL_",1:2)
test_truth<-list(counts=test,cell_annotations=data.frame(cell_id=colnames(test),group=c("M","B")),
  patient_ids=c("TEST1","TEST1"))
test_bulk<-cbind(TEST1=rowSums(test))
test_flow<-dev_flow[1,,drop=FALSE];test_flow$sample_id<-"TEST1";test_flow$value<-.35
stopifnot(!length(intersect(colnames(dev_bulk),colnames(test_bulk))))
assessment <- tall_benchmark(test_bulk,test_truth,ref,split="independent",
  flow=test_flow,config=chosen,min_cells=1L,groups=c("Malignant_total","B_total"),
  out_dir=file.path(root,"separate_paired_assessment"))

# MODULE 3: target bulk with no flow, supplied flow, disabled flow, and re-enable.
target <- cbind(TARGET1=rowSums(x[,c(1,3),drop=FALSE]))
target_flow<-dev_flow[1,,drop=FALSE];target_flow$sample_id<-"TARGET1"
unknown<-target_flow;unknown$group<-"Malignant_total";unknown$kind<-"unknown";unknown$value<-NA_real_
target_flow<-rbind(target_flow,unknown)
rna_only <- tall_deconv(target,ref,config=chosen,out_dir=file.path(root,"target_no_flow"))
with_flow <- tall_add_flow(rna_only,target_flow,out_dir=file.path(root,"target_user_flow"))
disabled <- tall_deconv(target,ref,flow=target_flow,
  config=utils::modifyList(chosen,list(flow_strength=0)),out_dir=file.path(root,"target_flow_disabled"))
enabled_again <- tall_add_flow(disabled,target_flow,config=list(flow_strength=1),
  out_dir=file.path(root,"target_flow_enabled_again"))
stopifnot(isTRUE(all.equal(tall_extract(rna_only),tall_extract(disabled),tolerance=0)))
stopifnot(isTRUE(all.equal(tall_extract(with_flow),tall_extract(enabled_again),tolerance=0)))
stopifnot(!any(disabled$flow$used),all(with_flow$flow$used[with_flow$flow$kind!="unknown"]),
  !any(with_flow$flow$used[with_flow$flow$kind=="unknown"]))
for(result in list(rna_only,with_flow,disabled,enabled_again)) {
  stopifnot(all(tall_qc(result)$pass),all(tall_verify(result$path)$pass))
}
stopifnot(!calibration$manifest$automatic_optimization,
  !calibration$manifest$automatic_winner_selection,
  all(!assessment$split_audit$overlap_after_split))
writeLines("PASS_REFERENCE_CALIBRATION_ASSESSMENT_AND_FLOW_SWITCHES",
  file.path(root,"THREE_MODULES_ACCEPTANCE.txt"))
cat("PASS_THREE_MODULES_SYNTHETIC_WORKFLOW\n")
