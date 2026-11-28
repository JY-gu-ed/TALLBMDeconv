test_that("calibration compares declared configurations and retains manual selection", {
  f<-fixture();truth<-list(counts=f$x,cell_annotations=f$a,
    patient_ids=c("V1","V2","V1","V2","V1","V2"))
  cfgs<-list(off=utils::modifyList(f$cfg,list(flow_strength=0)),
             on=utils::modifyList(f$cfg,list(flow_strength=1)))
  cal<-tall_calibrate(f$bulk,truth,f$ref,configs=cfgs,flow=flow_fixture(),
    split="independent",min_cells=1L,groups=c("Malignant_total","B"))
  expect_named(cal$configurations,c("off","on"))
  expect_identical(cal$manifest$status,"COMPLETE_CONFIGURATION_COMPARISON_NO_AUTOMATIC_SELECTION")
  expect_false(cal$manifest$automatic_optimization)
  expect_false(cal$manifest$automatic_winner_selection)
  expect_null(cal$manifest$selected_configuration)
  expect_true(all(vapply(cal$benchmarks,function(z)all(!z$split_audit$overlap_after_split),logical(1))))
  expect_true(all(c("input_gate_calibration","not_directly_input_group")%in%cal$composition_comparison$evaluation_role))
  for(g in unique(cal$expression_comparison$group)) {
    z<-cal$expression_comparison[cal$expression_comparison$group==g,,drop=FALSE]
    expect_length(unique(z$common_patient_N),1L)
    common<-Reduce(intersect,lapply(cal$benchmarks,function(b) {
      e<-b$expression
      e$patient[e$group==g&e$prediction_available&is.finite(e$RMSE)]
    }))
    expect_equal(unique(z$common_patient_N),length(common))
    for(id in names(cal$benchmarks)) {
      e<-cal$benchmarks[[id]]$expression;e<-e[e$group==g&e$patient%in%common,,drop=FALSE]
      expected<-if(nrow(e))mean(e$RMSE)else NA_real_
      expect_equal(z$mean_RMSE_common[z$candidate_id==id],expected)
    }
  }
  expect_true(file.exists(file.path(cal$path,"calibration.rds")))
  expect_error(tall_calibrate(f$bulk,truth,f$ref,cfgs,out_dir=cal$path),"exists")
})

test_that("calibration eligibility and input errors do not silently change the experiment", {
  f<-fixture();truth<-list(counts=f$x,cell_annotations=f$a,patient_ids=c("V1","V2","V1","V2","V1","V2"))
  expect_error(tall_calibrate(f$bulk,truth,f$ref,configs=list()),"nonempty")
  expect_error(tall_calibrate(f$bulk,truth,f$ref,configs=list(list())),"uniquely named")
  expect_error(tall_calibrate(f$bulk,truth,f$ref,configs=list(a=list(bad=1))),"Unknown")
  expect_error(tall_calibrate(f$bulk,truth,f$ref,configs=list(a=list(),b=list(seeds=c(1,2)))),"identical seeds")
  cfg<-list(short=f$cfg)
  empty<-tall_calibrate(f$bulk,truth,f$ref,configs=cfg,min_cells=1000L,
    groups="Malignant_total")
  expect_equal(nrow(empty$expression_comparison),0L)
  expect_gt(nrow(empty$composition_comparison),0L)
  expect_null(empty$manifest$selected_configuration)
})

test_that("flow can be explicitly enabled after a disabled parent without changing defaults", {
  f<-fixture();point<-flow_fixture(value=.95)
  disabled<-tall_deconv(f$bulk,f$ref,flow=point,
    config=utils::modifyList(f$cfg,list(flow_strength=0)))
  inherited<-tall_add_flow(disabled,point)
  enabled<-tall_add_flow(disabled,point,config=list(flow_strength=1))
  direct<-tall_deconv(f$bulk,f$ref,flow=point,config=f$cfg)
  expect_false(any(inherited$flow$used))
  expect_true(all(enabled$flow$used))
  expect_equal(tall_extract(disabled),tall_extract(inherited),tolerance=0)
  expect_equal(tall_extract(enabled),tall_extract(direct),tolerance=0)
  expect_false(isTRUE(all.equal(tall_extract(enabled),tall_extract(disabled))))
  expect_true(all(tall_verify(enabled$path)$pass))
  expect_error(tall_add_flow(disabled,point,config=list(unrecognised=1)),"Unknown")
})

test_that("zero-row flow audits remain empty when flow is disabled", {
  f<-fixture();empty<-flow_fixture()[FALSE,,drop=FALSE]
  a<-tall_deconv(f$bulk,f$ref,config=f$cfg)
  b<-tall_deconv(f$bulk,f$ref,flow=empty,
    config=utils::modifyList(f$cfg,list(flow_strength=0)))
  expect_equal(nrow(b$flow),0L)
  expect_length(b$flow$used,0L)
  expect_equal(tall_extract(a),tall_extract(b),tolerance=0)
  expect_equal(nrow(TALLBMDeconv:::.fit_flow(b)),0L)
  expect_true(all(tall_verify(b$path)$pass))
})

test_that("all three modules have an executable installed synthetic example", {
  f<-system.file("examples","THREE_MODULES_SYNTHETIC.R",package="TALLBMDeconv")
  expect_true(nzchar(f))
  d<-tempfile("modules_");dir.create(d);old<-setwd(d);on.exit(setwd(old))
  source(f,local=new.env(parent=globalenv()))
  expect_true(file.exists(file.path(d,"three_modules_synthetic/THREE_MODULES_ACCEPTANCE.txt")))
})
