test_that("default final resource is explicit and missing is actionable", {
  old <- options(TALLBMDeconv.reference_dir=tempfile("no_resource_"))
  on.exit(options(old))
  expect_error(tall_load_reference(), "authorised finalAtlas73_20261128")
  expect_error(tall_deconv(fixture()$bulk), "authorised finalAtlas73_20261128")
  # Explicit custom resources are independent of default-resource installation.
  f <- fixture(); p <- tempfile(fileext=".rds"); saveRDS(f$ref,p)
  expect_identical(tall_load_reference(p)$reference_hash,f$ref$reference_hash)
})

test_that("final resource checks file hash before identity", {
  d <- tempfile("resource_");dir.create(d)
  old <- options(TALLBMDeconv.reference_dir=d);on.exit(options(old))
  p <- file.path(d,"finalAtlas73_20261128.rds");saveRDS(fixture()$ref,p)
  expect_error(tall_load_reference(), "requires SHA256SUMS")
  manifest <- file.path(d,"SHA256SUMS.txt")
  writeLines(paste0(strrep("0",64),"  ",basename(p)),manifest)
  expect_error(tall_load_reference(), "SHA256 mismatch")
  writeLines(paste0(digest::digest(p,file=TRUE,algo="sha256"),"  ",basename(p)),manifest)
  expect_error(tall_load_reference(), "identity or dimensions")
})

test_that("a synthetic compatible resource loads via option and environment", {
  # Software-schema fixture only: no atlas cells, patient values or accuracy claim.
  r <- fixture()$ref
  ids <- c("Malignant_total",paste0("SYNTHETIC_NORMAL_",1:21))
  r$reference_id <- "TALL_ATLAS_FINAL_FIXED_20261128_REF73"
  r$patients <- paste0("SYNTHETIC_DONOR_",1:73)
  r$genes <- paste0("SYNTHETIC_GENE_",1:15976)
  r$phi <- matrix(1/15976,22,15976,dimnames=list(ids,r$genes))
  r$cell_sizes <- setNames(rep(1,22),ids)
  r$groups <- data.frame(component_id=ids,coarse_group=ids,
    compartment=c("malignant",rep("nonmalignant",21)),role="primary_report")
  r$reference_hash <- TALLBMDeconv:::.hash(list(r$phi,r$groups,r$patients,r$cell_sizes))
  d<-tempfile("synthetic_resource_");dir.create(d)
  p<-file.path(d,"finalAtlas73_20261128.rds");saveRDS(r,p)
  writeLines(paste0(digest::digest(p,file=TRUE,algo="sha256"),"  ",basename(p)),file.path(d,"SHA256SUMS.txt"))
  old<-options(TALLBMDeconv.reference_dir=d);on.exit(options(old))
  expect_identical(tall_load_reference()$reference_hash,r$reference_hash)
  prior<-Sys.getenv("TALLBMDECONV_REFERENCE_DIR",unset=NA_character_)
  on.exit(if(is.na(prior))Sys.unsetenv("TALLBMDECONV_REFERENCE_DIR")else Sys.setenv(TALLBMDECONV_REFERENCE_DIR=prior),add=TRUE)
  options(TALLBMDeconv.reference_dir=NULL);Sys.setenv(TALLBMDECONV_REFERENCE_DIR=d)
  expect_identical(tall_load_reference()$reference_hash,r$reference_hash)
})

test_that("flow weighting uses modeled genes and does not alter missing samples", {
  f<-fixture();a<-tall_deconv(f$bulk,f$ref,config=f$cfg)
  b<-tall_add_flow(a,flow_fixture("V1",value=.85))
  expect_identical(unname(tall_extract(a)["V2",]),unname(tall_extract(b)["V2",]))
  cfg<-TALLBMDeconv:::.config(list())
  expect_equal(cfg$iterations,40000L);expect_equal(cfg$burnin,20000L)
  expect_equal(cfg$thin,4L);expect_equal(cfg$seeds,c(123L,20261110L))
  expect_equal(cfg$alpha,1e-8);expect_equal(cfg$flow_strength,1)
  expect_false(isTRUE(all.equal(tall_extract(a)["V1",],tall_extract(b)["V1",])))
})
