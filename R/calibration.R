#' Compare user-declared configurations on paired development anchors
#' @param bulk Genes by paired development patients raw counts.
#' @param scrna Paired truth accepted by tall_benchmark.
#' @param reference A tall_reference or RDS path; NULL loads the authorised default.
#' @param configs Nonempty, uniquely named list of sampler override lists.
#'   Seeds must be identical across candidates. No search grid is generated.
#' @param split independent, holdout or lopo, as in tall_benchmark.
#' @param flow Optional audited observations shared by all candidates. Set
#'   flow_strength=0 for a candidate that records but does not use these inputs.
#' @param min_cells,groups Expression eligibility and predeclared evaluation groups.
#' @param out_dir New output directory; existing results are never overwritten.
#' @return A list with configurations, per-candidate benchmarks, composition and
#'   expression comparisons, and a development manifest. No winner is selected.
#' @export
tall_calibrate <- function(bulk, scrna, reference=NULL, configs,
                           split=c("independent","holdout","lopo"), flow=NULL,
                           min_cells=20L, groups=NULL,
                           out_dir=tempfile("TALL_calibration_")) {
  split <- match.arg(split)
  .check_counts(bulk)
  ref <- if(is.null(reference)) tall_load_reference() else reference
  if(is.character(ref)) ref <- tall_load_reference(ref)
  .validate_reference(ref)
  if(!is.list(configs) || !length(configs) || is.null(names(configs)) ||
     anyNA(names(configs)) || any(!nzchar(names(configs))) ||
     anyDuplicated(names(configs)) || !all(vapply(configs,is.list,logical(1))))
    stop("configs must be a nonempty uniquely named list of configuration lists")
  cfgs <- lapply(configs,.config)
  if(!all(vapply(cfgs,function(z)isTRUE(all.equal(as.numeric(z$seeds),
      as.numeric(cfgs[[1]]$seeds),tolerance=0)),logical(1))))
    stop("Use identical seeds across calibration candidates")
  if(file.exists(out_dir) || dir.exists(out_dir)) stop("Calibration output exists; use a new directory")
  dir.create(out_dir,recursive=TRUE)
  out_dir <- normalizePath(out_dir,winslash="/")
  cfg_table <- do.call(rbind,lapply(names(cfgs),function(id) {
    z <- cfgs[[id]]
    data.frame(candidate_id=id,iterations=z$iterations,burnin=z$burnin,
      thin=z$thin,seeds=paste(z$seeds,collapse=";"),alpha=z$alpha,
      flow_strength=z$flow_strength,stringsAsFactors=FALSE)
  }))
  .write_tsv(cfg_table,file.path(out_dir,"configurations.tsv"))
  manifest <- list(schema_version="1.0",status="RUNNING",
    purpose="paired_development_configuration_comparison",
    automatic_optimization=FALSE,automatic_winner_selection=FALSE,
    selected_configuration=NULL,reference_id=ref$reference_id,
    reference_hash=ref$reference_hash,anchor_patients=colnames(bulk),split=split,
    input_hash=.hash(bulk),flow_hash=.hash(flow),candidates=names(cfgs),
    expression_scale="log2(CPM+1)",composition_error_unit="percentage_points",
    expression_comparison="available-prediction means and common-patient means reported separately",
    validation_instruction="Use separate paired patients for a final assessment after selecting a configuration")
  write_manifest <- function() jsonlite::write_json(manifest,
    file.path(out_dir,"CALIBRATION_MANIFEST.json"),auto_unbox=TRUE,pretty=TRUE,null="null")
  write_manifest()
  result <- tryCatch({
    benches <- vector("list",length(cfgs));names(benches)<-names(cfgs)
    for(i in seq_along(cfgs)) {
      id<-names(cfgs)[i]
      benches[[id]]<-tall_benchmark(bulk,scrna,ref,split=split,flow=flow,
        min_cells=min_cells,groups=groups,config=cfgs[[id]],
        out_dir=file.path(out_dir,sprintf("candidate_%03d",i)))
    }
    composition_rows<-lapply(names(benches),function(id) {
      z<-benches[[id]]$composition_summary
      if(!nrow(z))return(NULL)
      data.frame(candidate_id=id,z,stringsAsFactors=FALSE,check.names=FALSE)
    })
    comp<-if(any(lengths(composition_rows)>0))do.call(rbind,composition_rows)else data.frame()
    group_ids<-unique(unlist(lapply(benches,function(b)if(nrow(b$expression))as.character(b$expression$group)else character())))
    expr_rows<-list()
    average<-function(x)if(any(is.finite(x)))mean(x[is.finite(x)])else NA_real_
    for(g in group_ids) {
      tables<-lapply(benches,function(b) {
        z<-b$expression
        if(!nrow(z))return(data.frame())
        z[z$group==g,,drop=FALSE]
      })
      available_patients<-lapply(tables,function(z) {
        if(!nrow(z))return(character())
        as.character(z$patient[z$prediction_available & is.finite(z$RMSE)])
      })
      common<-Reduce(intersect,available_patients)
      for(id in names(tables)) {
        z<-tables[[id]]
        if(!nrow(z)) {
          row<-data.frame(candidate_id=id,group=g,truth_eligible_N=0L,prediction_available_N=0L,
            mean_RMSE_available=NA_real_,common_patient_N=length(common),mean_RMSE_common=NA_real_,
            reference_mean_RMSE_common=NA_real_,improvement_over_mean_common=NA_real_,input_gate_N=0L)
        } else {
          cz<-z[z$patient%in%common,,drop=FALSE]
          row<-data.frame(candidate_id=id,group=g,truth_eligible_N=nrow(z),
            prediction_available_N=sum(z$prediction_available & is.finite(z$RMSE)),
            mean_RMSE_available=average(z$RMSE),common_patient_N=length(common),
            mean_RMSE_common=average(cz$RMSE),reference_mean_RMSE_common=average(cz$reference_mean_RMSE),
            improvement_over_mean_common=average(cz$reference_mean_RMSE-cz$RMSE),
            input_gate_N=sum(z$composition_gate_input))
        }
        expr_rows[[length(expr_rows)+1L]]<-row
      }
    }
    expr<-if(length(expr_rows))do.call(rbind,expr_rows)else data.frame()
    .write_tsv(comp,file.path(out_dir,"composition_comparison.tsv"))
    .write_tsv(expr,file.path(out_dir,"expression_comparison.tsv"))
    manifest$status<-"COMPLETE_CONFIGURATION_COMPARISON_NO_AUTOMATIC_SELECTION"
    out<-list(configurations=cfgs,benchmarks=benches,composition_comparison=comp,
      expression_comparison=expr,manifest=manifest,path=out_dir)
    saveRDS(out,file.path(out_dir,"calibration.rds"))
    out
  },error=function(e) {
    manifest$status<<-"FAILED";manifest$error<<-conditionMessage(e)
    write_manifest();stop(e)
  })
  write_manifest()
  result
}
