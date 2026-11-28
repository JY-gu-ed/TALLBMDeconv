\name{tall_calibrate}
\alias{tall_calibrate}
\title{Compare user-declared configurations on paired development anchors}
\usage{
tall_calibrate(bulk, scrna, reference = NULL, configs,
  split = c("independent", "holdout", "lopo"), flow = NULL,
  min_cells = 20L, groups = NULL,
  out_dir = tempfile("TALL_calibration_"))
}
\arguments{
\item{bulk}{Genes by paired development patients raw counts.}
\item{scrna}{Paired truth accepted by tall_benchmark.}
\item{reference}{A tall_reference or RDS path; NULL loads the authorised default.}
\item{configs}{Nonempty, uniquely named list of sampler override lists. Seeds must be identical across candidates. No search grid is generated.}
\item{split}{independent, holdout or lopo, as in tall_benchmark.}
\item{flow}{Optional audited observations shared by all candidates. Set flow_strength=0 for a candidate that records but does not use these inputs.}
\item{min_cells, groups}{Expression eligibility and predeclared evaluation groups.}
\item{out_dir}{New output directory; existing results are never overwritten.}
}
\value{A list with configurations, per-candidate benchmarks, composition and expression comparisons, and a development manifest. No winner is selected.}
\description{Compare user-declared configurations on paired development anchors. Reports available-prediction and common-patient expression errors separately. Select a configuration explicitly, then assess it on separate paired patients.}
