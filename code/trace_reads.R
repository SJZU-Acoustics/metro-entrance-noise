suppressPackageStartupMessages(library(utils))
suppressPackageStartupMessages(library(readr))
record_data_read <- function(file) {
  if (is.character(file) && length(file)==1L && file.exists(file)) {
    path <- normalizePath(file)
    root <- paste0(normalizePath(getwd()), "/")
    if (startsWith(path, root)) path <- substring(path, nchar(root)+1L)
    cat(path, "\n", sep="", file="verification/input_reads.txt", append=TRUE)
  }
}
for (env in list(asNamespace("readr"), as.environment("package:readr"))) {
  trace("read_csv", where=env, print=FALSE, tracer=quote(record_data_read(file)))
}
trace("read.csv", where=as.environment("package:utils"), print=FALSE,
      tracer=quote(record_data_read(file)))
