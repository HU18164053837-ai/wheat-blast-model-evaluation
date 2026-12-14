# Run from repository root, after either workflow.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1, args %in% c("quick","full"))
for (id in c("1","2","S3")) {
  name <- paste0("Table",id,".csv")
  read <- function(path) read.csv(file.path(path,name),colClasses="character",
                                 fileEncoding="UTF-8",check.names=FALSE)
  ref <- read("results/manuscript_tables")
  got <- read(file.path("reproduced",args,"tables"))
  clean <- function(z) trimws(gsub("[[:space:]]+", " ", gsub("−","-",z,fixed=TRUE)))
  if (id=="S3") {
    ci <- do.call(rbind,strsplit(clean(ref[[6]])," to ",fixed=TRUE))
    ref <- data.frame(ref[1:5],ci,ref[7])
  }
  stopifnot(identical(dim(ref),dim(got)))
  for (j in seq_along(got)) {
    a <- clean(ref[[j]])
    b <- clean(got[[j]])
    if (all(grepl("^-?[0-9.]+$",a))) {
      a <- as.numeric(a)
      b <- as.numeric(b)
    }
    if (!identical(a,b)) stop(name, " differs in ",names(got)[j],": row ",paste(which(a!=b),collapse=","))
  }
  message(name, ": all body cells agree")
}
