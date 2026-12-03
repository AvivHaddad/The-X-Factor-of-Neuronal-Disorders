if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("GEOquery")
install.packages(dplyr)
install.packages("caret")
install.packages("e1071")
install.packages("knitr")
install.packages("randomForest")
if (!requireNamespace("rtracklayer", quietly = TRUE)) {
  BiocManager::install("rtracklayer")
}
install.packages(c("httr", "jsonlite"))
install.packages("VennDiagram")

