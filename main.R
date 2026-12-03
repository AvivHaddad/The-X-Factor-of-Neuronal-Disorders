#source(paste0(getwd(),"Packages.R"))
#source(paste0(getwd(),"Librerys.R"))
source(paste0(getwd(),"Annotations.R"))
source(paste0(getwd(),"Fanctions.R"))
source(paste0(getwd(),"AD - GSE313307.R"))
source(paste0(getwd(), "BD - GSE5388.R"))
source(paste0(getwd(), "AD - GSE131617.R"))
source(paste0(getwd(),"ALS - GSE112681.R"))

#---------------------------------------------------------------------------------------------------------------------------------#
# Create one master gene-description table
master_gene_table <- create_master_gene_table(
  stability_objects = list(
    "AD GSE313307" = sf_ad_07,
    "AD GSE131617" = sf_AD_17,
    "BD GSE5388" = sf_bd_1,
    "ALS GSE112681" = sf_ALS_1
  ),
  output_file = file.path(
    getwd(),
    "master_gene_descriptions.csv"
  )
)

