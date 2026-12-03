path_ALS <- paste0(getwd(),"/ALS/")
name_ALS <- "ALS_GSE112681"

ALS_GSE112681 <-getGEO("GSE112681", GSEMatrix = TRUE, getGPL = FALSE)
ALS_GSE112681 <- ALS_GSE112681[[2]]
saveRDS(ALS_GSE112681, paste0(path_ALS,name_ALS))
ALS_GSE112681 <- readRDS(paste0(path_ALS,name_ALS))

ALS_GSE112681_results <- get_GEO(path_ALS, name_ALS, sex = "Sex:ch1",
                                 diagnosis = "diagnosis:ch1")

ALS_GSE112681_counts <- readRDS(paste0(path_ALS,"caunts_ALS_GSE112681"))
ALS_GSE112681_df <- readRDS(paste0(path_ALS,"df_ALS_GSE112681"))
ALS_GSE112681_train_df <- readRDS(paste0(path_ALS,"train_df_ALS_GSE112681"))

cross.validation(ALS_GSE112681_train_df, 10, 1545, path_ALS, name_ALS)
read.files(path_ALS, paste0(name_ALS,"_all"), 10)
matrix_build(path_ALS, paste0(name_ALS,"_all"), 10,positive = "ALS",control = "CON")


#-----------------------------------------------------------------------------------------------------------------#
ALS_GSE112681_df_female <- filter(ALS_GSE112681_df, ALS_GSE112681_df$sex == "f")
index_female <- rownames(ALS_GSE112681_train_df) %in% ALS_GSE112681_df_female$ID
ALS_GSE112681_train_df_female <- ALS_GSE112681_train_df[index_female,]
saveRDS(ALS_GSE112681_train_df_female,paste0(path_ALS,"Female/train_df_female"))
ALS_GSE112681_train_df_female <- readRDS(paste0(path_ALS,"Female/train_df_female"))

cross.validation(ALS_GSE112681_train_df_female, 10, 1545, paste0(path_ALS,"Female/"), name_ALS)
read.files(paste0(path_ALS,"Female/"), paste0(name_ALS,"_all"), 10)
matrix_build(paste0(path_ALS,"Female/"), paste0(name_ALS,"_all"), 10,positive = "ALS",control = "CON")

#-----------------------------------------------------------------------------------------------------------------#
ALS_GSE112681_df_male <- filter(ALS_GSE112681_df, ALS_GSE112681_df$sex == "m")
index_male <- rownames(ALS_GSE112681_train_df) %in% ALS_GSE112681_df_male$ID
ALS_GSE112681_train_df_male <- ALS_GSE112681_train_df[index_male,]
saveRDS(ALS_GSE112681_train_df_male,paste0(path_ALS,"Male/ALS_GSE112681_train_df_male"))
ALS_GSE112681_train_df_male <- readRDS(paste0(path_ALS,"Male/ALS_GSE112681_train_df_male"))

cross.validation(ALS_GSE112681_train_df_male, 10, 1545, paste0(path_ALS,"Male/"), name_ALS)
read.files(paste0(path_ALS,"Male/"), paste0(name_ALS,"_all"), 10)
matrix_build(paste0(path_ALS,"Male/"), paste0(name_ALS,"_all"), 10,positive = "ALS","CON")

#------------------------------------------------------------------------------------------------------------------#
cross.validation_diff(ALS_GSE112681_train_df_male,ALS_GSE112681_train_df_female, 10, 1545, paste0(path_ALS,"M_train_F_test/"), "ALS_GSE112681_M_train_F_test")
read.files(paste0(path_ALS,"M_train_F_test/"), "ALS_GSE112681_M_train_F_test_all", 10)
matrix_build(paste0(path_ALS,"M_train_F_test/"), "ALS_GSE112681_M_train_F_test_all", 10,positive = "ALS","CON")

#--------------------------------------------------------------------------------------------------------------------#
cross.validation_diff(ALS_GSE112681_train_df_female,ALS_GSE112681_train_df_male, 10, 1545, paste0(path_ALS,"F_train_M_test/"), "ALS_GSE112681_F_train_M_test")
read.files(paste0(path_ALS,"F_train_M_test/"),"ALS_GSE112681_F_train_M_test_all", 10)
matrix_build(paste0(path_ALS,"F_train_M_test/"), "ALS_GSE112681_F_train_M_test_all", 10,positive = "ALS","CON")

#--------------------------------------------------------------------------------------------------------------#

export_results_latex(
  path = path_ALS,
  name = paste0(name_ALS,"_all"),
  tag = "ALS GSE112681",
  model = "SVM"
)

export_results_latex(
  path = path_ALS,
  name = paste0(name_ALS,"_all"),
  tag = "ALS GSE112681",
  model = "KNN"
)

export_results_latex(
  path = path_ALS,
  name = paste0(name_ALS,"_all"),
  tag = "ALS GSE112681",
  model = "RF"
)

#Female
export_results_latex(
  path = paste0(path_ALS,"Female/"),
  name = paste0(name_ALS,"_all"),
  tag = "ALS GSE112681 Female",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_ALS,"Female/"),
  name = paste0(name_ALS,"_all"),
  tag = "ALS GSE112681 Female",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_ALS,"Female/"),
  name = paste0(name_ALS,"_all"),
  tag = "ALS GSE112681 Female",
  model = "RF"
)

#Male
export_results_latex(
  path = paste0(path_ALS,"Male/"),
  name = paste0(name_ALS,"_all"),
  tag = "ALS GSE112681 Male",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_ALS,"Male/"),
  name = paste0(name_ALS,"_all"),
  tag = "ALS GSE112681 Male",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_ALS,"Male/"),
  name = paste0(name_ALS,"_all"),
  tag = "ALS GSE112681 Male",
  model = "RF"
)

#Male -> Female
export_results_latex(
  path = paste0(path_ALS,"M_train_F_test/"),
  name = paste0(name_ALS,"_M_train_F_test_all"),
  tag = "ALS GSE112681 M-train-F-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_ALS,"M_train_F_test/"),
  name = paste0(name_ALS,"_M_train_F_test_all"),
  tag = "ALS GSE112681 M-train-F-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_ALS,"M_train_F_test/"),
  name = paste0(name_ALS,"_M_train_F_test_all"),
  tag = "ALS GSE112681 M-train-F-test",
  model = "RF"
)

#Female -> Male
export_results_latex(
  path = paste0(path_ALS,"F_train_M_test/"),
  name = paste0(name_ALS,"_F_train_M_test_all"),
  tag = "ALS GSE112681 F-train-M-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_ALS,"F_train_M_test/"),
  name = paste0(name_ALS,"_F_train_M_test_all"),
  tag = "ALS GSE112681 F-train-M-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_ALS,"F_train_M_test/"),
  name = paste0(name_ALS,"_F_train_M_test_all"),
  tag = "ALS GSE112681 F-train-M-test",
  model = "RF"
)

#---------------------------------------------------------------------------------#
#Feature Selection
cross.validation(ALS_GSE112681_train_df, 10, 1545, path_ALS, name_ALS,feature_selection = TRUE,positive = "ALS")
read.files(path_ALS, paste0(name_ALS,"_top50"), 10)
matrix_build(path_ALS, paste0(name_ALS,"_top50"), 10,positive = "ALS",control = "CON")

#Female
cross.validation(ALS_GSE112681_train_df_female, 10, 1545, paste0(path_ALS,"Female/"), name_ALS,feature_selection = TRUE,positive = "ALS")
read.files(paste0(path_ALS,"Female/"), paste0(name_ALS,"_top50"), 10)
matrix_build(paste0(path_ALS,"Female/"), paste0(name_ALS,"_top50"), 10,positive = "ALS",control = "CON")

#Male
cross.validation(ALS_GSE112681_train_df_male, 10, 1545, paste0(path_ALS,"Male/"), name_ALS,feature_selection = TRUE,positive = "ALS")
read.files(paste0(path_ALS,"Male/"), paste0(name_ALS,"_top50"), 10)
matrix_build(paste0(path_ALS,"Male/"), paste0(name_ALS,"_top50"), 10,positive = "ALS","CON")

#M->F
cross.validation_diff(ALS_GSE112681_train_df_male,ALS_GSE112681_train_df_female, 10, 1545, paste0(path_ALS,"M_train_F_test/"), "ALS_GSE112681_M_train_F_test",feature_selection = TRUE,positive = "ALS")
read.files(paste0(path_ALS,"M_train_F_test/"), "ALS_GSE112681_M_train_F_test_top50", 10)
matrix_build(paste0(path_ALS,"M_train_F_test/"), "ALS_GSE112681_M_train_F_test_top50", 10,positive = "ALS","CON")

#F->M
cross.validation_diff(ALS_GSE112681_train_df_female,ALS_GSE112681_train_df_male, 10, 1545, paste0(path_ALS,"F_train_M_test/"), "ALS_GSE112681_F_train_M_test",feature_selection = TRUE,positive = "ALS")
read.files(paste0(path_ALS,"F_train_M_test/"),"ALS_GSE112681_F_train_M_test_top50", 10)
matrix_build(paste0(path_ALS,"F_train_M_test/"), "ALS_GSE112681_F_train_M_test_top50", 10,positive = "ALS","CON")


export_results_latex(
  path = path_ALS,
  name = paste0(name_ALS,"_top50"),
  tag = "ALS GSE112681",
  model = "SVM"
)

export_results_latex(
  path = path_ALS,
  name = paste0(name_ALS,"_top50"),
  tag = "ALS GSE112681",
  model = "KNN"
)

export_results_latex(
  path = path_ALS,
  name = paste0(name_ALS,"_top50"),
  tag = "ALS GSE112681",
  model = "RF"
)


#Female
export_results_latex(
  path = paste0(path_ALS,"Female/"),
  name = paste0(name_ALS,"_top50"),
  tag = "ALS GSE112681 Female",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_ALS,"Female/"),
  name = paste0(name_ALS,"_top50"),
  tag = "ALS GSE112681 Female",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_ALS,"Female/"),
  name = paste0(name_ALS,"_top50"),
  tag = "ALS GSE112681 Female",
  model = "RF"
)


#Male
export_results_latex(
  path = paste0(path_ALS,"Male/"),
  name = paste0(name_ALS,"_top50"),
  tag = "ALS GSE112681 Male",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_ALS,"Male/"),
  name = paste0(name_ALS,"_top50"),
  tag = "ALS GSE112681 Male",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_ALS,"Male/"),
  name = paste0(name_ALS,"_top50"),
  tag = "ALS GSE112681 Male",
  model = "RF"
)


#Male -> Female
export_results_latex(
  path = paste0(path_ALS,"M_train_F_test/"),
  name = paste0(name_ALS,"_M_train_F_test_top50"),
  tag = "ALS GSE112681 M-train-F-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_ALS,"M_train_F_test/"),
  name = paste0(name_ALS,"_M_train_F_test_top50"),
  tag = "ALS GSE112681 M-train-F-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_ALS,"M_train_F_test/"),
  name = paste0(name_ALS,"_M_train_F_test_top50"),
  tag = "ALS GSE112681 M-train-F-test",
  model = "RF"
)


#Female -> Male
export_results_latex(
  path = paste0(path_ALS,"F_train_M_test/"),
  name = paste0(name_ALS,"_F_train_M_test_top50"),
  tag = "ALS GSE112681 F-train-M-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_ALS,"F_train_M_test/"),
  name = paste0(name_ALS,"_F_train_M_test_top50"),
  tag = "ALS GSE112681 F-train-M-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_ALS,"F_train_M_test/"),
  name = paste0(name_ALS,"_F_train_M_test_top50"),
  tag = "ALS GSE112681 F-train-M-test",
  model = "RF"
)


export_comparison_latex(
  path = path_ALS,
  name = name_ALS,
  tag = "ALS GSE112681"
)


sf_ALS_1 <-export_feature_stability_latex(
  path = path_ALS,
  name = name_ALS,
  tag = "ALS GSE112681",
  annotation = annotation_ALS,
  annotation_id_column = "ID",
  annotation_gene_column = "Symbol"
)
# Venn diagram
venn_results <- create_feature_venn_diagram(
  path = path_ALS,
  name = name_ALS
)
