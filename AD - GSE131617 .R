path_AD <- paste0(getwd(),"/AD/")
name_AD_17 <- "AD_GSE131617"

AD_GSE131617<-getGEO("GSE131617", GSEMatrix = TRUE, getGPL = FALSE)
AD_GSE131617<- AD_GSE131617[[1]]
saveRDS(AD_GSE131617, paste0(path_AD,name_AD_17))
AD_GSE131617<- readRDS(paste0(path_AD,name_AD_17))


AD_GSE131617_results <- get_GEO(path_AD, name_AD_17, sex = "Sex:ch1",
                              diagnosis = "description")

AD_GSE131617_counts <- readRDS(paste0(path_AD,"caunts_AD_GSE131617"))
AD_GSE131617_df <- readRDS(paste0(path_AD,"df_AD_GSE131617"))
AD_GSE131617_train_df <- AD_GSE131617_results$gse_train_df
AD_GSE131617_train_df$group <- ifelse(grepl("_0_",AD_GSE131617_train_df$group), 0, 1)
saveRDS(AD_GSE131617_train_df ,paste0(path_AD,"train_df_AD_GSE131617"))
AD_GSE131617_train_df <- readRDS(paste0(path_AD,"train_df_AD_GSE131617"))

#Creating the donor id to use in the cross validation. This makes sure that each donor can be either in the training
#or testing data, not both.
descriptions <- trimws(
  as.character(AD_GSE131617_df$diagnosis)
)
AD_GSE131617_df$donor_id <- sub(
  "_(EC|FC|TC)$",
  "",
  descriptions
)
sample_match <- match(
  rownames(AD_GSE131617_train_df),
  AD_GSE131617_df$ID
)

stopifnot(
  !anyDuplicated(AD_GSE131617_df$ID),
  !anyNA(sample_match)
)

donor_ids <- AD_GSE131617_df$donor_id[sample_match]
cross.validation(AD_GSE131617_train_df, 10, 1545, path_AD, name_AD_17, donor_id = AD_GSE131617_df$donor_id,feature_selection = FALSE, n_features = 50, positive = NULL)
read.files(path_AD, paste0(name_AD_17,"_all"), 10)
matrix_build(path_AD, paste0(name_AD_17,"_all"), 10)

#---------------------------------------------------------------------------------------------------------------------#
AD_GSE131617_df_female <- filter(AD_GSE131617_df, AD_GSE131617_df$sex == "F")
index_female <- rownames(AD_GSE131617_train_df) %in% AD_GSE131617_df_female$ID
AD_GSE131617_train_df_female <- AD_GSE131617_train_df[index_female,]
saveRDS(AD_GSE131617_train_df_female,paste0(path_AD,"Female/AD_GSE131617_train_ds_female"))
AD_GSE131617_train_df_female <- readRDS(paste0(path_AD,"Female/AD_GSE131617_train_ds_female"))
donor_id_female <- AD_GSE131617_df$donor_id[index_female]

#cross.validation(AD_GSE131617_train_df_female, 10, 1545, paste0(path_AD,"Female/"), name_AD_17,donor_id = AD_GSE131617_df$donor_id)
#Wasn't able as there are not enogh donors.
cross.validation(AD_GSE131617_train_df_female, 3, 12333, paste0(path_AD,"Female/"), "AD_GSE131617",donor_id = donor_id_female,feature_selection = FALSE, n_features = 50, positive = NULL)
read.files(paste0(path_AD,"Female/"), "AD_GSE131617_all", 3)
matrix_build(paste0(path_AD,"Female/"), "AD_GSE131617_all", 3)

#-----------------------------------------------------------------------------------------------------------------#
AD_GSE131617_df_male <- filter(AD_GSE131617_df, AD_GSE131617_df$sex == "M")
index_male <- rownames(AD_GSE131617_train_df) %in% AD_GSE131617_df_male$ID
AD_GSE131617_train_df_male <- AD_GSE131617_train_df[index_male,]
saveRDS(AD_GSE131617_train_df_male,paste0(path_AD,"Male/AD_GSE131617_train_df_male"))
AD_GSE131617_train_df_male <- readRDS(paste0(path_AD,"Male/AD_GSE131617_train_df_male"))
donor_id_male <- AD_GSE131617_df$donor_id[index_male]

#cross.validation(AD_GSE131617_train_df_male, 10, 1545, paste0(path_AD,"Male/"), name_AD_17,donor_id = donor_id_male)
#Wasn't able as there are not enogh donors.
#cross.validation(AD_GSE131617_train_df_male, 5, 12333, paste0(path_AD,"Male/"), "AD_GSE131617_5_Folds")
#read.files(paste0(path_AD,"Male/"), "AD_GSE131617_5_Folds", 5)
#matrix_build(paste0(path_AD,"Male/"), "AD_GSE131617_5_Folds", 5)
cross.validation(AD_GSE131617_train_df_male, 3, 12333, paste0(path_AD,"Male/"), "AD_GSE131617",donor_id = donor_id_male)
read.files(paste0(path_AD,"Male/"), "AD_GSE131617_all", 3)
matrix_build(paste0(path_AD,"Male/"), "AD_GSE131617_all", 3)

#-----------------------------------------------------------------------------------------------------------------#
cross.validation_diff(AD_GSE131617_train_df_male,AD_GSE131617_train_df_female, 10, 1545, paste0(path_AD,"M_train_F_test/"), "AD_GSE131617_M_train_F_test")
read.files(paste0(path_AD,"M_train_F_test/"), "AD_GSE131617_M_train_F_test_all", 10)
matrix_build(paste0(path_AD,"M_train_F_test/"), "AD_GSE131617_M_train_F_test_all", 10)

#-----------------------------------------------------------------------------------------------------------------#
cross.validation_diff(AD_GSE131617_train_df_female,AD_GSE131617_train_df_male, 10, 1545, paste0(path_AD,"F_train_M_test/"), "AD_GSE131617_F_train_M_test")
read.files(paste0(path_AD,"F_train_M_test/"), "AD_GSE131617_F_train_M_test_all", 10)
matrix_build(paste0(path_AD,"F_train_M_test/"), "AD_GSE131617_F_train_M_test_all", 10)

export_results_latex(
  path = path_AD,
  name = paste0(name_AD_17,"_all"),
  tag = "AD GSE131617",
  model = "SVM"
)

export_results_latex(
  path = path_AD,
  name = paste0(name_AD_17,"_all"),
  tag = "AD GSE131617",
  model = "KNN"
)

export_results_latex(
  path = path_AD,
  name = paste0(name_AD_17,"_all"),
  tag = "AD GSE131617",
  model = "RF"
)


#Female
export_results_latex(
  path = paste0(path_AD,"Female/"),
  name = paste0(name_AD_17,"_all"),
  tag = "AD GSE131617 Female",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_AD,"Female/"),
  name = paste0(name_AD_17,"_all"),
  tag = "AD GSE131617 Female",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_AD,"Female/"),
  name = paste0(name_AD_17,"_all"),
  tag = "AD GSE131617 Female",
  model = "RF"
)

#Male
export_results_latex(
  path = paste0(path_AD,"Male/"),
  name = paste0(name_AD_17,"_all"),
  tag = "AD GSE131617 Male",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_AD,"Male/"),
  name = paste0(name_AD_17,"_all"),
  tag = "AD GSE131617 Male",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_AD,"Male/"),
  name = paste0(name_AD_17,"_all"),
  tag = "AD GSE131617 Male",
  model = "RF"
)

#Male -> Female
export_results_latex(
  path = paste0(path_AD,"M_train_F_test/"),
  name = paste0(name_AD_17,"_M_train_F_test_all"),
  tag = "AD GSE131617 M-train-F-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_AD,"M_train_F_test/"),
  name = paste0(name_AD_17,"_M_train_F_test_all"),
  tag = "AD GSE131617 M-train-F-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_AD,"M_train_F_test/"),
  name = paste0(name_AD_17,"_M_train_F_test_all"),
  tag = "AD GSE131617 M-train-F-test",
  model = "RF"
)

#Female -> Male
export_results_latex(
  path = paste0(path_AD,"F_train_M_test/"),
  name = paste0(name_AD_17,"_F_train_M_test_all"),
  tag = "AD GSE131617 F-train-M-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_AD,"F_train_M_test/"),
  name = paste0(name_AD_17,"_F_train_M_test_all"),
  tag = "AD GSE131617 F-train-M-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_AD,"F_train_M_test/"),
  name = paste0(name_AD_17,"_F_train_M_test_all"),
  tag = "AD GSE131617 F-train-M-test",
  model = "RF"
)

#----------------------------------------------------------------------------#
#Feature Selection
cross.validation(AD_GSE131617_train_df, 10, 1545, path_AD, name_AD_17, donor_id = AD_GSE131617_df$donor_id,feature_selection = TRUE, n_features = 50, positive = "1")
read.files(path_AD, paste0(name_AD_17,"_top50"), 10)
matrix_build(path_AD, paste0(name_AD_17,"_top50"), 10)

#Female
cross.validation(AD_GSE131617_train_df_female, 3, 12333, paste0(path_AD,"Female/"), "AD_GSE131617",donor_id = donor_id_female,feature_selection = TRUE, n_features = 50, positive = "1")
read.files(paste0(path_AD,"Female/"), "AD_GSE131617_top50", 3)
matrix_build(paste0(path_AD,"Female/"), "AD_GSE131617_top50", 3)

#Male
cross.validation(AD_GSE131617_train_df_male, 3, 12333, paste0(path_AD,"Male/"), "AD_GSE131617",donor_id = donor_id_male,feature_selection = TRUE, n_features = 50, positive = "1")
read.files(paste0(path_AD,"Male/"), "AD_GSE131617_top50", 3)
matrix_build(paste0(path_AD,"Male/"), "AD_GSE131617_top50", 3)

#M->F
cross.validation_diff(AD_GSE131617_train_df_male,AD_GSE131617_train_df_female, 10, 1545, paste0(path_AD,"M_train_F_test/"), "AD_GSE131617_M_train_F_test",feature_selection = TRUE, n_features = 50, positive = "1")
read.files(paste0(path_AD,"M_train_F_test/"), "AD_GSE131617_M_train_F_test_top50", 10)
matrix_build(paste0(path_AD,"M_train_F_test/"), "AD_GSE131617_M_train_F_test_top50", 10)

#F->M
cross.validation_diff(AD_GSE131617_train_df_female,AD_GSE131617_train_df_male, 10, 1545, paste0(path_AD,"F_train_M_test/"), "AD_GSE131617_F_train_M_test",feature_selection = TRUE, n_features = 50, positive = "1")
read.files(paste0(path_AD,"F_train_M_test/"), "AD_GSE131617_F_train_M_test_top50", 10)
matrix_build(paste0(path_AD,"F_train_M_test/"), "AD_GSE131617_F_train_M_test_top50", 10)

export_results_latex(
  path = path_AD,
  name = paste0(name_AD_17,"_top50"),
  tag = "AD GSE131617",
  model = "SVM"
)

export_results_latex(
  path = path_AD,
  name = paste0(name_AD_17,"_top50"),
  tag = "AD GSE131617",
  model = "KNN"
)

export_results_latex(
  path = path_AD,
  name = paste0(name_AD_17,"_top50"),
  tag = "AD GSE131617",
  model = "RF"
)

#Female
export_results_latex(
  path = paste0(path_AD,"Female/"),
  name = paste0(name_AD_17,"_top50"),
  tag = "AD GSE131617 Female",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_AD,"Female/"),
  name = paste0(name_AD_17,"_top50"),
  tag = "AD GSE131617 Female",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_AD,"Female/"),
  name = paste0(name_AD_17,"_top50"),
  tag = "AD GSE131617 Female",
  model = "RF"
)


#Male
export_results_latex(
  path = paste0(path_AD,"Male/"),
  name = paste0(name_AD_17,"_top50"),
  tag = "AD GSE131617 Male",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_AD,"Male/"),
  name = paste0(name_AD_17,"_top50"),
  tag = "AD GSE131617 Male",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_AD,"Male/"),
  name = paste0(name_AD_17,"_top50"),
  tag = "AD GSE131617 Male",
  model = "RF"
)


#Male -> Female
export_results_latex(
  path = paste0(path_AD,"M_train_F_test/"),
  name = paste0(name_AD_17,"_M_train_F_test_top50"),
  tag = "AD GSE131617 M-train-F-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_AD,"M_train_F_test/"),
  name = paste0(name_AD_17,"_M_train_F_test_top50"),
  tag = "AD GSE131617 M-train-F-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_AD,"M_train_F_test/"),
  name = paste0(name_AD_17,"_M_train_F_test_top50"),
  tag = "AD GSE131617 M-train-F-test",
  model = "RF"
)

#Female -> Male
export_results_latex(
  path = paste0(path_AD,"F_train_M_test/"),
  name = paste0(name_AD_17,"_F_train_M_test_top50"),
  tag = "AD GSE131617 F-train-M-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_AD,"F_train_M_test/"),
  name = paste0(name_AD_17,"_F_train_M_test_top50"),
  tag = "AD GSE131617 F-train-M-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_AD,"F_train_M_test/"),
  name = paste0(name_AD_17,"_F_train_M_test_top50"),
  tag = "AD GSE131617 F-train-M-test",
  model = "RF"
)



female <- readRDS(paste0(path_AD,"Female/metrics_svm_AD_GSE131617_all"))
saveRDS(female,paste0(path_AD,"Female/metrics_svm_AD_GSE131617_all"))
male <- readRDS(paste0(path_AD,"Male/metrics_svm_AD_GSE131617_all"))
saveRDS(male,paste0(path_AD,"Male/metrics_svm_AD_GSE131617_all"))
female <- readRDS(paste0(path_AD,"Female/metrics_knn_AD_GSE131617_all"))
saveRDS(female,paste0(path_AD,"Female/metrics_knn_AD_GSE131617_all"))
male <- readRDS(paste0(path_AD,"Male/metrics_knn_AD_GSE131617_all"))
saveRDS(male,paste0(path_AD,"Male/metrics_knn_AD_GSE131617_all"))
female <- readRDS(paste0(path_AD,"Female/metrics_rf_AD_GSE131617_all"))
saveRDS(female,paste0(path_AD,"Female/metrics_rf_AD_GSE131617_all"))
male <- readRDS(paste0(path_AD,"Male/metrics_rf_AD_GSE131617_all"))
saveRDS(male,paste0(path_AD,"Male/metrics_rf_AD_GSE131617_all"))

female <- readRDS(paste0(path_AD,"Female/metrics_svm_AD_GSE131617_top50"))
saveRDS(female,paste0(path_AD,"Female/metrics_svm_AD_GSE131617_top50"))
male <- readRDS(paste0(path_AD,"Male/metrics_svm_AD_GSE131617_top50"))
saveRDS(male,paste0(path_AD,"Male/metrics_svm_AD_GSE131617_top50"))
female <- readRDS(paste0(path_AD,"Female/metrics_knn_AD_GSE131617_top50"))
saveRDS(female,paste0(path_AD,"Female/metrics_knn_AD_GSE131617_top50"))
male <- readRDS(paste0(path_AD,"Male/metrics_knn_AD_GSE131617_top50"))
saveRDS(male,paste0(path_AD,"Male/metrics_knn_AD_GSE131617_top50"))
female <- readRDS(paste0(path_AD,"Female/metrics_rf_AD_GSE131617_top50"))
saveRDS(female,paste0(path_AD,"Female/metrics_rf_AD_GSE131617_top50"))
male <- readRDS(paste0(path_AD,"Male/metrics_rf_AD_GSE131617_top50"))
saveRDS(male,paste0(path_AD,"Male/metrics_rf_AD_GSE131617_top50"))

export_comparison_latex(
  path = path_AD,
  name = name_AD_17,
  tag = "AD GSE131617"
)

sf_AD_17 <- export_feature_stability_latex(
  path = path_AD,
  name = name_AD_17,
  tag = "AD GSE131617",
  annotation = annotation_AD_131617,
  annotation_id_column = "ID",
  annotation_gene_column = "Gene_Symbol"
)

# Venn diagram
venn_results <- create_feature_venn_diagram(
  path = path_AD,
  name = name_AD_17
)
