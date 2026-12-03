path_BD <- paste0(getwd(),"/BD/")
name_BD <- "BD_GSE5388"

BD_GSE5388<-getGEO("GSE5388", GSEMatrix = TRUE, getGPL = FALSE)
BD_GSE5388<- BD_GSE5388[[1]]
saveRDS(BD_GSE5388, paste0(path_BD,name_BD))
BD_GSE5388<- readRDS(paste0(path_BD,name_BD))


BD_GSE5388_results <- get_GEO(paste0(path_BD), name_BD, sex = "Gender:ch1",
                                 diagnosis = "Disease_status:ch1")

BD_GSE5388_counts <- readRDS(paste0(path_BD,"caunts_BD_GSE5388"))
BD_GSE5388_df <- readRDS(paste0(path_BD,"df_BD_GSE5388"))
BD_GSE5388_train_df <- readRDS(paste0(path_BD,"train_df_BD_GSE5388"))

cross.validation(BD_GSE5388_train_df, 10, 1545, path_BD, name_BD)
read.files(path_BD, paste0(name_BD,"_all"), 10)
matrix_build(path_BD, paste0(name_BD,"_all"), 10,"Bipolar disorder","Healthy control")

#----------------------------------------------------------------------------------------------------------------------#
BD_GSE5388_df_female <- filter(BD_GSE5388_df, BD_GSE5388_df$sex == "Female")
index_female <- rownames(BD_GSE5388_train_df) %in% BD_GSE5388_df_female$ID
BD_GSE5388_train_df_female <- BD_GSE5388_train_df[index_female,]
saveRDS(BD_GSE5388_train_df_female,paste0(path_BD,"Femaletrain_df_female"))
BD_GSE5388_train_df_female <- readRDS(paste0(path_BD,"Femaletrain_df_female"))

cross.validation(BD_GSE5388_train_df_female, 10, 1545, paste0(path_BD,"Female/"),name_BD)
read.files(paste0(path_BD,"Female/"), paste0(name_BD,"_all"), 10)
matrix_build(paste0(path_BD,"Female/"), paste0(name_BD,"_all"), 10,"Bipolar disorder","Healthy control")

#-----------------------------------------------------------------------------------------------------------------#
BD_GSE5388_df_male <- filter(BD_GSE5388_df, BD_GSE5388_df$sex == "Male")
index_male <- rownames(BD_GSE5388_train_df) %in% BD_GSE5388_df_male$ID
BD_GSE5388_train_df_male <- BD_GSE5388_train_df[index_male,]
saveRDS(BD_GSE5388_train_df_male,paste0(path_BD,"Male/BD_GSE5388_train_df_male"))
BD_GSE5388_train_df_male <- readRDS(paste0(path_BD,"Male/BD_GSE5388_train_df_male"))

cross.validation(BD_GSE5388_train_df_male, 10, 1545, paste0(path_BD,"Male/"), name_BD)
read.files(paste0(path_BD,"Male/"), paste0(name_BD,"_all"), 10)
matrix_build(paste0(path_BD,"Male/"), paste0(name_BD,"_all"), 10,"Bipolar disorder","Healthy control")

#------------------------------------------------------------------------------------------------------------------#
cross.validation_diff(BD_GSE5388_train_df_male,BD_GSE5388_train_df_female, 10, 1545, paste0(path_BD,"M_train_F_test/"), "BD_GSE5388_M_train_F_test")
read.files(paste0(path_BD,"M_train_F_test/"), "/BD_GSE5388_M_train_F_test_all", 10)
matrix_build(paste0(path_BD,"M_train_F_test/"), "/BD_GSE5388_M_train_F_test_all", 10,"Bipolar disorder","Healthy control")

#------------------------------------------------------------------------------------------------------------------#
cross.validation_diff(BD_GSE5388_train_df_female,BD_GSE5388_train_df_male, 10, 1545, paste0(path_BD,"F_train_M_test/"), "BD_GSE5388_F_train_M_test")
read.files(paste0(path_BD,"F_train_M_test/"), "BD_GSE5388_F_train_M_test_all", 10)
matrix_build(paste0(path_BD,"F_train_M_test/"), "BD_GSE5388_F_train_M_test_all", 10,"Bipolar disorder","Healthy control")

export_results_latex(
  path = path_BD,
  name = "BD_GSE5388_all",
  tag = "BD GSE5388",
  model = "SVM"
)

res_bd_1 <-export_results_latex(
  path = path_BD,
  name = "BD_GSE5388_all",
  tag = "BD GSE5388",
  model = "KNN"
)

export_results_latex(
  path = path_BD,
  name = "BD_GSE5388_all",
  tag = "BD GSE5388",
  model = "RF"
)


#Female
export_results_latex(
  path = paste0(path_BD,"Female/"),
  name = paste0(name_BD,"_all"),
  tag = "BD GSE5388 Female",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_BD,"Female/"),
  name = paste0(name_BD,"_all"),
  tag = "BD GSE5388 Female",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_BD,"Female/"),
  name = paste0(name_BD,"_all"),
  tag = "BD GSE5388 Female",
  model = "RF"
)

#Male
export_results_latex(
  path = paste0(path_BD,"Male/"),
  name = paste0(name_BD,"_all"),
  tag = "BD GSE5388 Male",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_BD,"Male/"),
  name = paste0(name_BD,"_all"),
  tag = "BD GSE5388 Male",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_BD,"Male/"),
  name = paste0(name_BD,"_all"),
  tag = "BD GSE5388 Male",
  model = "RF"
)

#Male -> Female
export_results_latex(
  path = paste0(path_BD,"M_train_F_test/"),
  name = paste0(name_BD,"_M_train_F_test_all"),
  tag = "BD GSE5388 M-train-F-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_BD,"M_train_F_test/"),
  name = paste0(name_BD,"_M_train_F_test_all"),
  tag = "BD GSE5388 M-train-F-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_BD,"M_train_F_test/"),
  name = paste0(name_BD,"_M_train_F_test_all"),
  tag = "BD GSE5388 M-train-F-test",
  model = "RF"
)

#Female -> Male
export_results_latex(
  path = paste0(path_BD,"F_train_M_test/"),
  name = paste0(name_BD,"_F_train_M_test_all"),
  tag = "BD GSE5388 F-train-M-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_BD,"F_train_M_test/"),
  name = paste0(name_BD,"_F_train_M_test_all"),
  tag = "BD GSE5388 F-train-M-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_BD,"F_train_M_test/"),
  name = paste0(name_BD,"_F_train_M_test_all"),
  tag = "BD GSE5388 F-train-M-test",
  model = "RF"
)

#---------------------------------------------------------------------------------#
#Feature Selection

cross.validation(BD_GSE5388_train_df, 10, 1545, paste0(path_BD), name_BD, feature_selection = TRUE,positive ="Bipolar disorder" )
read.files(path_BD, paste0(name_BD,"_top50"), 10)
matrix_build(path_BD, paste0(name_BD,"_top50"), 10,"Bipolar disorder","Healthy control")

#Female
cross.validation(BD_GSE5388_train_df_female, 10, 1545, paste0(path_BD,"Female/"),name_BD, feature_selection = TRUE,positive ="Bipolar disorder")
read.files(paste0(path_BD,"Female/"), paste0(name_BD,"_top50"), 10)
matrix_build(paste0(path_BD,"Female/"), paste0(name_BD,"_top50"), 10,"Bipolar disorder","Healthy control")

#Male
cross.validation(BD_GSE5388_train_df_male, 10, 1545, paste0(path_BD,"Male/"), name_BD, feature_selection = TRUE,positive ="Bipolar disorder")
read.files(paste0(path_BD,"Male/"), paste0(name_BD,"_top50"), 10)
matrix_build(paste0(path_BD,"Male/"), paste0(name_BD,"_top50"), 10,"Bipolar disorder","Healthy control")

#M->F
cross.validation_diff(BD_GSE5388_train_df_male,BD_GSE5388_train_df_female, 10, 1545, paste0(path_BD,"M_train_F_test/"), "BD_GSE5388_M_train_F_test", feature_selection = TRUE,positive ="Bipolar disorder")
read.files(paste0(path_BD,"M_train_F_test/"), "BD_GSE5388_M_train_F_test_top50", 10)
matrix_build(paste0(path_BD,"M_train_F_test/"), "BD_GSE5388_M_train_F_test_top50", 10,"Bipolar disorder","Healthy control")

#------------------------------------------------------------------------------------------------------------------#
cross.validation_diff(BD_GSE5388_train_df_female,BD_GSE5388_train_df_male, 10, 1545, paste0(path_BD,"F_train_M_test/"), "BD_GSE5388_F_train_M_test", feature_selection = TRUE,positive ="Bipolar disorder")
read.files(paste0(path_BD,"F_train_M_test/"), "BD_GSE5388_F_train_M_test_top50", 10)
matrix_build(paste0(path_BD,"F_train_M_test/"), "BD_GSE5388_F_train_M_test_top50", 10,"Bipolar disorder","Healthy control")

export_results_latex(
  path = path_BD,
  name = "BD_GSE5388_top50",
  tag = "BD GSE5388",
  model = "SVM"
)

export_results_latex(
  path = path_BD,
  name = "BD_GSE5388_top50",
  tag = "BD GSE5388",
  model = "KNN"
)

export_results_latex(
  path = path_BD,
  name = "BD_GSE5388_top50",
  tag = "BD GSE5388",
  model = "RF"
)



#Female
export_results_latex(
  path = paste0(path_BD,"Female/"),
  name = paste0(name_BD,"_top50"),
  tag = "BD GSE5388 Female",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_BD,"Female/"),
  name = paste0(name_BD,"_top50"),
  tag = "BD GSE5388 Female",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_BD,"Female/"),
  name = paste0(name_BD,"_top50"),
  tag = "BD GSE5388 Female",
  model = "RF"
)


#Male
export_results_latex(
  path = paste0(path_BD,"Male/"),
  name = paste0(name_BD,"_top50"),
  tag = "BD GSE5388 Male",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_BD,"Male/"),
  name = paste0(name_BD,"_top50"),
  tag = "BD GSE5388 Male",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_BD,"Male/"),
  name = paste0(name_BD,"_top50"),
  tag = "BD GSE5388 Male",
  model = "RF"
)


#Male -> Female
export_results_latex(
  path = paste0(path_BD,"M_train_F_test/"),
  name = paste0(name_BD,"_M_train_F_test_top50"),
  tag = "BD GSE5388 M-train-F-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_BD,"M_train_F_test/"),
  name = paste0(name_BD,"_M_train_F_test_top50"),
  tag = "BD GSE5388 M-train-F-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_BD,"M_train_F_test/"),
  name = paste0(name_BD,"_M_train_F_test_top50"),
  tag = "BD GSE5388 M-train-F-test",
  model = "RF"
)


#Female -> Male
export_results_latex(
  path = paste0(path_BD,"F_train_M_test/"),
  name = paste0(name_BD,"_F_train_M_test_top50"),
  tag = "BD GSE5388 F-train-M-test",
  model = "SVM"
)

export_results_latex(
  path = paste0(path_BD,"F_train_M_test/"),
  name = paste0(name_BD,"_F_train_M_test_top50"),
  tag = "BD GSE5388 F-train-M-test",
  model = "KNN"
)

export_results_latex(
  path = paste0(path_BD,"F_train_M_test/"),
  name = paste0(name_BD,"_F_train_M_test_top50"),
  tag = "BD GSE5388 F-train-M-test",
  model = "RF"
)


export_comparison_latex(
  path = path_BD,
  name = name_BD,
  tag = "BD GSE5388"
)


sf_bd_1 <- export_feature_stability_latex(
  path_BD, name_BD, "BD GSE5388",
  annotation = annotation_BD,
  annotation_id_column = "ID",
  annotation_gene_column = "Gene Symbol"
)

# Venn diagram
venn_results <- create_feature_venn_diagram(
  path = path_BD,
  name = name_BD
)
