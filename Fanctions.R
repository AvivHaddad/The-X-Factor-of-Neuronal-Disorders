cross.validation <- function(
  data, x, seed, path, name, donor_id = NULL,feature_selection = FALSE, n_features = 50, positive = NULL ) {
  acc_list_SVM <- list()
  acc_list_KNN <- list()
  acc_list_RF <- list()
  data$group <- as.factor(data$group)
  set.seed(seed)
      if (feature_selection) {
    name <- paste0(name, "_top", n_features)
  } else {
    name <- paste0(name, "_all")
  }

  if (is.null(donor_id)) {

    folds <- caret::createFolds(
      data$group,
      k = x,
      list = TRUE,
      returnTrain = TRUE
    )

  } else {

    folds <- make.donor.folds(
      labels = data$group,
      donor_id = donor_id,
      k = x
    )

  }


  for (i in seq_along(folds)){
    train_idx <- folds[[i]]
    test_idx <- setdiff(seq_len(nrow(data)),train_idx)
    training <- data[train_idx, , drop = F]
    test <- data[test_idx, , drop = F]
    if (!is.null(donor_id)) {
      stopifnot(
        length(intersect(
          donor_id[train_idx],
          donor_id[test_idx]
        )) == 0
      )
    }
    # Splitting the genes and the groups made it possible for the function to run as it detailed to the SVM what it should predict.
    X_train <- training[
      , setdiff(names(training), "group"),
        drop = F
    ]
    y_train <- training$group

    X_test <- test[
      , setdiff(names(test), "group"),
        drop = F
    ]
    if (feature_selection) {

      selection <- select.features(
        X_train = X_train,
        y_train = y_train,
        positive = positive,
        n_features = n_features
      )

      saveRDS(
        list(
          fold = i,
          train_idx = train_idx,
          test_idx = test_idx,
          positive_class = positive,
          selected_features = selection$features,
          ranking = selection$ranking
        ),
        file = file.path(
          path,
          paste0("features_", i, "_", name, ".rds")
        )
      )

      X_train <- X_train[
        , selection$features,
          drop = FALSE
      ]

      X_test <- X_test[
        , selection$features,
          drop = FALSE
      ]
    }

    svm_pred <- e1071::svm(
      x = X_train,
      y = y_train,
      kernel = "linear",
      scale = TRUE #This means that the data is scaled by this function automatically
    )
    saveRDS(svm_pred,file = paste0(path,name,"_SVM_",i))

    predictions_SVM <- predict(svm_pred, newdata = X_test)
    pred_path <- paste0(path, "predictions_SVM_", i,"_",name)
    saveRDS(predictions_SVM, file = pred_path)

    compare_SVM <- data.frame(actual = test$group, predicted = predictions_SVM)
    comp_path <- paste0(path, "comparison_SVM_", i,"_",name)
    saveRDS(compare_SVM, file = comp_path)

    acc_SVM <- mean(compare_SVM$actual == compare_SVM$predicted)
    acc_list_SVM[[i]] <- acc_SVM


  #KNN
    knn_k <- 5

    if (nrow(X_train) < knn_k) {
      stop("The training set contains fewer samples than the chosen KNN k.")
    }

    KNN_pred <- caret::train(
      x = X_train,
      y = y_train,
      method = "knn",
      preProcess = c("zv", "center", "scale"),
      trControl = caret::trainControl(method = "none"),
      tuneGrid = data.frame(k = knn_k)
    )
    saveRDS(KNN_pred,file = paste0(path,name,"_KNN_",i))

    predictions_KNN <- predict(KNN_pred, newdata = X_test, type = "raw")
    pred_path <- paste0(path, "predictions_KNN_", i,"_",name)
    saveRDS(predictions_KNN, file = pred_path)

    compare_KNN <- data.frame(actual = test$group, predicted = predictions_KNN)
    comp_path <- paste0(path, "comparison_KNN_", i,"_",name)
    saveRDS(compare_KNN, file = comp_path)

    acc_KNN <- mean(compare_KNN$actual == compare_KNN$predicted)
    acc_list_KNN[[i]] <- acc_KNN


   #Rendom Forest
    RF_pred <- randomForest::randomForest(
      x = X_train,
      y = y_train,
      ntree = 500,
      mtry = max(1, floor(sqrt(ncol(X_train)))),
      importance = FALSE,
      keep.forest = TRUE
    )
    saveRDS(RF_pred,file = paste0(path,name,"_RF_",i))

    predictions_RF <- predict(RF_pred, newdata = X_test, type = "response")
    pred_path <- paste0(path, "predictions_RF_", i,"_",name)
    saveRDS(predictions_RF, file = pred_path)

    compare_RF <- data.frame(actual = test$group, predicted = predictions_RF)
    comp_path <- paste0(path, "comparison_RF_", i,"_",name)
    saveRDS(compare_RF, file = comp_path)

    acc_RF <- mean(compare_RF$actual == compare_RF$predicted)
    acc_list_RF[[i]] <- acc_RF
  }
  saveRDS(acc_list_KNN, paste0(path,"acc_list_KNN","_",name))
  saveRDS(acc_list_RF, paste0(path,"acc_list_RF","_",name))
  saveRDS(acc_list_SVM, paste0(path,"acc_list_SVM","_",name))
  return(list(
    SVM = unlist(acc_list_SVM),
    KNN = unlist(acc_list_KNN),
    RF = unlist(acc_list_RF)
  ))
}

read.files <- function (path,name,x = 10){
  for (i in 1:x){
    comparison_SVM <- readRDS(paste0(path,"comparison_SVM_", i,"_",name) )
    comparison_table_SVM <- table(comparison_SVM)
    saveRDS(comparison_table_SVM,paste0(path,"table_SVM_",i,"_",name))
    write.csv2(comparison_table_SVM,paste0(path,"table_SVM_",i,"_",name,".csv"), row.names = T)
    comparison_KNN <- readRDS(paste0(path,"comparison_KNN_", i,"_",name) )
    comparison_table_KNN <- table(comparison_KNN)
    saveRDS(comparison_table_KNN,paste0(path,"table_KNN_",i,"_",name))
    write.csv2(comparison_table_KNN,paste0(path,"table_KNN_",i,"_",name,".csv"), row.names = T)
    comparison_RF <- readRDS(paste0(path,"comparison_RF_", i,"_",name) )
    comparison_table_RF <- table(comparison_RF)
    saveRDS(comparison_table_RF,paste0(path,"table_RF_",i,"_",name))
    write.csv2(comparison_table_RF,paste0(path,"table_RF_",i,"_",name,".csv"), row.names = T)
    cat("\nTable", i, ":\n")
    print(comparison_table_SVM)
    print(comparison_table_KNN)
    print(comparison_table_RF)
  }

}

matrix_build <- function (path,name,x = 10,positive = "1", control = "0"){
  mat_svm <- lapply(1:x, function(i) {
    table_i_svm <- readRDS(paste0(path,"table_SVM_",i,"_",name))
  })
  mat_knn <- lapply(1:x, function(i) {
    table_i_knn <- readRDS(paste0(path,"table_KNN_",i,"_",name))
  })
  mat_rf <- lapply(1:x, function(i) {
    table_i_rf <- readRDS(paste0(path,"table_RF_",i,"_",name))
  })

  array_3d_svm <- array(0, dim = c(nrow(mat_svm[[1]]), ncol(mat_svm[[1]]), length(mat_svm)))
  for (i in 1:length(mat_svm)) {
    array_3d_svm[, ,i] <- mat_svm[[i]]
  }
  array_3d_knn <- array(0, dim = c(nrow(mat_knn[[1]]), ncol(mat_knn[[1]]), length(mat_knn)))
  for (i in 1:length(mat_knn)) {
    array_3d_knn[, ,i] <- mat_knn[[i]]
  }
  array_3d_rf <- array(0, dim = c(nrow(mat_rf[[1]]), ncol(mat_rf[[1]]), length(mat_rf)))
  for (i in 1:length(mat_rf)) {
    array_3d_rf[, ,i] <- mat_rf[[i]]
  }

  mean_matrix_svm <- apply(array_3d_svm, c(1, 2), mean)
  mean_matrix_svm <- as.matrix(mean_matrix_svm)
  rownames(mean_matrix_svm) <- rownames(mat_svm[[1]])
  colnames(mean_matrix_svm) <- colnames(mat_svm[[1]])
  print(mean_matrix_svm)
  saveRDS(mean_matrix_svm,paste0(path,"mean_mat_svm_",name))
  write.csv2(mean_matrix_svm,paste0(path,"mean_mat_svm_",name,".csv"))

  mean_matrix_knn <- apply(array_3d_knn, c(1, 2), mean)
  mean_matrix_knn <- as.matrix(mean_matrix_knn)
  rownames(mean_matrix_knn) <- rownames(mat_knn[[1]])
  colnames(mean_matrix_knn) <- colnames(mat_knn[[1]])
  print(mean_matrix_knn)
  saveRDS(mean_matrix_knn,paste0(path,"mean_mat_knn_",name))
  write.csv2(mean_matrix_knn,paste0(path,"mean_mat_knn_",name,".csv"))

  mean_matrix_rf <- apply(array_3d_rf, c(1, 2), mean)
  mean_matrix_rf <- as.matrix(mean_matrix_rf)
  rownames(mean_matrix_rf) <- rownames(mat_rf[[1]])
  colnames(mean_matrix_rf) <- colnames(mat_rf[[1]])
  print(mean_matrix_rf)
  saveRDS(mean_matrix_rf,paste0(path,"mean_mat_rf_",name))
  write.csv2(mean_matrix_rf,paste0(path,"mean_mat_rf_",name,".csv"))
  
  sum_matrix_svm <- apply(array_3d_svm, c(1, 2), sum)
  sum_matrix_svm <- as.matrix(sum_matrix_svm)
  rownames(sum_matrix_svm) <- rownames(mat_svm[[1]])
  colnames(sum_matrix_svm) <- colnames(mat_svm[[1]])
  print(sum_matrix_svm)
  saveRDS(sum_matrix_svm,paste0(path,"sum_mat_svm_",name))
  precentage_matrix_svm <- prop.table(sum_matrix_svm, margin = 1) * 100
  precentage_matrix_svm <- round(precentage_matrix_svm, 2)
  print(precentage_matrix_svm)
  saveRDS(precentage_matrix_svm,paste0(path,"precentage_mat_svm_",name))
  write.csv2(precentage_matrix_svm,paste0(path,"precentage_mat_svm_",name,".csv"))

  sum_matrix_knn <- apply(array_3d_knn, c(1, 2), sum)
  sum_matrix_knn <- as.matrix(sum_matrix_knn)
  rownames(sum_matrix_knn) <- rownames(mat_knn[[1]])
  colnames(sum_matrix_knn) <- colnames(mat_knn[[1]])
  print(sum_matrix_knn)
  saveRDS(sum_matrix_knn,paste0(path,"sum_mat_knn_",name))
  precentage_matrix_knn <- prop.table(sum_matrix_knn, margin = 1) * 100
  precentage_matrix_knn <- round(precentage_matrix_knn, 2)
  print(precentage_matrix_knn)
  saveRDS(precentage_matrix_knn,paste0(path,"precentage_mat_knn_",name))
  write.csv2(precentage_matrix_knn,paste0(path,"precentage_mat_knn_",name,".csv"))

  sum_matrix_rf <- apply(array_3d_rf, c(1, 2), sum)
  sum_matrix_rf <- as.matrix(sum_matrix_rf)
  rownames(sum_matrix_rf) <- rownames(mat_rf[[1]])
  colnames(sum_matrix_rf) <- colnames(mat_rf[[1]])
  print(sum_matrix_rf)
  saveRDS(sum_matrix_rf,paste0(path,"sum_mat_rf_",name))
  precentage_matrix_rf <- prop.table(sum_matrix_rf, margin = 1) * 100
  precentage_matrix_rf <- round(precentage_matrix_rf, 2)
  print(precentage_matrix_rf)
  saveRDS(precentage_matrix_rf,paste0(path,"precentage_mat_rf_",name))
  write.csv2(precentage_matrix_rf,paste0(path,"precentage_mat_rf_",name,".csv"))

  sensitivity_svm <- numeric(x)
  specificity_svm <- numeric(x)
  for (i in seq_len(x)) {
    cm <- mat_svm[[i]]
    TP <- cm[positive,positive]
    FN <- cm[positive,control]
    TN <- cm[control,control]
    FP <- cm[control,positive]
    sensitivity_svm[i] <- TP/(TP + FN)
    specificity_svm[i] <- TN/(TN + FP)
  }
  metrics_svm <- data.frame( Metric = c("Sensitivity", "Specificity"),
                             Mean = c( mean(sensitivity_svm, na.rm = TRUE), mean(specificity_svm, na.rm = TRUE)),
                             Standard_Deviation = c(sd(sensitivity_svm, na.rm = TRUE),
                                                    sd(specificity_svm, na.rm = TRUE)))
  print("SVM:")
  print(metrics_svm)
  saveRDS(metrics_svm, paste0(path, "metrics_svm_", name))
  write.csv2( metrics_svm, paste0(path, "metrics_svm_", name, ".csv"), row.names = FALSE )

  sensitivity_knn <- numeric(x)
  specificity_knn <- numeric(x)
  for (i in seq_len(x)) {
    cm <- mat_knn[[i]]
    TP <- cm[positive,positive]
    FN <- cm[positive,control]
    TN <- cm[control,control]
    FP <- cm[control,positive]
    sensitivity_knn[i] <- TP/(TP + FN)
    specificity_knn[i] <- TN/(TN + FP)
  }
 metrics_knn <- data.frame( Metric = c("Sensitivity", "Specificity"),
    Mean = c( mean(sensitivity_knn, na.rm = TRUE), mean(specificity_knn, na.rm = TRUE)),
    Standard_Deviation = c(sd(sensitivity_knn, na.rm = TRUE),
    sd(specificity_knn, na.rm = TRUE)))
 print("KNN:")
 print(metrics_knn)
 saveRDS(metrics_knn, paste0(path, "metrics_knn_", name))
 write.csv2( metrics_knn, paste0(path, "metrics_knn_", name, ".csv"), row.names = FALSE )

  sensitivity_rf <- numeric(x)
  specificity_rf <- numeric(x)
  for (i in seq_len(x)) {
    cm <- mat_rf[[i]]
    TP <- cm[positive,positive]
    FN <- cm[positive,control]
    TN <- cm[control,control]
    FP <- cm[control,positive]
    sensitivity_rf[i] <- TP/(TP + FN)
    specificity_rf[i] <- TN/(TN + FP)
  }
  metrics_rf <- data.frame( Metric = c("Sensitivity", "Specificity"),
                             Mean = c( mean(sensitivity_rf, na.rm = TRUE), mean(specificity_rf, na.rm = TRUE)),
                             Standard_Deviation = c(sd(sensitivity_rf, na.rm = TRUE),
                                                    sd(specificity_rf, na.rm = TRUE)))
  print("RF:")
  print(metrics_rf)
  saveRDS(metrics_rf, paste0(path, "metrics_rf_", name))
  write.csv2( metrics_rf, paste0(path, "metrics_rf_", name, ".csv"), row.names = FALSE )
}

get_GEO <- function (path,name,phenoData = "phenoData",sex,diagnosis,assayData = "assayData",
                     exprs = "exprs",geo_accession = "geo_accession"){
  gse <-  readRDS(paste0(path,name))
  gse_counts <- gse@assayData
  gse_counts <- gse_counts$exprs
  saveRDS(gse_counts,paste0(path,"caunts_",name))
  pheno <- gse@phenoData@data
  gse_df <- data.frame(
    ID = pheno[[geo_accession]],
    sex = pheno[[sex]],
    diagnosis = pheno[[diagnosis]]
  )
  gse_df$group <- paste(gse_df$sex,gse_df$diagnosis)
  saveRDS(gse_df,file.path(path, paste0("df_", name)))
  gse_train_df <- as.data.frame(t(gse_counts))
  gse_train_df$group <- gse_df$diagnosis[match(rownames(gse_train_df),gse_df$ID)]
  saveRDS(gse_train_df,file.path(path, paste0("train_df_", name)))

  return(list(
    gse_counts = gse_counts,
    gse_df = gse_df,
    gse_train_df = gse_train_df
  ))
}

cross.validation_diff <- function (train,test,x,seed,path,name, positive, feature_selection = FALSE, n_features = 50){
  acc_list_SVM <- list()
  acc_list_KNN <- list()
  acc_list_RF <- list()

  train$group <- as.factor(train$group)
  test$group <- factor(
    test$group,
    levels = levels(train$group)
  )
  set.seed(seed)
  if (feature_selection) {
    name <- paste0(name, "_top", n_features)
  } else {
    name <- paste0(name, "_all")
  }

    folds <- caret::createFolds(
      train$group,
      k = x,
      list = TRUE,
      returnTrain = TRUE
    )

  for (i in 1:x){
    train_idx <- folds[[i]]
    training <- train[train_idx,,drop = F]

    X_train <- training[
      , setdiff(names(training), "group"),
        drop = F
    ]
    y_train <- training$group

    X_test <- test[
      , setdiff(names(test), "group"),
        drop = F
    ]
    if (feature_selection) {

      selection <- select.features(
        X_train = X_train,
        y_train = y_train,
        positive = positive,
        n_features = n_features
      )

      saveRDS(
        list(
          fold = i,
          train_idx = train_idx,
          positive_class = positive,
          selected_features = selection$features,
          ranking = selection$ranking
        ),
        file = file.path(
          path,
          paste0("features_", i, "_", name, ".rds")
        )
      )
      X_train <- X_train[
        , selection$features,
          drop = FALSE
      ]

      X_test <- X_test[
        , selection$features,
          drop = FALSE
      ]
    }

    svm_pred <- e1071::svm(
      x = X_train,
      y = y_train,
      kernel = "linear",
      scale = TRUE
    )
    saveRDS(
      svm_pred,
      file = paste0(path, name, "_SVM_", i)
    )

    predictions_SVM <- predict(
      svm_pred,
      newdata = X_test
    )

    pred_path <- paste0(
      path, "predictions_SVM_", i, "_", name
    )

    saveRDS(predictions_SVM, file = pred_path)

    compare_SVM <- data.frame(
      actual = test$group,
      predicted = predictions_SVM
    )

    comp_path <- paste0(
      path, "comparison_SVM_", i, "_", name
    )

    saveRDS(compare_SVM, file = comp_path)

    acc_SVM <- mean(
      compare_SVM$actual == compare_SVM$predicted
    )

    acc_list_SVM[[i]] <- acc_SVM


  # KNN
    knn_k <- 5

    if (nrow(X_train) < knn_k) {
      stop(
        "The training set contains fewer samples ",
        "than the chosen KNN k."
      )
    }

    KNN_pred <- caret::train(
      x = X_train,
      y = y_train,
      method = "knn",
      preProcess = c("zv", "center", "scale"),
      trControl = caret::trainControl(method = "none"),
      tuneGrid = data.frame(k = knn_k)
    )

    saveRDS(
      KNN_pred,
      file = paste0(path, name, "_KNN_", i)
    )

    predictions_KNN <- predict(
      KNN_pred,
      newdata = X_test,
      type = "raw"
    )

    pred_path <- paste0(
      path, "predictions_KNN_", i, "_", name
    )

    saveRDS(predictions_KNN, file = pred_path)

    compare_KNN <- data.frame(
      actual = test$group,
      predicted = predictions_KNN
    )

    comp_path <- paste0(
      path, "comparison_KNN_", i, "_", name
    )

    saveRDS(compare_KNN, file = comp_path)

    acc_KNN <- mean(
      compare_KNN$actual == compare_KNN$predicted
    )

    acc_list_KNN[[i]] <- acc_KNN


  # Random Forest
    RF_pred <- randomForest::randomForest(
      x = X_train,
      y = y_train,
      ntree = 500,
      mtry = max(1L, floor(sqrt(ncol(X_train)))),
      importance = FALSE,
      keep.forest = TRUE
    )

    saveRDS(
      RF_pred,
      file = paste0(path, name, "_RF_", i)
    )

    predictions_RF <- predict(
      RF_pred,
      newdata = X_test,
      type = "response"
    )

    pred_path <- paste0(
      path, "predictions_RF_", i, "_", name
    )

    saveRDS(predictions_RF, file = pred_path)

    compare_RF <- data.frame(
      actual = test$group,
      predicted = predictions_RF
    )

    comp_path <- paste0(
      path, "comparison_RF_", i, "_", name
    )

    saveRDS(compare_RF, file = comp_path)

    acc_RF <- mean(
      compare_RF$actual == compare_RF$predicted
    )

    acc_list_RF[[i]] <- acc_RF
  }
  saveRDS(
    acc_list_SVM,
    paste0(path, "acc_list_SVM_", name)
  )
  saveRDS(
    acc_list_KNN,
    paste0(path, "acc_list_KNN_", name))
  saveRDS(
    acc_list_RF,
    paste0(path, "acc_list_RF_", name)
  )

  return(list(
    SVM = unlist(acc_list_SVM),
    KNN = unlist(acc_list_KNN),
    RF = unlist(acc_list_RF)
  ))
}


make.donor.folds <- function(labels, donor_id, k = 10) {

  donors <- unique(donor_id)

  donor_labels <- labels[match(donors, donor_id)]

  if (any(table(donor_labels) < k)) {
    stop("Not enough donors per diagnosis for the requested number of folds.")
  }

  donor_folds <- caret::createFolds(
    factor(donor_labels),
    k = k,
    list = TRUE,
    returnTrain = TRUE
  )

  lapply(donor_folds, function(i) {
    which(donor_id %in% donors[i])
  })
}

select.features <- function(
  X_train, y_train, positive, n_features = 50) {

  labels <- as.character(y_train)
  positive <- as.character(positive)

  y_binary <- as.integer(labels == positive)

  correlations <- vapply(X_train, function(gene) {

    stats::cor(
      gene,
      y_binary,
      method = "pearson"
    )

  }, numeric(1))

  ranking <- data.frame(
    feature = colnames(X_train),
    correlation = unname(correlations),
    stringsAsFactors = FALSE
  )

  ranking <- ranking[
    is.finite(ranking$correlation), ,
    drop = FALSE
  ]

  ranking <- ranking[
    order(-abs(ranking$correlation), ranking$feature
    ),
    ,
    drop = FALSE
  ]

  if (nrow(ranking) == 0) {
    stop("No eligible features remain.")
  }

  ranking$rank <- seq_len(nrow(ranking))

  n_selected <- min(n_features, nrow(ranking))

  ranking$selected <- ranking$rank <= n_selected

  return(list(
    features = ranking$feature[ranking$selected],
    ranking = ranking
  ))
}




export_results_latex <- function(path, name, tag, model = "SVM") {

  model <- toupper(model)

  if (!model %in% c("SVM", "KNN", "RF")) {
    stop("Model must be 'SVM', 'KNN', or 'RF'.")
  }


  metrics <- readRDS(
    paste0(path, "metrics_", tolower(model), "_", name)
  )

  percentage_matrix <- readRDS(
    paste0(path, "precentage_mat_", tolower(model), "_", name)
  )

  name_clean <- gsub("_", " ", name, fixed = TRUE)


  metrics_latex <- metrics

  metrics_latex$Mean <- round(metrics_latex$Mean * 100, 2)

  metrics_latex$Standard_Deviation <- round(
    metrics_latex$Standard_Deviation * 100, 2
  )

  metric_rows <- vapply(seq_len(nrow(metrics_latex)), function(i) {
    paste(
      metrics_latex$Metric[i],
      sprintf("%.2f", metrics_latex$Mean[i]),
      sprintf("%.2f", metrics_latex$Standard_Deviation[i]),
      sep = " & "
    )
  }, character(1))

  metric_rows <- paste(metric_rows, collapse = " \\\\\n")

  metrics_tex <- paste0(
    "\\begin{table}[H]\n",
    "\\caption{Sensitivity and specificity for ", name_clean, " (", model, ")}\n",
    "\\label{tab:metrics_", tolower(model), "_", name, "}\n",
    "\\centering\n",
    "\\vspace{0pt}\n",
    "\\resultlabel{metricblue}{PERFORMANCE METRICS - ", tag, " - ", model, "}\n",
    "\\vspace{-6pt}\n",
    "\\begin{tabular}[t]{lrr}\n",
    "\\toprule\n",
    "Metric & Mean (\\%) & SD (percentage points)\\\\\n",
    "\\midrule\n",
    metric_rows, "\\\\\n",
    "\\bottomrule\n",
    "\\end{tabular}\n",
    "\\end{table}\n"
  )

  writeLines(
    metrics_tex,
    paste0(path, "metrics_", tolower(model), "_", name, ".tex")
  )

  col_headers <- paste("Predicted", colnames(percentage_matrix))

  header_row <- paste(
    c("Actual class", col_headers),
    collapse = " & "
  )

  cm_rows <- vapply(seq_len(nrow(percentage_matrix)), function(i) {

    paste(
      c(
        rownames(percentage_matrix)[i],
        sprintf("%.2f", percentage_matrix[i, ])
      ),
      collapse = " & "
    )

  }, character(1))

  cm_rows <- paste(cm_rows, collapse = " \\\\\n")

  n_cols <- ncol(percentage_matrix) + 1

  col_spec <- paste0(
    "l",
    paste(rep("r", n_cols - 1), collapse = "")
  )

  cm_tex <- paste0(
    "\\begin{table}[H]\n",
    "\\caption{Confusion matrix (\\%) for ", name_clean, " (", model, ")}\n",
    "\\label{tab:cm_", tolower(model), "_", name, "}\n",
    "\\centering\n",
    "\\vspace{0pt}\n",
    "\\resultlabel{matrixteal}{CONFUSION MATRIX - ", tag, " - ", model, "}\n",
    "\\vspace{-6pt}\n",
    "\\begin{tabular}[t]{lrr}\n",
    "\\toprule\n",
    header_row, "\\\\\n",
    "\\midrule\n",
    cm_rows, "\\\\\n",
    "\\bottomrule\n",
    "\\end{tabular}\n",
    "\\end{table}\n"
  )

  writeLines(
    cm_tex,
    paste0(path, "percentage_matrix_", tolower(model), "_", name, ".tex")
  )

  invisible(TRUE)
}



export_comparison_latex <- function(path, name, tag, n_folds = 10) {

  models <- c("SVM", "KNN", "RF")

  experiments <- list(
    list(name = "Mixed set", folder = "", suffix = ""),
    list(name = "Female", folder = "Female", suffix = ""),
    list(name = "Male", folder = "Male", suffix = ""),
    list(name = "Male train / Female test",
         folder = "M_train_F_test",
         suffix = "_M_train_F_test"),
    list(name = "Female train / Male test",
         folder = "F_train_M_test",
         suffix = "_F_train_M_test")
  )

  features <- list(
    list(name = "All features", suffix = "_all"),
    list(name = "Top 50", suffix = "_top50")
  )


  comparison_results <- list()

  for (model in models) {

    model_results <- data.frame(
      Experiment = character(),
      Feature = character(),
      Sensitivity_Mean = numeric(),
      Sensitivity_SD = numeric(),
      Specificity_Mean = numeric(),
      Specificity_SD = numeric(),
      BA = numeric(),
      stringsAsFactors = FALSE
    )

    for (experiment in experiments) {

      for (feature in features) {

        if (experiment$folder == "") {
          experiment_path <- path
        } else {
          experiment_path <- file.path(path, experiment$folder)
        }

        result_name <- paste0(
          name,
          experiment$suffix,
          feature$suffix
        )

        metrics_file <- file.path(
          experiment_path,
          paste0("metrics_", tolower(model), "_", result_name)
        )


        metrics <- readRDS(metrics_file)


        sensitivity <- metrics[
          metrics$Metric == "Sensitivity",
        ]

        specificity <- metrics[
          metrics$Metric == "Specificity",
        ]

        if (nrow(sensitivity) != 1 || nrow(specificity) != 1) {
          stop(
            paste0(
              "Could not find exactly one Sensitivity and Specificity ",
              "entry in: ",
              metrics_file
            )
          )
        }

        sensitivity_mean <- as.numeric(sensitivity$Mean)
        sensitivity_sd <- as.numeric(sensitivity$Standard_Deviation)

        specificity_mean <- as.numeric(specificity$Mean)
        specificity_sd <- as.numeric(specificity$Standard_Deviation)

        balanced_accuracy <- mean(
          c(sensitivity_mean, specificity_mean)
        )

        model_results <- rbind(
          model_results,
          data.frame(
            Experiment = experiment$name,
            Feature = feature$name,
            Sensitivity_Mean = sensitivity_mean,
            Sensitivity_SD = sensitivity_sd,
            Specificity_Mean = specificity_mean,
            Specificity_SD = specificity_sd,
            BA = balanced_accuracy,
            stringsAsFactors = FALSE
          )
        )
      }
    }

    comparison_results[[model]] <- model_results
  }


  #Comparison

  for (model in models) {

    model_results <- comparison_results[[model]]

    table_lines <- c(
      "\\begin{longtable}{ll|rr|rr|r}",

      paste0("\\caption{", tag, " -- ", model, " comparison}"),
      paste0("\\label{tab:", tolower(model), "_comparison_", name, "}\\\\"),

      "\\toprule",
      "\\multirow{2}{*}{Experiment} & \\multirow{2}{*}{Feature selection} & \\multicolumn{2}{c|}{Sensitivity (\\%)} & \\multicolumn{2}{c|}{Specificity (\\%)} & \\multirow{2}{*}{BA (\\%)} \\\\",
      "\\cmidrule(lr){3-4}",
      "\\cmidrule(lr){5-6}",
      " & &Mean & SD & Mean & SD & \\\\",
      "\\midrule",
      "\\endfirsthead",

      "\\toprule",
      "\\multirow{2}{*}{Experiment} & \\multirow{2}{*}{Feature selection} & \\multicolumn{2}{c|}{Sensitivity (\\%)} & \\multicolumn{2}{c|}{Specificity (\\%)} & \\multirow{2}{*}{BA (\\%)} \\\\",
      "\\cmidrule(lr){3-4}",
      "\\cmidrule(lr){5-6}",
      " & & Mean & SD & Mean & SD & \\\\",
      "\\midrule",
      "\\endhead",

      "\\midrule",
      "\\multicolumn{7}{r}{Continued on next page} \\\\",
      "\\endfoot",

      "\\bottomrule",
      "\\endlastfoot"
    )



    for (i in seq_len(nrow(model_results))) {

      current_row <- model_results[i, ]

      table_lines <- c(
        table_lines,
        paste0(
          current_row$Experiment, " & ",
          current_row$Feature, " & ",
          sprintf("%.2f", current_row$Sensitivity_Mean * 100), " & ",
          sprintf("%.2f", current_row$Sensitivity_SD * 100), " & ",
          sprintf("%.2f", current_row$Specificity_Mean * 100), " & ",
          sprintf("%.2f", current_row$Specificity_SD * 100), " & ",
          sprintf("%.2f", current_row$BA * 100),
          " \\\\"
        )
      )


      if (current_row$Feature == "Top 50" &&
        i < nrow(model_results)) {

        table_lines <- c(
          table_lines,
          "\\midrule"
        )
      }
    }


    table_lines <- c(
      table_lines,
      "\\end{longtable}"
    )



    output_file <- file.path(
      path,
      paste0("comparison_", model, "_", name, ".tex")
    )

    writeLines(table_lines, output_file)

    message("Created: ", output_file)
  }


  #BA

  overview_lines <- c(
    "\\begin{table}[H]",
    "\\centering",
    paste0("\\caption{", tag, " -- Balanced accuracy overview}"),
    paste0("\\label{tab:overview_comparison_", name, "}"),
    "\\begin{tabular}{l|rr|rr|rr}",
    "\\toprule",
    "Experiment & \\multicolumn{2}{c|}{SVM} & \\multicolumn{2}{c|}{KNN} & \\multicolumn{2}{c}{RF} \\\\",
    "\\cmidrule(lr){2-3}",
    "\\cmidrule(lr){4-5}",
    "\\cmidrule(lr){6-7}",
    "& All features & Top 50 & All features & Top 50 & All features & Top 50 \\\\",
    "\\midrule"
  )



  for (experiment in experiments) {

    experiment_name <- experiment$name

    overview_values <- c()

    for (model in models) {

      model_results <- comparison_results[[model]]

      for (feature in features) {

        result <- model_results[
          model_results$Experiment == experiment_name &
            model_results$Feature == feature$name,
        ]

        overview_values <- c(
          overview_values,
          sprintf("%.2f", result$BA * 100)
        )
      }
    }

    overview_lines <- c(
      overview_lines,
      paste0(
        experiment_name, " & ",
        paste(overview_values, collapse = " & "),
        " \\\\"
      )
    )
  }


  overview_lines <- c(
    overview_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}"
  )



  overview_file <- file.path(
    path,
    paste0("comparison_overview_", name, ".tex")
  )

  writeLines(overview_lines, overview_file)

  message("Created: ", overview_file)



  invisible(comparison_results)
}



export_feature_stability_latex <- function(path, name, tag, annotation, annotation_id_column,
                                           annotation_gene_column) {
  max_symbol_length <- 25
  experiments <- list(
    list(name = "Mixed set", folder = "", suffix = "", code = "Ms"),
    list(name = "Female", folder = "Female", suffix = "", code = "F"),
    list(name = "Male", folder = "Male", suffix = "", code = "M"),
    list(name = "Male train_Female test",
         folder = "M_train_F_test",
         suffix = "_M_train_F_test",
         code = "M-F"),
    list(name = "Female train_Male test",
         folder = "F_train_M_test",
         suffix = "_F_train_M_test",
         code = "F-M")
  )

  # Gene annotation mapping
  gene_mapping <- NULL

  if (!is.null(annotation)) {

    if (!all(c(annotation_id_column, annotation_gene_column) %in%
               names(annotation))) {
      stop("Annotation columns not found.")
    }

    gene_mapping <- setNames(
      annotation[[annotation_gene_column]],
      as.character(annotation[[annotation_id_column]])
    )

    gene_mapping <- gene_mapping[
      !is.na(names(gene_mapping)) &
        names(gene_mapping) != "" &
        !is.na(gene_mapping) &
        gene_mapping != "" &
        gene_mapping != "---"
    ]

    gene_mapping <- gene_mapping[!duplicated(names(gene_mapping))]
  }

  all_stability <- list()
  all_selected_experiments <- list()


  escape_latex <- function(x) {

    vapply(as.character(x), function(value) {

      chars <- strsplit(value, "", fixed = TRUE)[[1]]

      escaped <- vapply(chars, function(ch) {
        switch(ch,
               "\\" = "\\textbackslash{}",
               "_"  = "\\_",
               "%"  = "\\%",
               "&"  = "\\&",
               "#"  = "\\#",
               "$"  = "\\$",
               "{"  = "\\{",
               "}"  = "\\}",
               ch
        )
      }, character(1))

      paste0(escaped, collapse = "")

    }, character(1), USE.NAMES = FALSE)
  }

  for (experiment in experiments) {

    experiment_path <- if (experiment$folder == "") {
      path
    } else {
      file.path(path, experiment$folder)
    }

    feature_name <- paste0(
      name,
      experiment$suffix,
      "_top50"
    )

    feature_files <- list.files(
      experiment_path,
      pattern = paste0(
        "^features_[0-9]+_",
        feature_name,
        "\\.rds$"
      ),
      full.names = TRUE
    )

    if (length(feature_files) == 0) {
      warning(
        "No feature-selection files found for: ",
        experiment$name
      )
      next
    }


    fold_numbers <- as.integer(
      sub(
        "^features_([0-9]+)_.*$",
        "\\1",
        basename(feature_files)
      )
    )

    valid_files <- !is.na(fold_numbers)

    feature_files <- feature_files[valid_files]
    fold_numbers <- fold_numbers[valid_files]

    if (length(feature_files) == 0) {
      warning("No valid feature files for: ", experiment$name)
      next
    }

    file_order <- order(fold_numbers)

    feature_files <- feature_files[file_order]
    fold_numbers <- fold_numbers[file_order]

    all_selected <- vector("list", length(feature_files))

    for (i in seq_along(feature_files)) {

      feature_data <- readRDS(feature_files[i])

      ranking <- feature_data$ranking

      selected <- ranking[
        !is.na(ranking$selected) & ranking$selected == TRUE,
        ,
        drop = FALSE
      ]


      selected$Fold <- fold_numbers[i]

      all_selected[[i]] <- selected[
        ,
        c("feature", "rank", "Fold"),
        drop = FALSE
      ]
    }


    all_selected <- Filter(
      function(x) !is.null(x) && nrow(x) > 0,
      all_selected
    )

    if (length(all_selected) == 0) {
      warning(
        "No selected features found for: ",
        experiment$name
      )
      next
    }

    all_selected <- do.call(rbind, all_selected)
    rownames(all_selected) <- NULL


    all_selected$Exp <- experiment$code

    all_selected_experiments[[experiment$code]] <- all_selected

    feature_names <- unique(all_selected$feature)

    experiment_summary <- do.call(
      rbind,
      lapply(feature_names, function(gene) {

        gene_data <- all_selected[
          all_selected$feature == gene,
          ,
          drop = FALSE
        ]

        frequency <- length(unique(gene_data$Fold))

        data.frame(
          Experiment = experiment$name,
          Feature = gene,
          Selection_Frequency = frequency,
          Selection_Percentage =
            frequency / length(feature_files) * 100,
          Mean_Rank = mean(gene_data$rank),
          stringsAsFactors = FALSE
        )
      })
    )

    experiment_summary <- experiment_summary[
      order(
        -experiment_summary$Selection_Frequency,
        experiment_summary$Mean_Rank,
        experiment_summary$Feature
      ),
      ,
      drop = FALSE
    ]

    rownames(experiment_summary) <- NULL

    if (!is.null(gene_mapping)) {

      experiment_summary$Gene_Symbol <- unname(
        gene_mapping[as.character(experiment_summary$Feature)]
      )

    } else {

      experiment_summary$Gene_Symbol <- NA_character_

    }

    experiment_summary$Display_Feature <- ifelse(
      is.na(experiment_summary$Gene_Symbol) |
        experiment_summary$Gene_Symbol == "",
      experiment_summary$Feature,
      ifelse(
        nchar(experiment_summary$Gene_Symbol) > max_symbol_length,
        paste0(
          substr(experiment_summary$Gene_Symbol, 1, max_symbol_length),
          "..."
        ),
        experiment_summary$Gene_Symbol
      )
    )

    experiment_summary$Dataset <- tag
    all_stability[[experiment$name]] <- experiment_summary

    latex_features <- escape_latex(experiment_summary$Feature)

    experiment_safe <- gsub(
      "[^A-Za-z0-9_-]",
      "_",
      experiment$name
    )

    feature_lines <- c(
      "\\begin{longtable}{r|p{6cm}|r|r}",
      paste0(
        "\\caption{",
        tag,
        " -- Feature selection stability (",
        experiment$name,
        ")}"
      ),
      paste0(
        "\\label{tab:feature_stability_",
        name,
        "_",
        experiment_safe,
        "}\\\\"
      ),
      "\\toprule",
      "Rank & Feature & Frequency & Mean rank \\\\",
      "\\midrule",
      "\\endfirsthead",
      "\\toprule",
      "Rank & Feature & Frequency & Mean rank \\\\",
      "\\midrule",
      "\\endhead",
      "\\midrule",
      "\\multicolumn{4}{r}{Continued on next page} \\\\",
      "\\endfoot",
      "\\bottomrule",
      "\\endlastfoot"
    )

    for (i in seq_len(nrow(experiment_summary))) {

      current_row <- experiment_summary[i, ]

      feature_lines <- c(
        feature_lines,
        paste0(
          i,
          " & ",
          latex_features[i],
          " & ",
          current_row$Selection_Frequency,
          "/",
          length(feature_files),
          " (",
          sprintf("%.1f", current_row$Selection_Percentage),
          "\\%) & ",
          sprintf("%.2f", current_row$Mean_Rank),
          " \\\\"
        )
      )
    }

    feature_lines <- c(
      feature_lines,
      "\\end{longtable}"
    )

    output_file <- file.path(
      path,
      paste0(
        "feature_stability_",
        experiment_safe,
        "_",
        name,
        ".tex"
      )
    )

    writeLines(feature_lines, output_file)

    message("Created: ", output_file)
  }


#summery
  if (length(all_selected_experiments) > 0) {

    combined_selected <- do.call(
      rbind,
      all_selected_experiments
    )

    rownames(combined_selected) <- NULL

    feature_names <- unique(combined_selected$feature)

    summary_table <- do.call(
      rbind,
      lapply(feature_names, function(gene) {

        gene_data <- combined_selected[
          combined_selected$feature == gene,
          ,
          drop = FALSE
        ]

        experiment_order <- c("Ms", "F", "M", "M-F", "F-M")

        data.frame(
          Feature = gene,
          Frequency = nrow(gene_data),
          Exp = paste(
            experiment_order[
              experiment_order %in% unique(gene_data$Exp)
            ],
            collapse = ", "
          ),
          Mean_Rank = mean(gene_data$rank),
          stringsAsFactors = FALSE
        )
      })
    )

    summary_table <- summary_table[
      summary_table$Frequency > 10,
      ,
      drop = FALSE
    ]

    if (!is.null(gene_mapping)) {

      summary_table$Gene_Symbol <- unname(
        gene_mapping[as.character(summary_table$Feature)]
      )

    } else {

      summary_table$Gene_Symbol <- NA_character_

    }

    summary_table$Display_Feature <- ifelse(
      is.na(summary_table$Gene_Symbol) |
        summary_table$Gene_Symbol == "",
      summary_table$Feature,
      ifelse(
        nchar(summary_table$Gene_Symbol) > max_symbol_length,
        paste0(
          substr(summary_table$Gene_Symbol, 1, max_symbol_length),
          "..."
        ),
        summary_table$Gene_Symbol
      )
    )


    summary_table$Dataset <- tag


    summary_table <- summary_table[
      order(
        -summary_table$Frequency,
        summary_table$Mean_Rank,
        summary_table$Feature
      ),
      ,
      drop = FALSE
    ]

    summary_table$Rank <- seq_len(nrow(summary_table))

    summary_table <- summary_table[
      ,
      c("Rank", "Feature", "Gene_Symbol", "Display_Feature",
        "Frequency", "Exp", "Mean_Rank", "Dataset"),
      drop = FALSE
    ]

    rownames(summary_table) <- NULL

    write.csv(
      summary_table,
      file.path(
        path,
        paste0("feature_stability_summary_", name, ".csv")
      ),
      row.names = FALSE
    )

    latex_features <- escape_latex(summary_table$Display_Feature)

    summary_lines <- c(
      "\\begin{longtable}{r|p{6cm}|r|l|r}",
      paste0(
        "\\caption{",
        tag,
        " -- Combined feature selection stability}\\label{tab:feature_stability_summary_",
        name,
        "}\\\\"
      ),
      "\\toprule",
      "Rank & Feature & Frequency & Exp. & Mean rank \\\\",
      "\\midrule",
      "\\endfirsthead",

      "\\multicolumn{5}{c}{\\tablename\\ \\thetable{} -- continued} \\\\",
      "\\toprule",
      "Rank & Feature & Frequency & Exp. & Mean rank \\\\",
      "\\midrule",
      "\\endhead",

      "\\midrule",
      "\\multicolumn{5}{r}{Continued on next page} \\\\",
      "\\endfoot",

      "\\bottomrule",
      "\\endlastfoot"
    )

    if (nrow(summary_table) > 0) {

      for (i in seq_len(nrow(summary_table))) {

        current_row <- summary_table[i, ]

        summary_lines <- c(
          summary_lines,
          paste0(
            current_row$Rank,
            " & ",
            latex_features[i],
            " & ",
            current_row$Frequency,
            " & ",
            current_row$Exp,
            " & ",
            sprintf("%.2f", current_row$Mean_Rank),
            " \\\\"
          )
        )
      }

    } else {

      summary_lines <- c(
        summary_lines,
        "\\multicolumn{5}{c}{No features selected more than five times} \\\\"
      )
    }

    summary_lines <- c(
      summary_lines,
      "\\end{longtable}"
    )

    summary_file <- file.path(
      path,
      paste0("feature_stability_summary_", name, ".tex")
    )

    writeLines(summary_lines, summary_file)

    message("Created: ", summary_file)

  } else {

    warning("No combined feature-selection results were generated.")
  }


  if (length(all_stability) > 0) {

    stability_results <- do.call(
      rbind,
      all_stability
    )

    stability_file <- file.path(
      path,
      paste0("feature_stability_", name, ".csv")
    )

    write.csv(
      stability_results,
      stability_file,
      row.names = FALSE
    )

    message("Created: ", stability_file)


  } else {

    warning("No feature stability results were generated.")
  }

  invisible(all_stability)
}


get_gene_descriptions <- function(symbols) {

  symbols <- unique(trimws(as.character(symbols)))
  symbols <- symbols[!is.na(symbols) & symbols != "" & symbols != "---"]

  if (length(symbols) == 0) {
    return(data.frame())
  }

  batches <- split(symbols, ceiling(seq_along(symbols) / 100))

  results <- lapply(batches, function(batch) {

    response <- httr::POST(
      "https://mygene.info/v3/query",
      body = list(
        q = paste(batch, collapse = ","),
        scopes = "symbol",
        species = "human",
        fields = "symbol,name,summary,entrezgene,taxid",
        size = 5
      ),
      encode = "form"
    )

    httr::stop_for_status(response)

    result <- jsonlite::fromJSON(
      httr::content(response, as = "text", encoding = "UTF-8"),
      flatten = TRUE
    )

    if (is.null(result) || nrow(result) == 0) return(NULL)

    if ("taxid" %in% names(result)) {
      result <- result[!is.na(result$taxid) & result$taxid == 9606, , drop = FALSE]
    }

    result
  })

  results <- Filter(function(x) !is.null(x), results)

  if (length(results) == 0) return(data.frame())

  columns <- c("query", "symbol", "name", "summary", "entrezgene", "taxid")

  results <- lapply(results, function(df) {
    df[setdiff(columns, names(df))] <- NA
    df[, columns, drop = FALSE]
  })

  gene_table <- unique(do.call(rbind, results))
  rownames(gene_table) <- NULL

  return(gene_table)
}

create_master_gene_table <- function(stability_objects, output_file = "master_gene_descriptions.csv") {

  all_features <- list()

  for (dataset_name in names(stability_objects)) {

    for (summary_name in names(stability_objects[[dataset_name]])) {

      summary_table <- stability_objects[[dataset_name]][[summary_name]]

      if (!all(c("Gene_Symbol", "Feature") %in% names(summary_table))) next

      valid_rows <- summary_table[
        !is.na(summary_table$Gene_Symbol) & summary_table$Gene_Symbol != "",
        ,
        drop = FALSE
      ]

      if (nrow(valid_rows) == 0) next

      symbols <- strsplit(as.character(valid_rows$Gene_Symbol), "\\s*/\\s*")

      feature_table <- data.frame(
        Gene_Symbol = unlist(symbols),
        Feature = rep(as.character(valid_rows$Feature), lengths(symbols)),
        Dataset = dataset_name,
        Summary = summary_name,
        stringsAsFactors = FALSE
      )

      feature_table$Gene_Symbol <- trimws(feature_table$Gene_Symbol)

      feature_table <- feature_table[
        !is.na(feature_table$Gene_Symbol) &
          feature_table$Gene_Symbol != "" &
          feature_table$Gene_Symbol != "---",
        ,
        drop = FALSE
      ]

      all_features[[length(all_features) + 1]] <- feature_table
    }
  }

  if (length(all_features) == 0) {
    warning("No annotated gene symbols were found.")
    return(NULL)
  }

  master_table <- unique(do.call(rbind, all_features))

  gene_info <- get_gene_descriptions(master_table$Gene_Symbol)

  if (nrow(gene_info) > 0) {

    gene_info$Gene_Symbol <- gene_info$query
    gene_info$query <- NULL

    master_table <- merge(
      master_table, gene_info,
      by = "Gene_Symbol",
      all.x = TRUE,
      sort = FALSE
    )

  } else {
    warning("No gene descriptions were returned.")
  }

  preferred_columns <- c(
    "Gene_Symbol", "name", "summary",
    "Dataset", "Summary", "Feature",
    "entrezgene", "taxid"
  )

  master_table <- master_table[
    ,
    intersect(preferred_columns, names(master_table)),
    drop = FALSE
  ]

  master_table <- master_table[
    order(master_table$Dataset, master_table$Summary, master_table$Gene_Symbol),
  ]

  rownames(master_table) <- NULL

  write.csv(master_table, output_file, row.names = FALSE, na = "")

  message("Master gene table saved to: ", output_file)

  return(master_table)
}


create_feature_venn_diagram <- function(path, name) {

  stability_file <- file.path(path, paste0("feature_stability_", name, ".csv"))

  if (!file.exists(stability_file)) {
    stop("Feature stability file not found: ", stability_file)
  }

  stability <- read.csv(stability_file, stringsAsFactors = FALSE, check.names = FALSE)

  stability$Feature <- trimws(as.character(stability$Feature))

  selected <- stability[
    !is.na(stability$Feature) & stability$Feature != "",
    ,
    drop = FALSE
  ]

  feature_sets <- list(
    "Mixed sex (MS)" = selected$Feature[selected$Experiment == "Mixed set"],
    "Female (F + F-M)" = selected$Feature[selected$Experiment %in%
                                            c("Female", "Female train_Male test")],
    "Male (M + M-F)" = selected$Feature[selected$Experiment %in%
                                          c("Male", "Male train_Female test")]
  )

  feature_sets <- lapply(feature_sets, function(x) sort(unique(x)))

  all_features <- sort(unique(unlist(feature_sets, use.names = FALSE)))

  if (length(all_features) == 0) {
    stop("No selected features found.")
  }


  venn_plot <- VennDiagram::venn.diagram(
    x = feature_sets,
    filename = NULL,
    fill = c("#4E79A7", "#E15759", "#59A14F"),
    alpha = 0.45,
    cex = 1.2,
    cat.cex = 1.1,
    cat.fontface = "bold",
    margin = 0.08,
    main = paste("Feature selection overlap -", name),
    main.cex = 1.3
  )


  save_venn <- function(file, device, ...) {
    device(file, ...)
    tryCatch(grid::grid.draw(venn_plot), finally = grDevices::dev.off())
    message("Created: ", file)
  }

  png_file <- file.path(path, paste0("feature_venn_", name, ".png"))
  pdf_file <- file.path(path, paste0("feature_venn_", name, ".pdf"))

  save_venn(png_file, grDevices::png,
            width = 2400, height = 2200, res = 300)

  save_venn(pdf_file, grDevices::pdf,
            width = 8, height = 8)

  membership <- data.frame(
    Feature = all_features,
    MS = all_features %in% feature_sets[[1]],
    Female = all_features %in% feature_sets[[2]],
    Male = all_features %in% feature_sets[[3]]
  )

  membership$Groups <- apply(
    membership[c("MS", "Female", "Male")],
    1,
    function(x) paste(names(x)[x], collapse = ", ")
  )


  if ("Gene_Symbol" %in% names(stability)) {

    membership$Gene_Symbol <- vapply(membership$Feature, function(feature_id) {

      symbols <- unique(as.character(
        stability$Gene_Symbol[stability$Feature == feature_id]
      ))

      symbols <- symbols[!is.na(symbols) & symbols != "" & symbols != "---"]

      if (length(symbols) == 0) NA_character_
      else paste(symbols, collapse = " / ")

    }, character(1))

    membership <- membership[
      , c("Feature", "Gene_Symbol", "MS", "Female", "Male", "Groups"),
        drop = FALSE
    ]
  }


  membership_file <- file.path(
    path, paste0("feature_venn_membership_", name, ".csv")
  )

  write.csv(membership, membership_file, row.names = FALSE, na = "")


  ms <- membership$MS
  female <- membership$Female
  male <- membership$Male

  overlap_counts <- data.frame(
    Region = c(
      "MS only",
      "Female only",
      "Male only",
      "MS and Female only",
      "MS and Male only",
      "Female and Male only",
      "All three"
    ),
    Number_of_Features = c(
      sum(ms & !female & !male),
      sum(!ms & female & !male),
      sum(!ms & !female & male),
      sum(ms & female & !male),
      sum(ms & !female & male),
      sum(!ms & female & male),
      sum(ms & female & male)
    )
  )

  counts_file <- file.path(
    path, paste0("feature_venn_counts_", name, ".csv")
  )

  write.csv(overlap_counts, counts_file, row.names = FALSE)

  message("Created: ", membership_file)
  message("Created: ", counts_file)

  invisible(list(
    feature_sets = feature_sets,
    membership = membership,
    overlap_counts = overlap_counts,
    png_file = png_file,
    pdf_file = pdf_file
  ))
}
