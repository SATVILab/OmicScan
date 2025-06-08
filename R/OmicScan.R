#' Biomarker Identification from RNA-seq Data
#'
#' This function processes RNA-seq expression data to identify potential biomarkers 
#' based on a multi-step process involving several statistical and 
#' machine learning algorithms.
#' @param expMat Gene expression data with genes in rows and samples in columns. It is expected to be raw count data (not normalized).
#' @param metaData A dataframe or matrix of metadata with columns containing variables.
#' @param sampleID A string for the name of variable in metaData that contain sample IDs/names that are the the names of columns in expMat.
#' @param phenotype A string for the name of variable in outcome that contains case/control outcome.
#' @param cohort A string for the name of variable that contains study cohorts to be used for signature discovery. When provided, it is used to (1) perform stratified sampling ensuring samples from different sources/batches are included in the training & testing sets, and for (2) batch correction (when batchCorrect=TRUE).
#' @param contr A string for reference/baseline valuefor the outcome variable in phenotype.
#' @param trainingSize A numeric value (0-1) for the proportion of discovery data to be used for training. Default is 0.80 (meaning 80% for training, 20% for testing).
#' @param batchCorrect Logical, whether or not to perform batch-correction.
#' @param batchVariable A string for the name of variable to use for batch adjustment. Required if batchCorrect is TRUE.
#' @param covariate A string for the name of a covariate to use in the signature discovery. Must be present in column names in metaData. Only 1 covariate implemented.
#' @param normalizeData Logical, whether or not to normalize the expression data. Default is TRUE.
#' @param normalizeMethod A string for the methd to use for normalizing the expression data. Required if normalizeData is TRUE. either 'log2-cpm', 'voom', 'vst', or 'cpm'. Default is 'log2-cpm'.
#' @param filterExprMat Logical, whether or not to for filter out lowly-expressed genes. Default to FALSE. Genes with zero expression across all samples are filtered out regardless of this setting.
#' @param cpmThresFilterExprMat A numeric value for the CPM threshold to to use when filtering the expression data. Defaults to 0.2. Only used when filterExprMat is TRUE.
#' @param HedgesEffSizeThres A numeric value for absolute value of Hedges'g effect size to use for gene pre-filtering. Defaults to 0.6.
#' @param Pearson.r.thres A numeric value for the value of the Pearson coefficient to use for gene pre-filtering. Defaults to 0.6.
#' @param rfeMethod A string for recursive feature elimination (RFE) method to use for gene pre-filtering. Defaults to 'svmLinear'. Compatible with inputs from the 'caret' package.
#' @param prop.topGenes.RFE A numeric value for the proportion of top genes to retain when gene pre-filtering by RFE. Defaults to 0.10.
#' @param Wilcox.p.value A numeric value for p.value threshold when pre-filtering genes by Wilcoxon rank sum test. Defaults to 0.01.
#' @param tTest.p.value A numeric value for p.value threshold when pre-filtering genes by parametric t-test. Defaults to 0.01.
#' @param geneFilterMethod A vector for method(s) to use for pre-filtering genes. A vector of one or more of either 'pearson.r' for magnitude of Pearson correlation coefficient, 'hedges.g' for Hedge's g effect size, 'deg' for classical diffferential expression of genes, 'rfe' for recursive feature elimination, 't.test' for parametric t-test, 'boruta' for Boruta algorithm (based on Random Forest), 'wilcox.test' for Wilcoxon rank-sum test. Defaults to c('hedges.g', 't.test','boruta').
#' @param maxSignSize A numeric value for the desired maximum number of elements in the final signature. Final signature may have less number of genes. Defaults to 10 for parsimony. Note that larger number would require substantial time to to search optimal combination set.
#' @param trainModel A vector for suite of machine learning models to use for model fitting and signature discovery. A vector of one or more of either 'SVM', 'RF', 'XGBoost' or 'KNN'.
#' @param signRefinementModel A string for the method to be used to obtain the most parsimonious signature. Possible values are 'greedy.forward' for greedy forward search, 'greedy.backward' for greedy backward search, or 'combinatorial' for any and all random possible combinations of variables. Default is 'greedy.forward'
#' @param geneFoldChange A numeric value for the fold change for differential expression analysis. Defaults to 1.
#' @param genePvalue A numeric value for p.value threshold when pre-filtering genes by differential expression analysis. Defaults to 0.05.
#' @param shapley.ratio A numeric value for weight (ratio) of [Shapley value](https://doi.org/10.1038/s42256-019-0138-9) to use for ranking signatures.  Ranges 0-1. Note  shapley.ratio + permut.import.ratio must equal 1.
#' @param permut.import.ratio A numeric value for weight (ratio) of [Permutation importance score](https://doi.org/10.1109/ACCESS.2025.3544625)  to use for ranking signatures.  Ranges 0-1.Note  shapley.ratio + permut.import.ratio must equal 1.
#' @param crossValidateGeneFiltering Logical, whether or not to perform cross validation when prefiltering to retain top relavant variables. Defaults to FALSE.
#' @param nCV A numeric value for the number of cross-validation folds to use during gene pre-filtering. Pre-filtering is repeated 'nCV' times. Dafaults to 10. Only used when crossValidateGeneFiltering=TRUE.
#' @param proportion.top.CV.genes A numeric value for the proportion of CV folds ('nCV') a gene must be replicated in order to be retained. Ranges Greater than 0, with a maximum of 1. Dafaults to 0.8 to retain variables observed in 80% of all CV folds. Only used when crossValidateGeneFiltering=TRUE.
#' @param signRefinement.testData.ratio A numeric value [0-1]. The relative proportion of discovery test, in relation to discovery training, datasets used for refining the final variable set to obtain the most parsimonious biomarker. Sum of signRefinement.testData.ratio and signRefinement.trainData.ratio must be 1. Default=1 to use only performance in test set for biomarker refinement.
#' @param signRefinement.trainData.ratio A numeric value [0-1]. The relative proportion of discovery training, in relation to discovery test, datasets used for refining the final variable set to obtain the most parsimonious biomarker. Sum of signRefinement.testData.ratio and signRefinement.trainData.ratio must be 1. Default=0 to use only performance in test set for biomarker refinement.
#' @param AUC.plot.colour A string for the the colour to use for the AUC plot for predictive performance on discovery test data. If NULL (default), it is set to 'red'.
#' @param min.auc.threshold A numeric value for the minimum threshold for AUC improvement when performing greedy forward or backward search for the most parsimonious biomarker. Defaults to 0.10. Recommended to be <= 0.3; larger values would result in very parsimonious but most likely poor performing biomarkers, whereas very small values would result in very large biomarkers.

#' @return A list of analysis results, including the best fignature, performance metric for all possible signatures, and the training and testing data used for model fitting.
#' @examples
#' data(gene_counts)
#' 
#' res <- OmicScan(gene_counts,sampleID = 'PID',phenotype = 'Phenotype',cohort = NULL, 
#'      contr = 'Control', trainingSize=0.8, batchCorrect = FALSE,
#'   batchVariable = NULL, covariate = NULL,
#'   trainModel = c('SVM'),
#'   signRefinementModel = 'greedy.forward')
#' 
#' print(res$final.signature)
#' print(res$performance.metric)
#' 
#' @export
OmicScan <- function(expMat, 
    metaData, 
    sampleID,
    phenotype,
    cohort = NULL, 
    contr,
    trainingSize=0.8, 
    batchCorrect = FALSE,
    batchVariable = NA, 
    covariate = NULL, 
    normalizeData  = TRUE, 
    normalizeMethod = 'log2-cpm',
    filterExprMat = FALSE, 
    cpmThresFilterExprMat = 0.2, 
    HedgesEffSizeThres = 0.6, 
    rfeMethod = 'svmLinear', 
    prop.topGenes.RFE = 0.10, 
    crossValidateGeneFiltering = TRUE,
    nCV = 10, 
    proportion.top.CV.genes = 0.8,
    Wilcox.p.value = 0.01, 
    tTest.p.value = 0.01,
    Pearson.r.thres = 0.6,
    Pearson.p.value = 0.01,
    geneFoldChange = 1, 
    genePvalue = 0.05, 
    geneFilterMethod = c('hedges.g', 't.test','boruta'),
    maxSignSize = 10, 
    trainModel = 'SVM',
    signRefinementModel = 'greedy.forward',
    shapley.ratio = 0.5, 
    permut.import.ratio = 0.5,
    signRefinement.testData.ratio = 1,
    signRefinement.trainData.ratio = 0,
    AUC.plot.colour = NULL,
    min.auc.threshold = 0.10,
    ...
    ) {

    start.time = proc.time()[3] # time the duration of the code execution.

    welcome <- function(){
        message("\n");
        message("*************************************************");
        message("*                  OmicScan                     *");
        message("*                                               *");
        message("* South African Tuberculosis Vaccine Initiative *");
        message("*      Bioanalytical Node (SATVI-BAN)           *");
        message("*         University of Cape Town               *");
        message("*************************************************");
        message("\n");
    }

    welcome()

    cat("Run date: ", format(Sys.time()), "\n\n")

    required_packages <- c('dplyr','tidyr','tibble','randomForest','caret',
        'rsample', 'effsize', 'leaps','doParallel', 'e1071','reticulate', 'xgboost', 
        'SHAPforxgboost', 'shapviz','class', 'iml', 'stringr','DALEX', 'DALEXtra', 
        'ModelMetrics', 'isotone', 'vip','DESeq2','edgeR','limma','Boruta')
    
    missing_packages <- required_packages[!required_packages %in% installed.packages()[, "Package"]]
  
    if (length(missing_packages) > 0) {
        stop("The following packages are required but not installed: ", 
            paste(missing_packages, collapse = ", "), 
                ". Please install them before running this function.")
    }

    # Load each package dynamically
    invisible(lapply(required_packages, library, character.only = TRUE))

    variable = "Gene"
    main_func_call <- match.call()

    #####################################
    # CHECK AND VALIDATE USER INPUTS
    #####################################
    if(!normalizeData){warning("\nNormalizeData set to FALSE. It must be set to TRUE if the expression data is a non-normalized count data.\n")}

    if(missing(expMat)){stop("expMat is missing, please provide it to continue")}
    if(missing(metaData)){stop("metaData is missing, please provide it to continue")}
    if(missing(sampleID)){stop("sampleID is missing, please provide it to continue")}
    if(missing(phenotype)){stop("phenotype is missing, please provide it to continue")}
    if(missing(contr)){stop("contr is missing, please provide it to continue")}
    
    is_tabular_explicit <- function(x) {
        inherits(x, c("data.frame", "matrix", "tbl_df", "data.table"))
    }

    if(!is_tabular_explicit(expMat) | !is_tabular_explicit(metaData)){
        stop("\nexpMat and metaData must be of class 'data.frame', 'matrix', 'tbl_df', or 'data.table' \n")}

    if(!is.vector(sampleID) | !is.vector(phenotype) | !is.vector(contr)){
        stop("\n'sampleID', 'phenotype', and 'contr' must be vectors. \n")
    }

    if(sum(shapley.ratio, permut.import.ratio) !=1){stop("\nInvalid input! Sum of 'shapley.ratio' and 'permut.import.ratio' must be equal to 1. \n")}


    ######################################
    # DEFINE USEFUL FUNCTIONS
    ######################################
    # function min_max_normalize the data
    min_max_normalize <- function(x) {return ((x - min(x, na.rm=TRUE)) / 
        (max(x, na.rm=TRUE) - min(x, na.rm=TRUE)))}

    # function normalize the gene expression data.
    normalizeRNAseqCount <- function(
        exprMat, # expression matrix with samples in columns, and genes in rows.
        method = normalizeMethod, # either 'cpm', 'log2-cpm', 'vst', or 'voom'
        filterExprMat = FALSE, # if TRUE, apply CPM-based filtering, removing genes with CPM < 'cpm.thres' in at least 'n.min' samples
        cpm.thres = 0.2,
        n.min = 10
    ){
        
        # Remove genes with 0 expression across all samples.
        exprMat_filt <- exprMat[rowSums(exprMat)>0, ] |> as.matrix()

        if(nrow(exprMat) > nrow(exprMat_filt)){
            # cat(paste0((nrow(exprMat)-nrow(exprMat_filt))," genes with zero expression across all samples have been removed.\n"))
        }
        cpm.values <- edgeR::cpm(exprMat_filt)

        if (filterExprMat){
            exprMat_filt <- exprMat_filt[which(rowSums(cpm.values > cpm.thres) >= n.min), ] |> as.matrix() 

            # cat(paste0((nrow(exprMat)-nrow(exprMat_filt))," genes with low expression across samples have been removed.\n"))

        }

        if(method == 'cpm'){
            norm.expr <- edgeR::cpm(exprMat_filt)
        }else if (method == 'log2-cpm') {
            norm.expr <- edgeR::cpm(exprMat_filt, log=TRUE)
        }else if (method == 'vst') {
            norm.expr <- DESeq2::vst(exprMat_filt)
        }else if (method == 'voom') {
            norm.expr <- limma::voom(exprMat_filt)$E
        }
        
        return(norm.expr)
    }


    # function to run differential gene expression
    runDEG <- function(countMat, #raw counts data with genes in rows and samples in columns
        metaData,
        phenotype, 
        contr, 
        covariate = NULL,
        filter_genes = FALSE,
        filter_method = 'variance', # 'variance', or 'cpm',
        variance.filter.threshold = 0.10, # proportion of genes to filter out when method is variance.
        cpm.filter.threshold = 0.5,
        outlier.filtering = TRUE,
        num_top_genes_to_label = 10,
        pCutoff = 0.05, FCcutoff = 1, # p value and FC cutoff to show on volcano plot.
        custom_x_breaks = FALSE,
        x_limits = c(-5,5), x_breaks = seq(-5,5,2.5),
        custom_y_breaks = FALSE,
        y_limits = c(0,5), y_breaks = seq(0,5,1), ...
        ) {
    
        message(crayon::blue("\n\n* * * * * * SATVI Bioanalytical Node * * * * * *\n\n"))
        message(crayon::green("Analyzing differential expression of genes ...\n\n"))

        # Basic prefiltering
        countMat <- countMat[!duplicated(rownames(countMat)),]
        countMat <- countMat[rowSums(countMat)>0, ]

        metaData <- as.data.frame(metaData)
        rownames(metaData) <- colnames(countMat)
        metaData$Sample <- colnames(countMat)
        pheno1 <- contr; 
        pheno2 <- unique(metaData[[phenotype]])[unique(metaData[[phenotype]]) !=pheno1] |>
            as.vector()

        if(!is.factor(metaData[[phenotype]])){
            metaData[[phenotype]] <- factor(metaData[[phenotype]]) |> relevel(ref=pheno1)
        }
        if(levels(metaData[[phenotype]])[1] !=pheno1){
            metaData[[phenotype]] <- factor(metaData[[phenotype]]) |> relevel(ref=pheno1)
        }
        
        if(is.null(covariate)){
            dds <- DESeq2::DESeqDataSetFromMatrix(countData = countMat,
                colData = data.frame(Group=metaData[[phenotype]]), 
                design=~Group, tidy = FALSE)
        }else{
            dds <- DESeq2::DESeqDataSetFromMatrix(countData = countMat,
                colData = data.frame(Group=metaData[[phenotype]], 
                        Covar=metaData[[covariate]]), 
                design=~Group + Covar, tidy = FALSE)
        }

        # Apply filtering for low expression
        if(filter_genes){
            if(filter_method == 'cpm'){
                # # Low gene filtering, filter out genes with low expression: retaining only genes with CPM > 0.2 [[in at least 2 samples]]
                # # CMP threshold of 0.2 correspomds to 10/0.2=50 corresponds to the sequencing depth [minimum depth, for all methods, was 50]
                cpmValue <- edgeR::cpm(dds) 
                # data_filtered <- dds[which(rowSums(cpmValue > 2) >= 10), ] # #
                data_filtered <- dds[which(rowSums(cpmValue >cpm.filter.threshold) >= 10), ] 
            }else if(filter_method == 'variance'){
                variability <- apply(countMat, 1, sd)
                retain_num <- nrow(dds) - floor(variance.filter.threshold*nrow(dds))
                top_genes <- names(sort(variability, decreasing = TRUE))[1:retain_num]
                data_filtered =  dds[top_genes, ]
            }
            
        }else{
            data_filtered <- dds
        }

        message(crayon::green("\n",nrow(data_filtered)," genes to be used for DEG analysis ..\n"))

        # Now perform DGE analysis
        DE <- DESeq2::DESeq(data_filtered, test = 'Wald',
            quiet = TRUE,
            minReplicatesForReplace=3) # perform DE analysis

        ## Summary of DE result
        DE_tab <- DESeq2::results(DE, contrast=c("Group",pheno2,pheno1),
            pAdjustMethod = "BH") |> as.data.frame() 
        
        if(outlier.filtering){
            message("Outliers detected\n")
            # Identify outlier genes, if any.
            cooks <- assays(DE)[["cooks"]] # Obtain Cook's distance
            cooks_threshold <- 1
            # cooks_threshold <- quantile(cooks, 0.99)
            # cooks_threshold <- 3*mean(cooks)
            # cooks_threshold <- 4 / ncol(dds)
            outlier_genes <- rownames(cooks)[apply(cooks, 1, function(x) any(x > cooks_threshold))]
            DE_tab <- DE_tab |>
                mutate(pvalue = ifelse(rownames(DE_tab) %in% outlier_genes, NA, pvalue),
                    padj = ifelse(rownames(DE_tab) %in% outlier_genes, NA, padj))
        }
        DE_tab <- DE_tab |> tibble::rownames_to_column('Gene') |>
            arrange(padj)

        ## Trim data for plotting
        DE_tab_trim <-  DE_tab |> drop_na(padj)

        # define top genes to highlight on the plot
        genes_up <- DE_tab_trim |> #
            dplyr::filter(padj < pCutoff & log2FoldChange > FCcutoff) |> 
            arrange(desc(log2FoldChange)) |> pull(Gene) |> 
            head(round(0.5*num_top_genes_to_label,0)) # 
        genes_down <- DE_tab_trim |> #
            dplyr::filter(padj < pCutoff & log2FoldChange < FCcutoff) |> 
            arrange(log2FoldChange) |> pull(Gene) |> 
            head(round(0.5*num_top_genes_to_label,0)) # 
        genes_to_label <- c(genes_up,genes_down)

        return(list(DE_tab = `if`(outlier.filtering,DE_tab_trim,DE_tab)))
    }







    ######################################
    #       PROCESS USER INPUTS
    ######################################
    expMat <- as.data.frame(expMat)
    expMat <- expMat[!duplicated(rownames(expMat)),]
    metaData <- as.data.frame(metaData)
    rownames(metaData) <- colnames(expMat)
    metaData$Sample <- colnames(expMat)
    pheno1 <- contr; 
    pheno2 <- unique(metaData[[phenotype]])[unique(metaData[[phenotype]]) !=pheno1] |>
        as.vector()

    if(!is.factor(metaData[[phenotype]])){
        metaData[[phenotype]] <- factor(metaData[[phenotype]]) |> relevel(ref=pheno1)
    }
    if(levels(metaData[[phenotype]])[1] !=pheno1){
        metaData[[phenotype]] <- factor(metaData[[phenotype]]) |> relevel(ref=pheno1)
    }
    # ----------------------------------


    ######################################
    #              TASK 1
    # SPLITTING THE DATASET INTO DISCOVERY
    # AND INDEPENDENT VALIDATION SETS
    ######################################
    # If there're cohorts (or specified to be used), then split the total (full) data
    # into (A) discovery, and (B) independent validation set. The discovery set is to 
    # be split into discovery training and discovery validation sets and used for 
    # signature discovery. The independent validation set is not to be used for 
    # signature discovery; it's only to be utilized for semi-independent validation
    # of the discovered signature.
    # Discovery, and Independent validation sets are to be separately batch-corrected and 
    # normalized.
    # If there's only one cohort (or to be treated as one), then the the existing full data set
    # will be split into disovery training and discovery test sets, and used for signature discovery. And 
    # in this case, the semi-independent validation is not available.
    split_data <- function(data, group1, group2=NA, p) {
        # Create a stratified split based on the two grouping variables
        y <- `if`(is.na(group2), data[[group1]],
            interaction(data[[group1]], data[[group2]])) #|> as.vector()
        split_index <- createDataPartition(y, p=p, list = FALSE)
        train_data <- data[split_index, ] |> mutate(Split = "Training")
        test_data <- data[-split_index, ] |> mutate(Split = "Testing")
        X <- rbind(train_data, test_data)
        return(X)
    }

    if(!is.null(cohort)){

        # We'll use stratifed sampling.
        metaData$Phenotype <- metaData[[phenotype]]
        metaData$Cohort <- metaData[[cohort]]

        set.seed(123)
        data_split <- split_data(data=metaData, group1="Cohort", group2=phenotype, p=trainingSize)
        training_data <- subset(data_split, Split == "Training")
        testing_data <- subset(data_split, Split == "Testing")
    }else{
        set.seed(123)
        data_split <- split_data(data=metaData, group1=phenotype, p=trainingSize)
        training_data <- subset(data_split, Split == "Training")
        testing_data <- subset(data_split, Split == "Testing")
    }

    n_train_contr <- training_data[[phenotype]] |> table() |> as.data.frame() |>
        dplyr::filter(Var1 == pheno1) |> pull(Freq)
    n_train_case <- nrow(training_data) - n_train_contr

    n_test_contr <- testing_data[[phenotype]] |> table() |> as.data.frame() |>
        dplyr::filter(Var1 == pheno1) |> pull(Freq)
    n_test_case <- nrow(testing_data) - n_test_contr

    cat(paste0("Training data: ",pheno2,"=",n_train_case,", ",pheno1,'=',n_train_contr, "\n"))
    cat(paste0("Testing data: ",pheno2,'=',n_test_case,", ",pheno1,'=',n_test_contr, "\n\n"))


    ######################################
    #              TASK 2
    # BATCH CORRECTION FOR THE DISCOVERY DATA,
    # AND INDEPENDENT VALIDATION SETS
    ###################################### 
    # cat("\n............................\n")
    # cat("............................\n")
    # Discovery, and Independent validation sets are to be separately batch-corrected and 
    # normalized.
    # We'll use "Combat-Seq" for batch adjustment; batch adjust by cohort
    if(batchCorrect){
        cat("Performing batch correction ...\n")
        # -- batch adjustment for the training data
        raw.count_training <- dplyr::select(training_data,
            all_of(c(sampleID, batchVariable, phenotype, covariate))) |>
            inner_join(as.data.frame(t(expMat)) |>
                tibble::rownames_to_column(sampleID), by = sampleID)

        raw.count_training_t <- dplyr::select(raw.count_training, 
                -c(all_of(c(batchVariable,phenotype,covariate)))) |> 
            tibble::column_to_rownames(sampleID) |> t()

        suppressMessages(suppressWarnings(
            ComBat_trainingData <- sva::ComBat_seq(counts = raw.count_training_t, 
                batch = raw.count_training[[batchVariable]], 
                group = raw.count_training[[phenotype]])
        ))
        final_count.data_training <- inner_join(metaData[,c(sampleID, batchVariable, phenotype, covariate)],
            ComBat_trainingData |> t() |>  as.data.frame() |>
                tibble::rownames_to_column(sampleID), by = sampleID)
        
        # -- batch adjustment for independent validation data
        raw.count_testing <- dplyr::select(testing_data,
            all_of(c(sampleID, batchVariable, phenotype, covariate))) |>
            inner_join(as.data.frame(t(expMat)) |>
                tibble::rownames_to_column(sampleID), by = sampleID)
        
        raw.count_testing_t <- dplyr::select(raw.count_testing, 
                -c(all_of(c(batchVariable,phenotype,covariate)))) |> 
            tibble::column_to_rownames(sampleID) |> t()
        
        suppressMessages(suppressWarnings(
            ComBat_testingData <- sva::ComBat_seq(counts = raw.count_testing_t, 
                batch = raw.count_testing[[batchVariable]] , 
                group = raw.count_testing[[phenotype]])
        ))
        final_count.data_testing <- inner_join(metaData[,c(sampleID, batchVariable, phenotype, covariate)],
            ComBat_testingData |> t() |> as.data.frame() |>
                tibble::rownames_to_column(sampleID), by = sampleID)
    
    }else{
        batchVariable <- NULL
        final_count.data_training <- dplyr::select(training_data,
            all_of(c(sampleID, phenotype, covariate))) |>
            inner_join(as.data.frame(t(expMat)) |>
                tibble::rownames_to_column(sampleID), by = sampleID)
        
        final_count.data_testing <- dplyr::select(testing_data,
            all_of(c(sampleID, phenotype, covariate))) |>
            inner_join(as.data.frame(t(expMat)) |>
                tibble::rownames_to_column(sampleID), by = sampleID)
    }
    
    ######################################
    #              TASK 3
    # NORMALIZE THE DISCOVERY DATA,
    # AND INDEPENDENT VALIDATION SETS
    ###################################### 
    # We'll need to normalize the datasets, if input is raw gene counts/
    # or other datasets that require normalization.
    if(normalizeData){
        # -- normalize the training data
        final_count.data_training_t <- dplyr::select(final_count.data_training, 
                -c(all_of(c(batchVariable,phenotype,covariate)))) |> 
            tibble::column_to_rownames(sampleID) |> t()
        
        final_norm.data_training <- dplyr::select(final_count.data_training, 
                c(all_of(c(batchVariable,sampleID,phenotype,covariate)))) |>
            inner_join(normalizeRNAseqCount(final_count.data_training_t,
                method = normalizeMethod, filterExprMat = filterExprMat,
                cpm.thres = cpmThresFilterExprMat, n.min = 1) |> t() |> 
                as.data.frame() |> tibble::rownames_to_column(sampleID), 
            by = sampleID)

        # -- normalize the testing data
        final_count.data_testing_t <- dplyr::select(final_count.data_testing, 
                -c(all_of(c(batchVariable,phenotype,covariate)))) |> 
            tibble::column_to_rownames(sampleID) |> t()

        final_norm.data_testing <- dplyr::select(final_count.data_testing, 
                c(all_of(c(batchVariable,sampleID,phenotype,covariate)))) |>
            inner_join(normalizeRNAseqCount(final_count.data_testing_t,
                method = normalizeMethod, filterExprMat = filterExprMat,
                cpm.thres = cpmThresFilterExprMat, n.min = 1) |> t() |> 
                as.data.frame() |> tibble::rownames_to_column(sampleID), 
            by = sampleID)

    }else{
        final_norm.data_training <- final_count.data_training
        final_norm.data_testing <- final_count.data_testing
    }

    final_norm.data_training[[phenotype]] <- factor(final_norm.data_training[[phenotype]],
            levels=c(pheno1, pheno2))
    final_norm.data_testing[[phenotype]] <- factor(final_norm.data_testing[[phenotype]],
            levels=c(pheno1, pheno2))


    ######################################
    # IDENTIFY LIST OF UP AND DOWN
    # REGULATED GENES TO BE USED TO DEFINE THE 
    # FINAL SIGNATURE STRUCTURE
    ######################################
    cat("Differential gene expression analysis ...\n")
    rawCount.train <- dplyr::select(final_count.data_training, 
                -c(all_of(c(batchVariable,phenotype,covariate)))) |> 
            tibble::as_tibble() |> tibble::column_to_rownames(sampleID) |> t()

    metadata.train <- dplyr::select(final_count.data_training, 
            c(all_of(c(batchVariable,phenotype,covariate))))
    suppressMessages(suppressWarnings(
        deg_res.train.data <- runDEG(countMat = rawCount.train, 
            metaData = metadata.train,
            dataName = NULL, phenotype = phenotype, 
            contr = contr, covariate = covariate,
            filter_genes = FALSE, outlier.filtering = FALSE,
            variable = variable, num_top_genes_to_label = 0,
            pCutoff = genePvalue, FCcutoff = geneFoldChange)
    ))
    # the DEG information needed here is simply up or down,  in order to 
    # define structure of the final signature in terms of up- & down-regulated genes.
    # So, magnitude of fold change & p-values won't matter for this aspect.
    up.regulated.genes <- subset(deg_res.train.data$DE_tab,
        # padj < genePvalue & log2FoldChange > geneFoldChange
        log2FoldChange > 0) |> pull(variable)
    down.regulated.genes <- subset(deg_res.train.data$DE_tab,
        # padj < genePvalue & log2FoldChange < -geneFoldChange) |>
        log2FoldChange < 0) |> pull(variable)



    ######################################
    # DEFINE A FUNCTION TO DO GENE PRE-FILTERING
    # IN A CROSS VALIDATION
    ###################################### 
    cat("Prefiltering genes to retain top genes ...\n")
    prefilter_genes <- function(count.data_training, geneFilterMethod, ...){
        ######################################
        #              TASK 4
        # SIGNATURE DISCCOVERY STEP 1:
        # (A) GENE PRE-FILTERING BY DIFFERENTIAL 
        # EXPRESSION
        ###################################### 
        # cat("\n............................\n")
        # cat("Prefiltering genes to retain top genes ...\n")
        # cat("............................\n")

        # Pre-filtering step will make use of all the discovery data (discovery training + testing)
        # We'll use the discovery training for analysis of differentially expressed genes.
        # We'll make use of raw counts, and  utilize DESeq2
        rawCount_train <- dplyr::select(count.data_training, 
                -c(all_of(c(batchVariable,phenotype,covariate)))) |> 
            tibble::as_tibble() |> tibble::column_to_rownames(sampleID) |> t()

        metadata_train <- dplyr::select(count.data_training, 
                c(all_of(c(batchVariable,phenotype,covariate))))

        if('deg' %in% geneFilterMethod){
            cat("... Performing differential gene expression analysis \n")
            suppressMessages(suppressWarnings(
                DEG_res <- runDEG(countMat = rawCount_train, 
                    metaData = metadata_train,
                    dataName = NULL, phenotype = phenotype, 
                    contr = contr, covariate = covariate,
                    filter_genes = FALSE, outlier.filtering = FALSE,
                    variable = variable, num_top_genes_to_label = 0,
                    pCutoff = genePvalue, FCcutoff = geneFoldChange)
            ))

            up.regulated.genes <- subset(DEG_res$DE_tab,
                padj < genePvalue & log2FoldChange > geneFoldChange) |>
                pull(variable)
            down.regulated.genes <- subset(DEG_res$DE_tab,
                padj < genePvalue & log2FoldChange < -geneFoldChange) |>
                pull(variable)

            topGenes_DEG <- DEG_res$DE_tab |>
                dplyr::filter(abs(log2FoldChange) > geneFoldChange & padj < genePvalue) |>
                # calculate Signal-to-Noise Ratio (SNR), and
                # Combined Volcano Score [But we'll use only oen of them to rank top genes]
                mutate(SNR = log2FoldChange/(-log10(padj)),
                    VolcanoScore = sqrt((log2FoldChange)^2 + (-log10(padj))^2 )) |>
                # arrange(desc(VolcanoScore)) |> 
                # arrange(desc(abs(log2FoldChange))) |> 
                # head(n.topGenes.DEG) |> 
            pull(variable)
        }


        ######################################
        #              TASK 5
        # SIGNATURE DISCCOVERY STEP 1:
        # (B) GENE PRE-FILTERING BY HEDGES' g EFFECT SIZE
        ######################################
        # We'll calculate the effect size of each gene in the discovery training to 
        # We'll use the normalized expression data.
        all_genes <- dplyr::select(final_norm.data_training, -c(all_of(c(batchVariable,phenotype,sampleID,covariate)))) |>
            names()
        valid.genes <- all_genes[grepl("^[A-Za-z]", all_genes)]
        invalid.genes <- setdiff(all_genes, valid.genes)
        
        all_genes <- valid.genes
        final_norm.data_training <- dplyr::select(final_norm.data_training, -c(all_of(invalid.genes)))
        final_norm.data_testing <- dplyr::select(final_norm.data_testing, -c(all_of(invalid.genes)))

        if('hedges.g' %in% geneFilterMethod){
            cat("... Performing Hedges'g analysis \n")
            HedgesEffSize <- data.frame()
            for (gene in all_genes){
                hedges_g <- effsize::cohen.d(d = final_norm.data_training[[gene]], 
                    f = final_norm.data_training[[phenotype]], hedges.correction = TRUE)
                HedgesEffSize <- rbind(HedgesEffSize,
                    data.frame(Gene = gene, estimate = hedges_g$estimate,
                        lower_ci = hedges_g$conf.int[1], upper_ci = hedges_g$conf.int[2]))
            }
            topGenes_HedgesEffSize <- HedgesEffSize |> 
                dplyr::filter(abs(estimate) > HedgesEffSizeThres &
                sign(lower_ci) == sign(upper_ci)) |>
                # arrange(desc(abs(estimate))) |>
                # head(n.topGenes.HedgesEffSize) |> 
                pull(Gene)
        }


        ######################################
        #              TASK 6
        # SIGNATURE DISCCOVERY STEP 1:
        # (C) GENE PRE-FILTERING BY PEARSON CORRELATION
        ######################################
        # We'll calculate Pearson correlation between each gene's expression and the binary outcome
        # (which is mathematically equivalent to performing a 2-sample t-test).
        # We'll use the normalized expression data.
        if('pearson.r' %in% geneFilterMethod){
            cat("... Performing Pearson's correlation analysis \n")
            y <- ifelse(final_norm.data_training[[phenotype]] == pheno1, 0, 1)
            PearsonCorr <- data.frame()
            for (gene in all_genes){

                pearson_r <- cor.test(x = final_norm.data_training[[gene]],
                    y = y, continuity=TRUE, method = 'pearson')

                PearsonCorr <- rbind(PearsonCorr,
                    data.frame(Gene = gene, estimate = pearson_r$estimate,
                        p.value = pearson_r$p.value,
                        lower_ci = pearson_r$conf.int[1], upper_ci = pearson_r$conf.int[2]))
            }

            topGenes_PearsonCorr <- PearsonCorr |> 
                dplyr::filter(abs(estimate) > Pearson.r.thres &
                sign(lower_ci) == sign(upper_ci) &
                p.value < Pearson.p.value
                ) |>
                # arrange(desc(abs(estimate))) |>
                # head(n.topGenes.Pearson.r) |> 
                pull(Gene)
        }


        ######################################
        #              TASK 7
        # SIGNATURE DISCCOVERY STEP 1:
        # (D) GENE PRE-FILTERING BY WILCOXON-TEST
        ######################################
        # We'll calculate Wilcoxon test between each gene's expression and the binary outcome
        # (which is mathematically equivalent to performing a 2-sample t-test).
        # We'll use the normalized expression data.
        if('wilcox.test' %in% geneFilterMethod){
            cat("... Performing Wilcoxon analysis \n")
            WilcoxTest <- data.frame()
            data.wilcox <- final_norm.data_training |> dplyr::rename_with(~ str_replace_all(., "-", "___"))
            for (gene in all_genes){
                gene <- gsub("-", "___", gene)
                formula_str <- paste(gene, "~", paste(phenotype))
                wilcox_res <- wilcox.test(as.formula(formula_str), data = data.wilcox, conf.int = TRUE)
                WilcoxTest <- rbind(WilcoxTest,
                    data.frame(Gene = gene, p.value = wilcox_res$p.value,
                        lower_ci = wilcox_res$conf.int[2],
                        upper_ci = wilcox_res$conf.int[2]))
            }
            WilcoxTest$Gene <- gsub("___","-",WilcoxTest$Gene)
            WilcoxTest$p.value <- p.adjust(WilcoxTest$p.value, method='fdr')

            topGenes_WilcoxTest <- WilcoxTest |> dplyr::filter(p.value < Wilcox.p.value & 
                sign(lower_ci) == sign(upper_ci)) |> pull(Gene)
        }
        


        ######################################
        #              TASK 8
        # SIGNATURE DISCCOVERY STEP 1:
        # (E) GENE PRE-FILTERING BY t-TEST
        ######################################
        if('t.test' %in% geneFilterMethod){
            cat("... Performing t-test analysis \n")
            tTest <- data.frame()
            data.recoded <- final_norm.data_training |> dplyr::rename_with(~ str_replace_all(., "-", "___"))
            for (gene in all_genes){
                gene <- gsub("-", "___", gene)
                formula_str <- paste(gene, "~", paste(phenotype))
                t_res <- t.test(as.formula(formula_str), data = data.recoded)
                tTest <- rbind(tTest,
                    data.frame(Gene = gene, p.value = t_res$p.value,
                        lower_ci = t_res$conf.int[2],
                        upper_ci = t_res$conf.int[2]))
            }
            tTest$Gene <- gsub("___","-",tTest$Gene)
            tTest$p.value <- p.adjust(tTest$p.value, method='fdr')

            topGenes_tTest <- tTest |> dplyr::filter(p.value < tTest.p.value & 
                sign(lower_ci) == sign(upper_ci)) |> pull(Gene)
        }


        ######################################
        #              TASK 9
        # SIGNATURE DISCCOVERY STEP 1:
        # (F) GENE PRE-FILTERING BY ABRIDGED SUBSET SELECTION # RECURSIVE FEATURE ELIMINATION
        ######################################
        # We'll perform feature selection/reduction using abridged subset selection, where
        # we perform stepwise regression in step 1, and then followed by recursive feature elimination in step 2.
        # We'll use the normalized expression data.
        if('rfe' %in% geneFilterMethod){
            cat("... Performing Recursive Feature Elimination \n")
            df_tmp <- dplyr::select(final_norm.data_training, 
                    -c(all_of(c(batchVariable,covariate)))) |> 
                tibble::column_to_rownames(sampleID) |>  
                dplyr::rename('Response'=all_of(phenotype)) |>
                mutate(Response = as.factor(Response), .before=1)

            ctrl <- rfeControl(functions=rfFuncs, method="cv", number=10)
            rfe_result <- rfe(x=df_tmp[,-1], y=df_tmp[,1], sizes=c(1:4), rfeControl=ctrl)
            n.top_rfe <- round(nrow(expMat)*prop.topGenes.RFE, 0) # for RFR, we'll select top n% of features
            topGenes_rfe <- rfe_result$optVariables[1:n.top_rfe]
        }


         ######################################
        #              TASK 10
        # SIGNATURE DISCCOVERY STEP 1:
        # (G) GENE PRE-FILTERING USING BORUTA ALGORITHM
        ######################################
        if('boruta' %in% geneFilterMethod){
            cat("... Variable secectiion using Boruta Algorithm \n")
            set.seed(101)
            df_tmp <- dplyr::select(final_norm.data_training, 
                        -c(all_of(c(batchVariable,covariate)))) |> 
                    tibble::column_to_rownames(sampleID) |>  
                    dplyr::rename('Response'=all_of(phenotype)) |>
                    mutate(Response = as.factor(Response), .before=1)

            boruta_mod <- Boruta::Boruta(Response~., data=df_tmp, pValue = 0.05,
                getImp = getImpRfZ, # getImpRfGini,
                maxRuns=100, doTrace=0)
            topGenes_boruta <- boruta_mod$finalDecision[boruta_mod$finalDecision %in% c("Confirmed",'Tentative')] |> names()

        }

        # ---------------
        # Obtain genes retained from the various filtering methods
        # ---------------
        top.gene.list <- list(pearson.r = 
                `if`('pearson.r' %in% geneFilterMethod, topGenes_PearsonCorr, NA),
            hedges.g = `if`('hedges.g' %in% geneFilterMethod, topGenes_HedgesEffSize, NA),
            deg = `if`('deg' %in% geneFilterMethod, topGenes_DEG, NA),
            rfe = `if`('rfe' %in% geneFilterMethod, topGenes_rfe, NA),
            wilcox.test = `if`('wilcox.test' %in% geneFilterMethod, topGenes_WilcoxTest, NA),
            t.test = `if`('t.test' %in% geneFilterMethod, topGenes_tTest, NA),
            boruta = `if`('boruta' %in% geneFilterMethod, topGenes_boruta, NA))
        
        top.gene.list_filt <- top.gene.list[names(top.gene.list) %in% geneFilterMethod]
        genes.retained.after.filter <- Reduce(intersect, top.gene.list_filt)

        return(genes.retained.after.filter)
    }




    run_cross_validation <- function(expression_data, labels, k, ...){
        folds <- caret::createFolds(metaData[[labels]], k = k, list = TRUE)

        cat("Performing cross validation to select important genes ...\n")
        # List to store top genes from each fold
        top_genes_list <- list()
        for (i in seq_along(folds)) {
            test_indices <- folds[[i]]
            train_indices <- setdiff(seq_len(nrow(expression_data)), test_indices)
            
            train_data <- expression_data[train_indices, , drop = FALSE]
            train_labels <- train_data[[labels]]
            
            test_data <- expression_data[test_indices, , drop = FALSE]
            test_labels <- test_data[[labels]]
            
            # Call the existing 'prefilter_genes' function to get top genes            
            prefilter_top_genes <- prefilter_genes(train_data,...)

            top_genes_list[[paste0("Fold_", i)]] <- prefilter_top_genes
        }

        return(cv.gene.list = top_genes_list)
    }
    
    # ---------------
    # Extract genes retained from the various filtering methods
    # following cross-validation. 
    # ---------------
    if(crossValidateGeneFiltering){
        cv.res.filter <- run_cross_validation(final_count.data_training, labels = phenotype, 
            k = nCV, geneFilterMethod)

        num.retain <- round((proportion.top.CV.genes*nCV),0)

        top.genes.cv <- unlist(unname(cv.res.filter)) |> table() |>
            as.data.frame() |> dplyr::rename('Gene'='Var1') |>
            arrange(desc(Freq)) |> dplyr::filter(Freq >= num.retain) |>
            pull(Gene) |> as.vector()
    }else{
        top.genes.cv <- prefilter_genes(final_count.data_training, geneFilterMethod, ...)
    }
    
    if(length(top.genes.cv) < 2){stop("\nToo few genes (< 2) genes retained after filtering. It  might be due to very stringent filtering thresholds. Try again.")}

    cat("\n==========================")
    cat("\n",length(top.genes.cv), "top genes retained after variable selection")
    if(length(top.genes.cv) <= 20){
        cat("\n[",top.genes.cv, "]")
    }else{
        cat("\n[",top.genes.cv[1:20], "...]")
    }
    
    cat("\n==========================\n\n")




    # ***********************************
    # ***********************************
    
    #####################################
    #####################################
    # PREPARE THE MODEL DISCOVERY DATA
    #####################################
    #####################################

    ######################################
    # For signature discovery,
    # split the discovery data into training + test
    ######################################
    # We'll train using the top consistently retained list of
    # genes from the model pre-selection process.
    train_data <- dplyr::select(final_norm.data_training, 
            -c(all_of(c(batchVariable,covariate)))) |>
        as_tibble() |> tibble::column_to_rownames(sampleID) |> 
        dplyr::rename('Response'=all_of(phenotype)) |>
        mutate(Response = as.factor(Response), .before=1) |>
        dplyr::select(Response, any_of(top.genes.cv))
    
    test_data <- dplyr::select(final_norm.data_testing, 
            -c(all_of(c(batchVariable,covariate)))) |>
        as_tibble() |> tibble::column_to_rownames(sampleID) |> 
        dplyr::rename('Response'=all_of(phenotype)) |>
        mutate(Response = as.factor(Response), .before=1) |>
        dplyr::select(Response, any_of(top.genes.cv))

    # Sanity check!!
    common.vars <- intersect(colnames(train_data),colnames(test_data))
    train_data <- dplyr::select(train_data, all_of(common.vars))
    test_data <- dplyr::select(test_data, all_of(common.vars))

    ######################################
    #              TASK 7
    # SIGNATURE DISCOVERY STEP:
    # MODEL 1: SUPPORT VECTOR MACHINE (SVM)
    ######################################
    if ('SVM' %in% trainModel){
        # cat("\n............................\n")
        cat("Running Suport Vector Machine model ...\n")
        # Train and test the model.
        svmModel <- e1071::svm(train_data[,-1], factor(train_data[,1], levels=c(pheno1, pheno2)), 
            kernel = "linear", cost = 1, scale = FALSE,probability=TRUE) # Train the SVM model
        svm_preds <- predict(svmModel, test_data[,-1], probability=TRUE) # Make predictions on the test set
        svm_predictions <- attr(svm_preds, "probabilities")[,pheno2]
        
        pfun_svm <- function(model, newdata) {
            attr(predict(model, newdata, probability = TRUE), "probabilities")[,2]  # Extract probabilities for class 1
        }
        
        # -- Calculate shap values for variable importance 
        shap.explainer_svm <- fastshap::explain(svmModel, X = test_data[,-1], pred_wrapper = pfun_svm)
        shap.feature_svm <- apply(shap.explainer_svm, 2, mean)
        shap.score_svm.model <- as.data.frame(shap.feature_svm) |>
            tibble::rownames_to_column("Variable") |>
            dplyr::rename('shap_score'='shap.feature_svm') 
        # pfun <- function(object, newdata) {
        #     probs <- attr(predict(object, newdata, probability = TRUE), "probabilities")
        #     as.numeric(probs[, pheno2])
        # }
        # -- Calculate Herfindahl-Hirschman Index (HHI)-based Feature Importance
        # hhi.feature_svm <- abs(t(svmModel$coefs) %*% svmModel$SV)
        # hhi.normalized.weights_svm <- hhi.feature_svm / sum(hhi.feature_svm)
        # hhi_index_svm <- sum(hhi.normalized.weights_svm^2)

        # -- Calculate permutation-based feature importance
        permutation.feature_svm <- vip::vi(svmModel, method = "permute", train = test_data, target = "Response",
            metric = "logloss", pred_wrapper = pfun_svm, nsim = 100, reference_class = pheno2)

        permutation.score_svm.model <- permutation.feature_svm |>
            dplyr::rename('permutation_score'='Importance') |>
            dplyr::select(-StDev)

        # cat("A SVM-based model has selected the following top ", maxSignSize, " genes for further evaluation: \n")
        # cat(svm_geneSignature, "\n............................\n")
    }
    

    if ('RF' %in% trainModel) {
        ######################################
        #              TASK 8
        # SIGNATURE DISCOVERY STEP:
        # MODEL 2: RANDOM FOREST (RF)
        ######################################
        # Train and test the model.
        # cat("\n............................\n")
        cat("Running Random Forest model ...\n")
        num.points <- ncol(train_data) - 1
        if(num.points >2){
            tune_grid <- expand.grid(mtry = seq(2, sqrt(num.points), by = 1)) 
        }else{
            tune_grid <- data.frame(mtry=2)
        }
         
        rf_tuned <- train(x = train_data[,-1], y = train_data[,1], # Tune 'mtry' parameter
            method = "rf", tuneGrid = tune_grid, ntree = 1000, 
            trControl =  trainControl(method = "repeatedcv", number = 5, repeats=10))

        set.seed(1024)
        rfModel <- randomForest(x=train_data[,-1], mtry = rf_tuned$bestTune$mtry,
            y = train_data[,1], ntree=1000) 
        rf_predictions <- predict(rfModel, test_data[,-1],type='prob')[,pheno2]

        # -- Calculate shap values for variable importance 
        pfun_rf <- function(object, newdata) {
            predict(object, newdata, type = "prob")[,2]  # Extract probabilities for the positive class
        }
        sample.shap.score_rf.model <- fastshap::explain(rfModel, X = test_data[,-1], 
            pred_wrapper = pfun_rf)
        # sample.shap.score2_rf.model <- shapviz(sample.shap.score_rf.model, X = train_data[, -1])
        shap.score_rf.model <- colMeans(sample.shap.score_rf.model) |>
            as.data.frame() |> tibble::rownames_to_column("Variable") |>
            dplyr::rename('shap_score'=2)

        # -- Calculate permutation-based feature importance
        permutation.feature_rf <- vip::vi(rfModel, method = "permute", train = test_data, target = "Response",
            metric = "logloss", pred_wrapper = pfun_rf, nsim = 100, reference_class = pheno2)

        permutation.score_rf.model <- permutation.feature_rf |>
            dplyr::rename('permutation_score'='Importance') |>
            dplyr::select(-StDev)

        # cat("A RF-based model has selected the following top ", maxSignSize, " genes for further evaluation: \n")
        # cat(rf_geneSignature, "\n............................\n")
    }
    
    
    if ('XGBoost' %in% trainModel) {
        ######################################
        #              TASK 9
        # SIGNATURE DISCOVERY STEP:
        # MODEL 3: EXTREME GRADIENT BOOST
        ######################################
        # cat("\n............................\n")
        cat("Running XGBoost model ...\n")
        # Set parameters for XGBoost model
        model_params <- list(objective = "binary:logistic",  
            eval_metric = "logloss", eta = 0.1, max_depth = 3)

        # Train the XGBoost model
        xgb_model <- xgboost(data = as.matrix(train_data[,-1]), 
            label = ifelse(train_data$Response == pheno1, 0, 1), # requires numeric outcome.
            params = model_params, nrounds = 1000, verbose=0)
        xgboost_predictions <- stats::predict(xgb_model, as.matrix(test_data[,-1])) 
        
        # XGBoost predictions (probabilities) may be poorly calibrated. Let's calibrate it, if necessary.
        brier_score <- ModelMetrics::brier(xgboost_predictions, ifelse(test_data$Response == pheno1, 0, 1))
        if(brier_score >= 0.25){ # brier_score of ~ 0.25 or more implies poor calibration.
            # Calibrate using isotonic regression (non-parametric calibration).
            # iso_model <- isoreg(xgboost_predictions, ifelse(test_data$Response == pheno1, 0, 1))
            # xgboost_predictions <- approx(iso_model$x, iso_model$yf, xgboost_predictions)$y

            # Calibrate using Platt Scaling (Logistic Regression)
            platt_model <- glm(ifelse(test_data$Response == pheno1, 0, 1) ~ xgboost_predictions, family = "binomial")
            xgboost_predictions <- predict(platt_model, newdata = data.frame(xgboost_predictions = xgboost_predictions), type = "response")
        }

        # -- Calculate shap values for variable importance 
        sample.shap.score_xgboost.model <- shap.values(xgb_model, as.matrix(test_data[,-1]))
        shap.score_xgboost.model <- data.frame(Variable = names(sample.shap.score_xgboost.model$mean_shap_score),
            shap_score = sample.shap.score_xgboost.model$mean_shap_score) 

        # -- Calculate permutation-based feature importance
        pfun_xgb <- function(object, newdata) {predict(object, as.matrix(newdata))}
        permutation.feature_xgboost <- vip::vi(xgb_model, method = "permute", train = test_data, target = "Response",
            metric = "logloss", pred_wrapper = pfun_xgb, nsim = 100, reference_class = pheno2)

        permutation.score_xgboost.model <- permutation.feature_xgboost |>
            dplyr::rename('permutation_score'='Importance') |>
            dplyr::select(-StDev)
    
    }
    
    
    if ('KNN' %in% trainModel) {
        ######################################
        #              TASK 10
        # SIGNATURE DISCOVERY STEP:
        # MODEL 4: K-NEAREST NEIGHBOUR
        ######################################
        # cat("\n............................\n")
        cat("Running K-Nearest Neighbour model ...\n")

        # Train and test the KNN model
        # Permutation importance measures the effect of each 
        # feature on the model's accuracy by shuffling feature values and observing the impact.
        set.seed(123)
        # the method requires not hypthen (-) in variable names.
        train_data_knn <- train_data |> dplyr::rename_with(~ str_replace_all(., "-", "___"))
        test_data_knn <- test_data |> dplyr::rename_with(~ str_replace_all(., "-", "___"))

        knn_model <- class::knn(train = train_data_knn[,-1], test = test_data_knn[,-1], 
            cl = train_data_knn[,1], prob=TRUE, k = 10)
        # knn_predictions <- predict(knn_model, newdata = test_data_knn, type = "prob")[,2]

        # -- Calculate shap values for variable importance 
        pfun_knn <- function(object, newdata) {
            knn_pred <- class::knn(train = train_data[,-1], test = newdata, cl = train_data[,1], k = 10, prob = TRUE)
            attr(knn_pred, "prob")  # Extract probability for the predicted class
        }
        sample.shap.score_knn.model <- fastshap::explain(knn_model, X = test_data_knn[,-1], 
            pred_wrapper = pfun_knn)
        shap.score_knn.model <- colMeans(sample.shap.score_knn.model) |>
            as.data.frame() |> tibble::rownames_to_column("Variable") |>
            mutate(Variable = gsub("___","-",Variable)) |>
            dplyr::rename('shap_score'=2)
        
        # -- Calculate permutation-based feature importance
        permutation.feature_knn <- vip::vi(knn_model, method = "permute", train = test_data, target = "Response",
            metric = "logloss", pred_wrapper = pfun_knn, nsim = 100, reference_class = pheno2)

        permutation.score_knn.model <- permutation.feature_knn |>
            dplyr::rename('permutation_score'='Importance') |>
            dplyr::select(-StDev)
        
        # cat("A K-Nearest Neighbour-based model has selected the following top ", maxSignSize, " genes for further evaluation: \n")
        # cat(knn_geneSignature, "\n............................\n")

    }

 
    ######################################
    # SIGNATURE DISCOVERY STEP
    # SOFT-VOTING CLASSIFIER FROM TRAINED MODELS
    ######################################
    # soft_voting_probs <- cbind(
    #     `if`('SVM' %in% trainModel, svm_predictions, NA),
    #     `if`('RF' %in% trainModel, rf_predictions, NA),
    #     `if`('XGBoost' %in% trainModel, xgboost_predictions, NA),
    #     `if`('KNN' %in% trainModel, knn_predictions, NA)) |>
    #     rowMeans(na.rm=TRUE)

    ## -- Summarize the shap values and permutation importance from various models
    if (!is.null(trainModel)){
        shap.values_from.models <- data.frame(Variable = top.genes.cv)
        permut.import_from.models <- data.frame(Variable = top.genes.cv)
        if('SVM' %in% trainModel){
            shap.values_from.models <- left_join(shap.values_from.models, 
                dplyr::rename(shap.score_svm.model,'svm'='shap_score') |>
                    mutate(svm = min_max_normalize(svm)), by = 'Variable')
            
            permut.import_from.models <- left_join(permut.import_from.models, 
                dplyr::rename(permutation.score_svm.model,'svm'='permutation_score') |>
                    mutate(svm = min_max_normalize(svm)), by = 'Variable')
        }
        if('RF' %in% trainModel){
            shap.values_from.models <- left_join(shap.values_from.models, 
                dplyr::rename(shap.score_rf.model,'rf'='shap_score') |>
                    mutate(rf = min_max_normalize(rf)), by = 'Variable')
            
            permut.import_from.models <- left_join(permut.import_from.models, 
                dplyr::rename(permutation.score_rf.model,'rf'='permutation_score') |>
                    mutate(rf = min_max_normalize(rf)), by = 'Variable')
        }
        if('XGBoost' %in% trainModel){
            shap.values_from.models <- left_join(shap.values_from.models, 
                dplyr::rename(shap.score_xgboost.model,'xgboost'='shap_score') |>
                    mutate(xgboost = min_max_normalize(xgboost)), 
                by = 'Variable')
            
            permut.import_from.models <- left_join(permut.import_from.models, 
                dplyr::rename(permutation.score_xgboost.model,'xgboost'='permutation_score') |>
                    mutate(xgboost = min_max_normalize(xgboost)), 
                by = 'Variable')
        }
        if('KNN' %in% trainModel){
            shap.values_from.models <- left_join(shap.values_from.models, 
                dplyr::rename(shap.score_knn.model,'knn'='shap_score') |>
                    mutate(knn = min_max_normalize(knn)), 
                by = 'Variable')
            
            permut.import_from.models <- left_join(permut.import_from.models, 
                dplyr::rename(permutation.score_knn.model,'knn'='permutation_score') |>
                    mutate(knn = min_max_normalize(knn)), 
                by = 'Variable')
        }

        # -----------
        # Combining Shapley Values & Permutation Importance
        # to obtain a robust score for variable rankings.
        # -----------
        cat("Sumarizing variable importance ...\n")
        Disease.score <- data.frame()
        for (gene_i in shap.values_from.models$Variable){
            df.shap <- shap.values_from.models |> column_to_rownames('Variable')
            df.permut <- permut.import_from.models |> column_to_rownames('Variable')#|> as.matrix()
            
            if(length(trainModel) > 1){
                gene.score.models <- shapley.ratio*df.shap[gene_i, ] + permut.import.ratio*df.permut[gene_i, ]
                gene.score <- rowMeans(gene.score.models) # mean of scores from different models.
            }else{
                gene.score.models <- as.vector(shapley.ratio*df.shap[gene_i, ]) + as.vector(permut.import.ratio*df.permut[gene_i, ])
                gene.score <- gene.score.models
            }
            
            Disease.score <- rbind(Disease.score, 
                data.frame(Variable = gene_i, Score = gene.score))
        }

        topCommonSign <- Disease.score |> arrange(desc(Score)) |>
            head(maxSignSize) |> 
            pull(Variable)

        
        if(length(topCommonSign)==0){stop("\n\nThere's no gene common to all chosen ML methods.\n 
            Try adjusting the thresholds for gene filtering or selection of top genes.\n")}

        cat("Refined gene for signature discovery: n=",length(topCommonSign)," [",topCommonSign,"]")

    }else{
        cat("Additional gene selection ML model not provided, ")
        cat("signature wil be discovered from outcome-associated list of genes retained from pre-filtering.\n\n")
        
        topCommonSign <- top.genes.cv
    }
    
   





    ######################################
    #  THE FINAL PARSIMONIOUS SIGNATURE
    ######################################
    # We've performed variable selection to obtain top outcome-associated variables (genes). 
    # We now want to use this refined list of genes to derive the best predictive parsimonious biomarker.
    # The methods to apply to obtain the parsimonious signature include greedy forward, greedy backward, and
    # combinatorial search search. 
    
   
    # ----------------------------
    # Function for forward search
    # ----------------------------
    greedy_forward_search <- function(train_expr, train_labels, 
            test_expr, test_labels,
            sig_gene_list, up_genes_list, down_genes_list, 
            auc_threshold, ...) {
        selected_up <- c()
        selected_down <- c()
        selected_genes <- c()
        current_weighted_auc <- 0
        
        remaining_genes <- sig_gene_list
  
        while (length(remaining_genes) > 0) {
            auc_increase <- numeric(length(remaining_genes))
            for (i in seq_along(remaining_genes)) {
                gene <- remaining_genes[i]
                
                # Determine if gene is up- or down-regulated
                if (gene %in% up_genes_list) {
                    candidate_up <- c(selected_up, gene)
                    candidate_down <- selected_down
                } else if (gene %in% down_genes_list) {
                    candidate_up <- selected_up
                    candidate_down <- c(selected_down, gene)
                } else {
                    next  # Skip if not in lists
                }
      
            # --- Compute signature scores ---
            compute_signature <- function(expr_data, up_genes, down_genes) {
                up_mean <- if (length(up_genes) > 0) {
                colMeans(expr_data[up_genes, , drop = FALSE])
                } else {
                rep(0, ncol(expr_data))
                }
                down_mean <- if (length(down_genes) > 0) {
                colMeans(expr_data[down_genes, , drop = FALSE])
                } else {
                rep(0, ncol(expr_data))
                }
                up_mean - down_mean
            }
      
            train_score <- compute_signature(train_expr, candidate_up, candidate_down)
            test_score  <- compute_signature(test_expr, candidate_up, candidate_down)
            
            # --- Compute AUCs ---
            train_auc <- pROC::auc(pROC::roc(train_labels, train_score, quiet = TRUE)) * 100
            test_auc  <- pROC::auc(pROC::roc(test_labels, test_score, quiet = TRUE)) * 100
            
            # Weighted AUC (can be adjusted; here equal weights)
            # weighted_auc <- (train_auc + test_auc) / 2
            weighted_auc <- signRefinement.trainData.ratio*train_auc + signRefinement.testData.ratio*test_auc
            auc_increase[i] <- weighted_auc
            }
            
            # Select gene with max weighted AUC
            best_idx <- which.max(auc_increase)
            best_gene <- remaining_genes[best_idx]
            best_weighted_auc <- auc_increase[best_idx]

            if ((best_weighted_auc - current_weighted_auc) >= auc_threshold) {
                selected_genes <- c(selected_genes, best_gene)
                if (best_gene %in% up_genes_list) {
                    selected_up <- c(selected_up, best_gene)
                } else {
                    selected_down <- c(selected_down, best_gene)
                }
                current_weighted_auc <- best_weighted_auc
                remaining_genes <- setdiff(remaining_genes, best_gene)
                cat("Added gene:", best_gene, " | Weighted AUC:", round(current_weighted_auc, 2), "\n")
            } else {
                break  # Stop if no gene improves enough
            }
        }

    
        # generate AUC plot
        df_scores <- data.frame(Score = `if`(length(selected_up)>0, as.data.frame(t(test_data)) |>
                dplyr::select(all_of(selected_up)) |> rowMeans(), 0) - 
            `if`(length(selected_down)>0, as.data.frame(t(test_data)) |>
                dplyr::select(all_of(selected_down)) |> rowMeans(), 0),
            Outcome = labels_test.data)
        
        rocObj <- pROC::roc(df_scores$Outcome, df_scores$Score, ci=TRUE, quiet=TRUE)
        auc_values <- list(RES = paste0(format(round(rocObj$ci[2]*100,1),1), "% (",
            format(round(rocObj$ci[1]*100,1),1),"-", format(round(rocObj$ci[3]*100,1),1), "%)"))

        labels <- list(RES = paste0("AUC ", auc_values$RES))
        rocList <- list()
        rocList[[labels$RES]] <- rocObj

        AUC_plot <- pROC::ggroc(rocList, legacy.axes=TRUE, size=1.5) + 
            geom_abline(slope=1, intercept = 0, linetype = "dashed", alpha=0.7, color = "grey") + 
            coord_equal() +
            geom_segment(aes(x = 0, xend = 1, y = 0, yend = 1), color="darkgrey", linetype="dashed") +
            labs(y='Sensitivity', x = '1 - Specificty') + labs_pubr() + theme_pubr() + 
            scale_color_manual(values = `if`(is.null(AUC.plot.colour), 'red',AUC.plot.colour)) +
            theme(legend.title=element_blank(),
                legend.position = c(0.62, 0.20),
                legend.text = element_text(size = 12, face='bold',angle = 0, vjust = 0.5),
                axis.line =  element_line(linewidth=0),
                axis.text.x =  element_text(size = 12, face='bold',angle = 0, vjust = 1),
                axis.text.y =  element_text(size = 12, face='bold',angle = 0, vjust = 1),
                axis.title.x = element_text(size = 12, face='bold',angle = 0, vjust = 1),
                axis.title.y = element_text(size = 12, face='bold'),
                panel.border = element_rect(color = "black", fill = NA, linewidth = 1)) 


        # calculate other performance metrics (sensitivity, specificity, etc)
        best_thresh <- pROC::coords(rocObj, "best", ret = "threshold")
        Predicted_Classes <- as.factor(ifelse(df_scores$Score >=best_thresh$threshold, 1, 0))
        confMat <- caret::confusionMatrix(Predicted_Classes, as.factor(df_scores$Outcome)) 
        perform_metrics <- confMat[[4]] |> as.data.frame() |>
            tibble::rownames_to_column("Metric") |>
            dplyr::rename('Value'='confMat[[4]]') |> 
            tibble::column_to_rownames('Metric')

        other_metrics <- data.frame(Signature.genes = paste0(selected_genes, collapse=", "),
            AUC =  rocObj$ci[2], AUC_95CI.low = rocObj$ci[1], AUC_95CI.up = rocObj$ci[3],
            Sensitivity = perform_metrics['Sensitivity','Value'],
            Specificity = perform_metrics['Specificity','Value'],
            F1 = perform_metrics['F1','Value'],
            Pos.Pred.Value = perform_metrics['Pos Pred Value','Value'],
            Neg.Pred.Value = perform_metrics['Neg Pred Value','Value'])


        cat('Final ',length(selected_genes),"gene signature: ",paste(shQuote(selected_genes), collapse = ","))

        list(up_genes = selected_up,
            down_genes = selected_down,
            final_auc = current_weighted_auc,
            signature_genes = selected_genes,
            filtered_genes = top.genes.cv,
            AUC_plot = AUC_plot,
            performance.metric = other_metrics,
            training_data = train_data,
            testing_data = test_data,
            call = main_func_call)
    }


    # ----------------------------
    # Function for backward search
    # ----------------------------
    greedy_backward_search <- function(train_expr, train_labels, 
        test_expr, test_labels,
        sig_gene_list, up_genes_list, down_genes_list, 
        auc_threshold) {
  
        selected_up <- up_genes_list[up_genes_list %in% sig_gene_list]
        selected_down <- down_genes_list[down_genes_list %in% sig_gene_list]
        selected_genes <- sig_gene_list
        
        # --- Signature scoring function ---
        compute_signature <- function(expr_data, up_genes, down_genes) {
            up_mean <- if (length(up_genes) > 0) {
            colMeans(expr_data[up_genes, , drop = FALSE])
            } else {
            rep(0, ncol(expr_data))
            }
            down_mean <- if (length(down_genes) > 0) {
            colMeans(expr_data[down_genes, , drop = FALSE])
            } else {
            rep(0, ncol(expr_data))
            }
            up_mean - down_mean
        }

        # --- Initial AUC ---
        train_score <- compute_signature(train_expr, selected_up, selected_down)
        test_score <- compute_signature(test_expr, selected_up, selected_down)
        current_auc <- pROC::auc(pROC::roc(test_labels, test_score, quiet = TRUE)) * 100

        cat("Initial Weighted AUC:", round(current_auc, 2), "\n")

        improved <- TRUE
        while (improved && length(selected_genes) > 1) {
            auc_values <- numeric(length(selected_genes))
            
            for (i in seq_along(selected_genes)) {
            gene <- selected_genes[i]
            candidate_up <- setdiff(selected_up, gene)
            candidate_down <- setdiff(selected_down, gene)
            
            test_score <- compute_signature(test_expr, candidate_up, candidate_down)
            auc_values[i] <- pROC::auc(pROC::roc(test_labels, test_score, quiet = TRUE)) * 100
            }
        
            best_idx <- which.max(auc_values)
            best_auc <- auc_values[best_idx]
            gene_to_remove <- selected_genes[best_idx]
            
            if ((best_auc - current_auc) >= auc_threshold) {
                current_auc <- best_auc
                selected_genes <- setdiff(selected_genes, gene_to_remove)
                selected_up <- setdiff(selected_up, gene_to_remove)
                selected_down <- setdiff(selected_down, gene_to_remove)
                cat("Removed gene:", gene_to_remove, "| New Weighted AUC:", round(current_auc, 2), "\n")
            } else {
                improved <- FALSE
            }
        }

        # generate AUC plot
        df_scores <- data.frame(Score = `if`(length(selected_up)>0, as.data.frame(t(test_data)) |>
                dplyr::select(all_of(selected_up)) |> rowMeans(), 0) - 
            `if`(length(selected_down)>0, as.data.frame(t(test_data)) |>
                dplyr::select(all_of(selected_down)) |> rowMeans(), 0),
            Outcome = labels_test.data)

        rocObj <- pROC::roc(df_scores$Outcome, df_scores$Score, ci=TRUE, quiet=TRUE)
        auc_values <- list(RES = paste0(format(round(rocObj$ci[2]*100,1),1), "% (",
            format(round(rocObj$ci[1]*100,1),1),"-", format(round(rocObj$ci[3]*100,1),1), "%)"))

        labels <- list(RES = paste0("AUC ", auc_values$RES))
        rocList <- list()
        rocList[[labels$RES]] <- rocObj

        AUC_plot <- pROC::ggroc(rocList, legacy.axes=TRUE, size=1.5) + 
            geom_abline(slope=1, intercept = 0, linetype = "dashed", alpha=0.7, color = "grey") + 
            coord_equal() +
            geom_segment(aes(x = 0, xend = 1, y = 0, yend = 1), color="darkgrey", linetype="dashed") +
            labs(y='Sensitivity', x = '1 - Specificty') + labs_pubr() + theme_pubr() + 
            scale_color_manual(values = `if`(is.null(AUC.plot.colour), '#E41A1C',AUC.plot.colour)) +
            theme(legend.title=element_blank(),
                legend.position = c(0.62, 0.20),
                legend.text = element_text(size = 12, face='bold',angle = 0, vjust = 0.5),
                axis.line =  element_line(linewidth=0),
                axis.text.x =  element_text(size = 12, face='bold',angle = 0, vjust = 1),
                axis.text.y =  element_text(size = 12, face='bold',angle = 0, vjust = 1),
                axis.title.x = element_text(size = 12, face='bold',angle = 0, vjust = 1),
                axis.title.y = element_text(size = 12, face='bold'),
                panel.border = element_rect(color = "black", fill = NA, linewidth = 1)) 



        # calculate other performance metrics (sensitivity, specificity, etc)
        best_thresh <- pROC::coords(rocObj, "best", ret = "threshold")
        Predicted_Classes <- as.factor(ifelse(df_scores$Score >=best_thresh$threshold, 1, 0))
        confMat <- caret::confusionMatrix(Predicted_Classes, as.factor(df_scores$Outcome)) 
        perform_metrics <- confMat[[4]] |> as.data.frame() |>
            tibble::rownames_to_column("Metric") |>
            dplyr::rename('Value'='confMat[[4]]') |> 
            tibble::column_to_rownames('Metric')

        other_metrics <- data.frame(Signature.genes = paste0(selected_genes, collapse=", "),
            AUC =  rocObj$ci[2], AUC_95CI.low = rocObj$ci[1], AUC_95CI.up = rocObj$ci[3],
            Sensitivity = perform_metrics['Sensitivity','Value'],
            Specificity = perform_metrics['Specificity','Value'],
            F1 = perform_metrics['F1','Value'],
            Pos.Pred.Value = perform_metrics['Pos Pred Value','Value'],
            Neg.Pred.Value = perform_metrics['Neg Pred Value','Value'])


        cat("Final ", length(selected_genes),"gene signature:", paste(shQuote(selected_genes), collapse = ", "), "\n")

        return(list(
            up_genes = selected_up,
            down_genes = selected_down,
            final_auc = current_auc,
            signature_genes = selected_genes,
            filtered_genes = top.genes.cv,
            AUC_plot = AUC_plot,
            performance.metric = other_metrics,
            training_data = train_data,
            testing_data = test_data,
            call = main_func_call)
            )
    }


    # ----------------------------
    # Function for combinatorial search
    # ----------------------------
    combinatorial_search <- function(...){
        if (length(topCommonSign)>1){
            top_cv_geneList <- topCommonSign
            all.sign.comb <- unlist(lapply(1:length(top_cv_geneList), combn, x=top_cv_geneList, simplify=FALSE), recursive=FALSE)
            sign.comb <- all.sign.comb[lapply(all.sign.comb, length)>1] # excluding signaturs with only 1 element.

            sign.comb_df <- plyr::ldply(sign.comb, rbind) |> t() |> as.data.frame() 
            names(sign.comb_df) <- paste0('Sign',1:ncol(sign.comb_df))
        }else{
            sign.comb_df <- data.frame(Sign1 = topCommonSign)
        }

        # # Run Soft Voting Classifier for all possible signatures
        # # --------------------------------
        PERFORMANCE_ALL_SIGNATURES <- data.frame()
        # rowGeoMean <- function(mat) {exp(rowMeans(mat))}
        for (i in names(sign.comb_df)){
            sign_i <- sign.comb_df[,i]; sign_i <- sign_i[!is.na(sign_i)]

            if(length(intersect(sign_i, down.regulated.genes)) != 0 &
                length(intersect(sign_i, up.regulated.genes)) != 0){
                sign_i.up <- sign_i[sign_i %in% up.regulated.genes]
                sign_i.down <- sign_i[sign_i %in% down.regulated.genes]
                Scores.up <- dplyr::select(as.data.frame(t(test_data)), all_of(sign_i.up)) |> rowMeans()
                Scores.down <- dplyr::select(as.data.frame(t(test_data)), all_of(sign_i.down)) |> rowMeans()
                Scores <- Scores.up - Scores.down
            }else {
            Scores <- dplyr::select(as.data.frame(t(test_data)), any_of(sign_i)) |> rowMeans()
            }
        
            Outcomes <- final_norm.data_testing[[phenotype]]
            auc.sign_i <- pROC::roc(Outcomes, Scores, quiet=TRUE, ci=TRUE)
            best_thresh <- pROC::coords(auc.sign_i, "best", ret = "threshold")
            Predicted_Classes <- factor(ifelse(Scores >=best_thresh$threshold, pheno2, pheno1), levels = c(pheno1, pheno2))
            confMat <- caret::confusionMatrix(Predicted_Classes, Outcomes) 
            perform_metrics <- confMat[[4]] |> as.data.frame() |>
                tibble::rownames_to_column("Metric") |>
                dplyr::rename('Value'='confMat[[4]]') |> 
                tibble::column_to_rownames('Metric')

            tmp_df <- data.frame(Signature = i, Signature.genes = paste0(sign_i, collapse=", "),
                AUC =  auc.sign_i$ci[2], AUC_95CI.low = auc.sign_i$ci[1], AUC_95CI.up = auc.sign_i$ci[3],
                Sensitivity = perform_metrics['Sensitivity','Value'],
                Specificity = perform_metrics['Specificity','Value'],
                F1 = perform_metrics['F1','Value'],
                Pos.Pred.Value = perform_metrics['Pos Pred Value','Value'],
                Neg.Pred.Value = perform_metrics['Neg Pred Value','Value'])

            PERFORMANCE_ALL_SIGNATURES <- rbind(PERFORMANCE_ALL_SIGNATURES, tmp_df)
        }

        PERFORMANCE_ALL_SIGNATURES <- PERFORMANCE_ALL_SIGNATURES |>
            dplyr::arrange(desc(AUC))
        
        optimal_signature <- PERFORMANCE_ALL_SIGNATURES |> 
            arrange(desc(AUC)) |> head(1)
        
        final.signature <- optimal_signature$Signature.genes
        auc_final.sign <- optimal_signature$AUC
       
        # generate AUC plot
        final.signature_vec <- unlist(str_split(final.signature,", "))
        selected_up <- final.signature_vec[final.signature_vec %in% up.regulated.genes]
        selected_down <- final.signature_vec[final.signature_vec %in% down.regulated.genes]

        df_scores <- data.frame(Score = `if`(length(selected_up)>0, as.data.frame(t(test_data)) |>
                dplyr::select(all_of(selected_up)) |> rowMeans(), 0) - 
            `if`(length(selected_down)>0, as.data.frame(t(test_data)) |>
                dplyr::select(all_of(selected_down)) |> rowMeans(), 0),
            Outcome = labels_test.data)
        rocObj <- pROC::roc(df_scores$Outcome, df_scores$Score, ci=TRUE, quiet=TRUE)
        
        auc_values <- list(RES = paste0(format(round(rocObj$ci[2]*100,1),1), "% (",
            format(round(rocObj$ci[1]*100,1),1),"-", format(round(rocObj$ci[3]*100,1),1), "%)"))

        labels <- list(RES = paste0("AUC ", auc_values$RES))
        rocList <- list()
        rocList[[labels$RES]] <- rocObj

        AUC_plot <- pROC::ggroc(rocList, legacy.axes=TRUE, size=1.5) + 
            geom_abline(slope=1, intercept = 0, linetype = "dashed", alpha=0.7, color = "grey") + 
            coord_equal() +
            geom_segment(aes(x = 0, xend = 1, y = 0, yend = 1), color="darkgrey", linetype="dashed") +
            labs(y='Sensitivity', x = '1 - Specificty') + labs_pubr() + theme_pubr() + 
            scale_color_manual(values = `if`(is.null(AUC.plot.colour), '#E41A1C',AUC.plot.colour)) +
            theme(legend.title=element_blank(),
                legend.position = c(0.62, 0.20),
                legend.text = element_text(size = 12, face='bold',angle = 0, vjust = 0.5),
                axis.line =  element_line(linewidth=0),
                axis.text.x =  element_text(size = 12, face='bold',angle = 0, vjust = 1),
                axis.text.y =  element_text(size = 12, face='bold',angle = 0, vjust = 1),
                axis.title.x = element_text(size = 12, face='bold',angle = 0, vjust = 1),
                axis.title.y = element_text(size = 12, face='bold'),
                panel.border = element_rect(color = "black", fill = NA, linewidth = 1)) 


        cat(paste0("\nBest ",length(unlist(str_split(final.signature,", ")))," gene signature: [",final.signature,"], with AUC of ",format(round(auc_final.sign,3),nsmall=3),"\n"))
        cat("Look at other possible signatures in the 'performance.metric' output file.\n")
        
        selected_up <- final.signature_vec[final.signature_vec %in% up.regulated.genes]
        selected_down <- final.signature_vec[final.signature_vec %in% down.regulated.genes]

        return(list(
            up_genes = selected_up,
            down_genes = selected_down,
            final_auc = auc_final.sign,
            signature_genes = final.signature_vec,
            filtered_genes = top.genes.cv,
            AUC_plot = AUC_plot,
            performance.metric = PERFORMANCE_ALL_SIGNATURES,
            training_data = train_data,
            testing_data = test_data,
            call = main_func_call))
    }


    # ==== prepare the available train + test datasets ===== 
    train_data <- train_data <- dplyr::select(final_norm.data_training, 
            -c(all_of(c(batchVariable,covariate,phenotype)))) |>
        as_tibble() |> tibble::column_to_rownames(sampleID) |> t()
    labels_train.data <- ifelse(final_norm.data_training[[phenotype]] == pheno1, 0, 1)

    test_data <- dplyr::select(final_norm.data_testing, 
            -c(all_of(c(batchVariable,covariate,phenotype)))) |>
        as_tibble() |> tibble::column_to_rownames(sampleID) |> t()
    labels_test.data <- ifelse(final_norm.data_testing[[phenotype]] == pheno1, 0, 1)
    # ========================================================
    
    display_time_taken <- function(T1, T2){
        time.taken <- T2 - T1 # calculate difference
        if(time.taken < 60){
            cat("\n\nTotal time elaspsed:", round(time.taken,digits=0), "seconds.\n")
        }else if(time.taken >=60 & time.taken < 3600){
            cat("\n\nTotal time elaspsed:", round(time.taken/60, digits=0), 
            ifelse(round(time.taken/60, digits=0)==1,"minute\n", "minutes.\n"))
        }else{ # for time in hours (>3600 seconds)
            cat("\n\nTotal time elaspsed:", (time.taken %/%3600), 
            ifelse((time.taken %/%3600) < 2,"hour","hours"), 
            round((time.taken %% 3600)/60,digits=0),
            ifelse(round((time.taken %% 3600)/60,digits=0) < 2,"minute.\n","minutes.\n"))
        }

        cat("\nDone! Thank you.\n")
        cat("----------------\n")
    }

    if(signRefinementModel == 'greedy.forward'){
        finalRes <- greedy_forward_search(train_expr = train_data, test_expr = test_data,
            sig_gene_list = topCommonSign,
            up_genes_list = up.regulated.genes, down_genes_list = down.regulated.genes,
            train_labels = labels_train.data, test_labels = labels_test.data,
            auc_threshold = min.auc.threshold)

        end.time <- proc.time()[3] # # Stop the clock; # '3' in seconds.
        display_time_taken(start.time, end.time)

        return(finalRes)
    }else if (signRefinementModel == 'greedy.backward') {
       finalRes <- greedy_backward_search(train_expr = train_data, 
            test_expr = test_data,
            sig_gene_list = topCommonSign,
            up_genes_list = up.regulated.genes, down_genes_list = down.regulated.genes,
            train_labels = labels_train.data, test_labels = labels_test.data,
            auc_threshold = min.auc.threshold)
        
        end.time <- proc.time()[3] # # Stop the clock; # '3' in seconds.
        display_time_taken(start.time, end.time)

        return(finalRes)

    }else if(signRefinementModel == 'combinatorial'){
        finalRes <- combinatorial_search()
        
        end.time <- proc.time()[3] # # Stop the clock; # '3' in seconds.
        display_time_taken(start.time, end.time)

        return(finalRes)
    }
     
}