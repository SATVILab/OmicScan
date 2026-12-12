# Run with the installed package, or source R/permutation.R before this file.
if (!exists(".permutation_importance")) {
    library(OmicScan)
    .permutation_importance <- OmicScan:::.permutation_importance
    .knn_case <- OmicScan:::.knn_case
    .svm_case <- OmicScan:::.svm_case
    .train_xgb_case <- OmicScan:::.train_xgb_case
    .rf_case <- OmicScan:::.rf_case
}

set.seed(210)
d <- data.frame(
    Response = factor(rep(c("control", "case"), 20)),
    signal = rep(c(0.1, 0.9), 20),
    constant = 0
)
predict_signal <- function(object, newdata) newdata$signal
for (first in c("control", "case")) {
    d$Response <- relevel(d$Response, ref = first)
    vi <- .permutation_importance(1, d, predict_signal, "case", nsim = 5L)
    stopifnot(all(c("Variable", "Importance", "StDev") %in% names(vi)),
              vi$Importance[vi$Variable == "signal"] > 0,
              vi$Importance[vi$Variable == "constant"] == 0)
}
stopifnot(inherits(try(.permutation_importance(1, d, predict_signal, "unknown"),
                        silent = TRUE), "try-error"))

x <- d[, -1]
x$constant <- seq_len(nrow(x)) / 1000
d$constant <- x$constant
knn <- .knn_case(d, x, "case")
stopifnot(all(knn[d$Response == "control"] == 0), all(knn[d$Response == "case"] == 1))
svm <- e1071::svm(x, d$Response, kernel = "linear", probability = TRUE)
rf <- randomForest::randomForest(x, d$Response, ntree = 30, mtry = 2)
for (prob in list(.svm_case(svm, x, "case"), .rf_case(rf, x, "case"))) {
    stopifnot(all(prob[d$Response == "control"] < 0.5), all(prob[d$Response == "case"] > 0.5))
}

xgb <- .train_xgb_case(d, "case", nrounds = 10L)
check_model <- function(model, wrapper) {
    vi <- .permutation_importance(model, d, wrapper, "case", nsim = 4L)
    stopifnot(vi$Importance[vi$Variable == "signal"] > 0)
}
check_model(svm, function(object, newdata) .svm_case(object, newdata, "case"))
check_model(rf, function(object, newdata) .rf_case(object, newdata, "case"))
check_model(xgb, function(object, newdata) stats::predict(object, as.matrix(newdata)))
check_model(1, function(object, newdata) .knn_case(d, newdata, "case"))

# A numeric case label must select the named column, not its position.
numeric_labels <- factor(as.integer(d$Response == "case"))
rf_numeric <- randomForest::randomForest(x, numeric_labels, ntree = 30, mtry = 2)
stopifnot(all(.rf_case(rf_numeric, x, 1)[numeric_labels == "1"] > 0.5))
