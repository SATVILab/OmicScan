# All four models report the probability of the non-control class.
.permutation_importance <- function(model, data, predict_case, case, nsim = 100L) {
    classes <- levels(data$Response)
    if (length(classes) != 2L || length(case) != 1L || !case %in% classes) {
        stop("Expected a binary Response factor containing the case class.")
    }
    vip::vi(model, method = "permute", train = data, target = "Response",
            metric = "logloss", pred_wrapper = predict_case, nsim = nsim,
            event_level = if (classes[1L] == case) "first" else "second")
}

.svm_case <- function(object, newdata, case) {
    pred <- stats::predict(object, newdata, probability = TRUE)
    attr(pred, "probabilities")[, as.character(case)]
}

.rf_case <- function(object, newdata, case) {
    stats::predict(object, newdata, type = "prob")[, as.character(case)]
}

.knn_case <- function(train, newdata, case) {
    pred <- class::knn(train = train[, -1L, drop = FALSE], test = newdata,
                       cl = train$Response, k = 10, prob = TRUE)
    # class::knn returns the winning vote fraction, including control wins.
    votes <- attr(pred, "prob")
    ifelse(pred == case, votes, 1 - votes)
}

.train_xgb_case <- function(train, case, nrounds = 1000L) {
    # xgboost 3.x ignores the old xgboost(params = ...) argument.
    dm <- xgboost::xgb.DMatrix(as.matrix(train[, -1L, drop = FALSE]),
                               label = as.integer(train$Response == case))
    xgboost::xgb.train(
        params = list(objective = "binary:logistic", eval_metric = "logloss",
                      eta = 0.1, max_depth = 3),
        data = dm, nrounds = nrounds, verbose = 0
    )
}
