#destiny::DPT and destiny::DiffusionMap related helper functions

calcDPT <- function(dm, nDC = NULL){
  #calculates DPT matrix without running out of memory; identical to as.matrix(DPT). Can be made faster for sure, but it's good enough
  #you can specify the number of Eigenvectors to compute DPT; identical to dm <- DiffusionMap(..., n_eigs = nDC); as.matrix(DPT(dm))
  
  message("Initialising DPT matrix")
  weightedDistEigVecSq <- matrix(0, nrow(dm@eigenvectors), nrow(dm@eigenvectors))
  if (is.null(nDC)){
    nDC = ncol(dm@eigenvectors)
  }
  
  for (i in seq_len(nDC)){
    message(paste("Calculating distances for", colnames(dm@eigenvectors)[i]))
    x <- dm@eigenvectors[, i]
    DistEigVec <- matrix(x, length(x), length(x), byrow = TRUE) - x
    weightedDistEigVecSq <- weightedDistEigVecSq + DistEigVec^2*(dm@eigenvalues[i] / (1 - dm@eigenvalues[i]))^2
  }
  dpt <- sqrt(weightedDistEigVecSq)
  dimnames(dpt) <- list(row.names(dm@eigenvectors), row.names(dm@eigenvectors))
  return(dpt)
}


findTips <- function(dpt, n) {
  #destiny::DPT function that detects tips in triads uses clever but sadly not always functional logic
  #here the logic is much more primitive but effective ;-)
  #a tip is a cell that is will be the furthest away from its most distant point than all of its k nearest neighbours (conveniently denoted here by n)
  apply(dpt, 1, \(x) {
    furthest <- which.max(x)
    nnToFurthest <- dpt[order(x)[1:n], furthest]
    which.max(nnToFurthest) == 1
  })
}


findBranchesFromTip <- function(tip, tips, dpt, w_width){
  tips2 <- tips[tips != tip]
  tipTbl <- expand.grid(tip1 = tip, tip2 = tips2)
  tipTbl[,"tip3"] <- dpt[tip, ] |> which.max()
  tipTbl <- tipTbl[apply(tipTbl, 1, \(x) x[2] != x[3]), ]
  branches <- apply(tipTbl, 1, \(x) destiny:::branchcut(dpt_mat = dpt[, x], bid = apply(dpt[, x], 2, order), b = 1, w_width = w_width))
  names(branches) <- tipTbl[, 2]
  res <- list(branches = branches, tips = tipTbl)
}

source("https://github.com/theislab/destiny/raw/refs/heads/devel/R/smth-gaussian.r")

branchcut2 <- function(dpt_mat, tips, b, w_width) {
  dpt_mat <- dpt_mat[, tips]
  bid <- apply(dpt_mat, 2, order)
  n <- nrow(bid)
  all_branches <- seq_len(3L)
  
  # sanity checks
  stopifnot(b %in% all_branches)
  stopifnot(ncol(dpt_mat) == 3L, ncol(bid) == 3L)
  stopifnot(nrow(dpt_mat) == n)
  stopifnot(is.double(dpt_mat), is.integer(bid))
  
  # find cell indexes per branch
  other <- all_branches[all_branches != b]
  b1 <- other[[1L]]
  b2 <- other[[2L]]
  
  # DPT for other branches, sorted by b3
  b3_idxs <- bid[, b]
  dpt1 <- dpt_mat[b3_idxs, b1]
  dpt2 <- dpt_mat[b3_idxs, b2]
  
  kcor <- vapply(seq_len(n - 1L), function(s1) {
    s2 <- s1 + 1L
    l <- seq_len(s1)
    r <- seq(s2, n)
    
    k_l <- destiny:::kendall_finite_cor(dpt1[l], dpt2[l], dpt1[[s2]], dpt2[[s2]])
    k_r <- destiny:::kendall_finite_cor(dpt1[r], dpt2[r], dpt1[[s1]], dpt2[[s1]])
    
    k_l / s1 - k_r / (n - s1)
  }, double(1L))
  
  
  
  kcorSmth <- smth.gaussian(kcor, w_width)
  cut <- which.max(kcorSmth)
  branch <- b3_idxs[seq_len(cut)]
  brPoint <- b3_idxs[cut]
  
  return(list(kcor = kcor,
              kcorSmth = kcorSmth,
              branch = branch,
              brPoint = brPoint))
}

findBranchesFromTip2 <- function(tip, tips, dpt, w_width){
  #given a tip of a branch and a vector of all tips will attempt to allocate points to a branch
  #does so in triads as per destiny logic suing the given tip, it's most distant tip and will try to identify branching points to 
  #all other tips. only used to find branching points that are later used as a root point
  
  tips2 <- tips[tips != tip]
  tipTbl <- expand.grid(tip1 = tip, tip2 = tips2)
  tipTbl[,"tip3"] <- dpt[tip, ] |> which.max()
  tipTbl <- tipTbl[apply(tipTbl, 1, \(x) x[2] != x[3]), ]
  branches <- apply(tipTbl, 1, \(x) branchcut2(dpt_mat = dpt, tips = x, b = 1, w_width = w_width))
  names(branches) <- tipTbl[, 2]
  res <- list(branches = branches, tips = tipTbl)
}

distMV <- function(m,v) {
  #distance from every row of a matrix to a vector
  m <- as.matrix(m)
  v <- as.numeric(v)
  sqrt(colSums((t(m) - v)^2))
}


#rough branch cutting


findBranchesRough <- function(dpt, root, tip, dm, alpha = 0, beta = 3, plot =T) {
  br <- dpt[tip, ] <= dpt[root, tip]
  br <- which(br)
  res <- dpt[root, br] - dpt[root, tip] + dpt[tip, br]
  b0 <- max(res)/dpt[root, br][which.max(res)]
  b <- tan(atan(b0)/beta)
  branch <- res <= alpha + dpt[root, br]*b
  branch <- names(branch)[branch]
  if (plot) {
    plot(dpt[root, br], res, pch = 20, cex = 0.2, xlab = "DPT from root", ylab = "residual DPT from tip")
    abline(a = 0, b = b0, col = "blue")
    abline(a = alpha, b = b, col = "red")
    
    plot(dm, col = rownames(dm) %in% branch + 1, cex = 0.2, pch = 20)
  }
  
  return(branch)
}

getSmthBranch <- function(dpt, root, tip, dm, nDCs = 3, span = 0.2, width = 50, family = "symmetric"){
  branch <- findBranchesRough(dptm, root = root, tip = tip, dm = dm, beta = 3, alpha = 0.5)
  #branch <- dpt[tip, ] <= dpt[root, tip]
  #branch <- which(branch)
  loList <- lapply(seq_len(nDCs), \(x) loess(dm[branch, x] ~ dpt[root, branch], span = span, family = family))
  pred <- lapply(loList, \(x) predict(x, se = T))
  residuals <- sapply(loList, \(x) x$residuals)
  colnames(residuals) <- colnames(dm)[seq_len(nDCs)]
  fit <- sapply(pred, \(x) x$fit)
  colnames(fit) <- colnames(dm)[seq_len(nDCs)]
  se <- sapply(pred, \(x) x$se)
  colnames(se) <- colnames(dm)[seq_len(nDCs)]
  ids <- abs(residuals) < se*width
  ids <- rownames(ids)[rowSums(ids) == nDCs]
  return(list(fit = fit, residuals = residuals, se = se, ids = ids))
}
