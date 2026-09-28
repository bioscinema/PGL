#' Generate model-based microbiome counts with tree-aligned signals
#'
#' Simulates counts from the observed-support multinomial logit-normal layer
#' used in the manuscript's model-based experiment. Tree-based generation
#' uses the same rooted Brownian correlation as [pgl_fit()]. Active exposure
#' effects are centered within their active set, so every true coefficient
#' vector sums to zero while inactive coefficients remain zero. The supplied
#' eta is the generating support, which need not equal observed nonzero counts.
#'
#' @param N Sample size (default: 50)
#' @param depth Sequencing depth (default: 50000)
#' @param K Number of OTUs (default: 20, must be divisible by 5)
#' @param p Number of X covariates (default: 1)
#' @param d Number of Z covariates (default: 5)
#' @param presence_prob Probability of OTU presence in each sample (default: 0.5)
#' @param phylo_method "iid" for independent presence, or "rtree" for a
#'   random rooted tree and Brownian correlation (default).
#' @param sparsity_level Probability that a coefficient is non-zero (default: 0.3)
#' @param slab_variance Variance scaling for non-zero coefficients in the slab (default: 1.0)
#' @param phylo_alignment Proportion of active taxa assigned to phylogenetically clustered signal groups.
#' @param signal_structure Signal-generation mechanism: "mixed_clade" or "iid_spike".
#' @param min_clade_size Minimum number of tips in a selected signal clade.
#' @param max_clade_size Maximum number of tips in a selected signal clade.
#' @param within_clade_sd Within-clade SD as a fraction of sqrt(slab_variance).
#' @param min_abs_effect Minimum absolute effect as a fraction of sqrt(slab_variance).
#' @param seed Random seed for reproducibility (default: 2026)
#'
#' @return A list containing:
#'   \item{y}{N x K count matrix (observed data)}
#'   \item{X}{N x p covariate matrix}
#'   \item{Z}{N x d covariate matrix}
#'   \item{eta}{N x K presence-absence matrix}
#'   \item{C}{K x K generating correlation matrix, usable as R_phylo in pgl_fit()}
#'   \item{chol_C}{Cholesky decomposition of C}
#'   \item{tree}{Phylogenetic tree (phylo object from ape; NULL if phylo_method='iid')}
#'   \item{truth}{List of true parameters; each beta column sums to zero}
#'   \item{pi}{N x K true probability matrix}
#'   \item{theta}{N x K true abundance parameter matrix}
#'
#' @examples
#' # Generate data with default parameters
#' data <- generate_microbiome_data()
#' 
#' # Generate data with custom parameters
#' data <- generate_microbiome_data(N = 100, K = 40, p = 2, d = 3,
#'                                   sparsity_level = 0.2, seed = 123)
#'
#' @export
#' @importFrom stats qnorm rbinom rmultinom rnorm runif
generate_microbiome_data <- function(N = 50, 
                                     depth = 50000, 
                                     K = 20, 
                                     p = 1, 
                                     d = 5, 
                                     presence_prob = 0.5,
                                     phylo_method = "rtree",
                                     sparsity_level = 0.3,
                                     slab_variance = 1.0,
                                     phylo_alignment = 1,
                                     signal_structure = c("mixed_clade", "iid_spike"),
                                     min_clade_size = 3,
                                     max_clade_size = 15,
                                     within_clade_sd = 0.20,
                                     min_abs_effect = 0.50,
                                     seed = 2026) {
  
  # Check phylo_method
  if (!phylo_method %in% c("iid", "rtree")) {
    stop("phylo_method must be either 'iid' or 'rtree'")
  }
  
  # Check sparsity_level
  if (sparsity_level < 0 || sparsity_level > 1) {
    stop("sparsity_level must be between 0 and 1")
  }
  
  signal_structure <- match.arg(signal_structure)
  
  if (phylo_alignment < 0 || phylo_alignment > 1) {
    stop("phylo_alignment must be between 0 and 1")
  }
  if (min_clade_size < 2) {
    stop("min_clade_size must be at least 2")
  }
  if (max_clade_size < min_clade_size) {
    stop("max_clade_size must be at least min_clade_size")
  }
  if (within_clade_sd < 0) {
    stop("within_clade_sd must be non-negative")
  }
  if (min_abs_effect < 0) {
    stop("min_abs_effect must be non-negative")
  }
  
  # Set seed for reproducibility
  set.seed(seed)
  
  # ============================================================================
  # 1. Create K x K phylogenetic covariance matrix (C)
  # ============================================================================
  if (phylo_method == "iid") {
    # Method 1: IID - diagonal matrix (no phylogenetic correlation)
    C <- diag(K)
    chol_C <- diag(K)
    tree <- NULL  # No tree in this case
    
  } else if (phylo_method == "rtree") {
    # Method 2: Random tree-based covariance
    
    # Use the same rooted Brownian correlation as the PGL fitting model.
    tree <- ape::rtree(K)
    C <- compute_phylogenetic_correlation(tree)
    chol_C <- chol(C)
  }
  
  # ============================================================================
  # 2. Create presence-absence matrix (eta) with phylogenetic structure
  # ============================================================================
  if (phylo_method == "iid") {
    # No phylogenetic structure: independent Bernoulli
    eta.true <- matrix(rbinom(N * K, size = 1, prob = presence_prob), N, K)
    
  } else if (phylo_method == "rtree") {
    # Phylogenetically-structured presence-absence via probit model
    
    # Generate correlated latent variables for each sample
    latent_presence <- matrix(0, N, K)
    for (i in 1:N) {
      latent_presence[i, ] <- t(chol_C) %*% rnorm(K, 0, 1)
    }
    
    # Convert to presence-absence via threshold
    # Threshold chosen to achieve target presence_prob marginally
    threshold <- qnorm(1 - presence_prob)
    eta.true <- (latent_presence > threshold) * 1
    
    # Optional: verify actual presence probability
    actual_presence_prob <- mean(eta.true)
    if (abs(actual_presence_prob - presence_prob) > 0.1) {
      warning(sprintf("Actual presence probability (%.3f) differs from target (%.3f)", 
                      actual_presence_prob, presence_prob))
    }
  }
  
  # ============================================================================
  # 2.5 FIX: Ensure each sample has at least one present OTU
  # ============================================================================
  for (i in 1:N) {
    if (sum(eta.true[i, ]) == 0) {
      # If all OTUs are absent, randomly set one to present
      random_otu <- sample(1:K, 1)
      eta.true[i, random_otu] <- 1
    }
  }
  
  # ============================================================================
  # 3. Generate true exposure effects
  # ============================================================================
  # The active set can be unstructured, partially aligned with the tree, or
  # fully aligned with the tree. Exact sparsity is retained in every setting.
  
  get_descendant_tips <- function(tree, node) {
    children <- tree$edge[tree$edge[, 1] == node, 2]
    if (length(children) == 0) {
      return(if (node <= length(tree$tip.label)) node else integer(0))
    }
    unique(unlist(lapply(children, function(child) {
      if (child <= length(tree$tip.label)) {
        child
      } else {
        get_descendant_tips(tree, child)
      }
    }), use.names = FALSE))
  }
  
  select_nonoverlapping_clades <- function(tree, target_n,
                                           min_size = 3,
                                           max_size = 15) {
    K_tree <- length(tree$tip.label)
    
    if (target_n <= 0L) {
      return(list(
        taxa = integer(0),
        clades = list(),
        internal_nodes = integer(0)
      ))
    }
    if (target_n > K_tree) {
      stop("target_n cannot exceed the number of tree tips")
    }
    
    internal_nodes <- sort(unique(tree$edge[, 1]))
    clade_tips <- lapply(internal_nodes, function(node) {
      sort(unique(get_descendant_tips(tree, node)))
    })
    
    eligible <- which(
      lengths(clade_tips) >= min_size &
        lengths(clade_tips) <= max_size
    )
    
    selected_taxa <- integer(0)
    selected_clades <- list()
    selected_nodes <- integer(0)
    
    while (length(selected_taxa) < target_n && length(eligible) > 0L) {
      remaining <- target_n - length(selected_taxa)
      
      feasible <- eligible[vapply(
        eligible,
        function(idx) {
          tips <- clade_tips[[idx]]
          length(intersect(tips, selected_taxa)) == 0L &&
            length(tips) <= remaining
        },
        logical(1)
      )]
      
      if (length(feasible) == 0L) break
      
      feasible_sizes <- lengths(clade_tips[feasible])
      candidates <- feasible[feasible_sizes == max(feasible_sizes)]
      # Do not call sample(candidates, 1) directly: when candidates has
      # length one and contains an integer m, base R samples from 1:m. That
      # was the source of the old selector's occasional massive overshoot.
      chosen <- candidates[sample.int(length(candidates), 1L)]
      chosen_tips <- clade_tips[[chosen]]
      
      selected_taxa <- sort(unique(c(selected_taxa, chosen_tips)))
      selected_clades[[length(selected_clades) + 1L]] <- chosen_tips
      selected_nodes <- c(selected_nodes, internal_nodes[chosen])
      
      eligible <- eligible[vapply(
        eligible,
        function(idx) {
          length(intersect(clade_tips[[idx]], selected_taxa)) == 0L
        },
        logical(1)
      )]
    }
    
    remainder <- target_n - length(selected_taxa)
    
    if (remainder > 0L) {
      available <- setdiff(seq_len(K_tree), selected_taxa)
      
      if (length(available) < remainder) {
        stop(sprintf(
          "Insufficient unused taxa: need %d but only %d remain",
          remainder, length(available)
        ))
      }
      
      if (length(selected_taxa) > 0L) {
        tree_dist <- ape::cophenetic.phylo(tree)
        nearest_distance <- apply(
          tree_dist[available, selected_taxa, drop = FALSE],
          1L,
          min
        )
        added <- available[order(nearest_distance)][seq_len(remainder)]
      } else {
        added <- available[
          sample.int(length(available), remainder, replace = FALSE)
        ]
      }
      
      selected_taxa <- sort(unique(c(selected_taxa, added)))
      
      for (tip in added) {
        selected_clades[[length(selected_clades) + 1L]] <- as.integer(tip)
        selected_nodes <- c(selected_nodes, NA_integer_)
      }
    }
    
    if (length(selected_taxa) != target_n) {
      stop(sprintf(
        "Clade selector failed: requested %d taxa but returned %d",
        target_n, length(selected_taxa)
      ))
    }
    if (anyDuplicated(selected_taxa)) {
      stop("Clade selector returned duplicated taxa")
    }
    if (any(selected_taxa < 1L | selected_taxa > K_tree)) {
      stop("Clade selector returned invalid taxon indices")
    }
    
    list(
      taxa = as.integer(selected_taxa),
      clades = selected_clades,
      internal_nodes = selected_nodes
    )
  }
  
  draw_nonzero_effect <- function(sd_effect, minimum_fraction) {
    value <- rnorm(1, 0, sd_effect)
    minimum <- minimum_fraction * sd_effect
    if (abs(value) < minimum) {
      value <- sample(c(-1, 1), 1) * minimum
    }
    value
  }
  
  # Use a dedicated RNG stream for exposure effects. This permits direct
  # comparisons across phylo_alignment settings with all other generated
  # components held fixed when the same seed is supplied.
  set.seed(seed + 1000003L)
  
  target_active <- max(1L, min(K, as.integer(round(sparsity_level * K))))
  target_phylo <- as.integer(round(phylo_alignment * target_active))
  target_random <- target_active - target_phylo
  
  inclusion_indicators <- matrix(0L, K, p)
  beta_tilde.true <- matrix(0, K, p)
  beta.true <- matrix(0, K, p)
  
  selected_clades_by_exposure <- vector("list", p)
  selected_nodes_by_exposure <- vector("list", p)
  phylo_taxa_by_exposure <- vector("list", p)
  random_taxa_by_exposure <- vector("list", p)
  active_mean_removed <- numeric(p)
  active_rms_before_centering <- numeric(p)
  active_rms_after_centering <- numeric(p)
  active_rms_target <- rep(sqrt(slab_variance), p)
  
  for (j in seq_len(p)) {
    if (signal_structure == "iid_spike" || phylo_method == "iid") {
      active_taxa <- sample(seq_len(K), target_active)
      phylo_taxa <- integer(0)
      random_taxa <- active_taxa
      selected_clades <- list()
      selected_nodes <- integer(0)
    } else {
      phylo_info <- select_nonoverlapping_clades(
        tree = tree,
        target_n = target_phylo,
        min_size = min_clade_size,
        max_size = max_clade_size
      )
      
      phylo_taxa <- phylo_info$taxa
      remaining_taxa <- setdiff(seq_len(K), phylo_taxa)
      random_taxa <- if (target_random > 0) {
        sample(remaining_taxa, target_random)
      } else {
        integer(0)
      }
      
      active_taxa <- sort(c(phylo_taxa, random_taxa))
      selected_clades <- phylo_info$clades
      selected_nodes <- phylo_info$internal_nodes
    }
    
    active_taxa <- sort(unique(as.integer(active_taxa)))
    
    if (length(active_taxa) != target_active) {
      stop(sprintf(
        "Exposure %d: expected %d active taxa but constructed %d",
        j, target_active, length(active_taxa)
      ))
    }
    if (anyDuplicated(active_taxa)) {
      stop(sprintf("Exposure %d: duplicated active taxa", j))
    }
    if (any(active_taxa < 1L | active_taxa > K)) {
      stop(sprintf("Exposure %d: invalid active taxon index", j))
    }
    
    inclusion_indicators[active_taxa, j] <- 1L
    
    if (length(selected_clades) > 0 && length(phylo_taxa) > 0) {
      for (g in seq_along(selected_clades)) {
        clade <- intersect(selected_clades[[g]], phylo_taxa)
        if (length(clade) == 0) next
        
        clade_center <- draw_nonzero_effect(
          sqrt(slab_variance),
          min_abs_effect
        )
        
        if (length(clade) == 1) {
          deviation <- rnorm(
            1,
            0,
            within_clade_sd * sqrt(slab_variance)
          )
        } else {
          C_sub <- C[clade, clade, drop = FALSE]
          C_sub <- (C_sub + t(C_sub)) / 2 +
            1e-8 * diag(length(clade))
          deviation <- as.numeric(
            t(chol(C_sub)) %*% rnorm(length(clade))
          )
          deviation <- within_clade_sd *
            sqrt(slab_variance) * deviation
        }
        
        beta.true[clade, j] <- clade_center + deviation
      }
    }
    
    if (length(random_taxa) > 0) {
      beta.true[random_taxa, j] <- vapply(
        random_taxa,
        function(k) {
          draw_nonzero_effect(
            sqrt(slab_variance),
            min_abs_effect
          )
        },
        numeric(1)
      )
    }
    
    # -----------------------------------------------------------------------
    # Corrected compositional DGP
    # -----------------------------------------------------------------------
    # The likelihood identifies beta only through its zero-sum representative.
    # Centering all K coefficients after generating a sparse raw vector would
    # turn every inactive coefficient into -mean(beta).  Instead, center only
    # the active coefficients.  Inactive taxa therefore remain exactly zero,
    # while the active support is an identifiable sparse zero-sum contrast.
    raw_active_effect <- beta.true[active_taxa, j]
    active_mean_removed[j] <- mean(raw_active_effect)
    active_rms_before_centering[j] <- sqrt(mean(raw_active_effect^2))

    centered_active_effect <-
      raw_active_effect - active_mean_removed[j]
    centered_rms <- sqrt(mean(centered_active_effect^2))

    if (!is.finite(centered_rms) || centered_rms <= 1e-12) {
      # This event has probability zero under the continuous generator, but a
      # deterministic balanced fallback makes the invariant explicit.
      centered_active_effect <- rep(c(-1, 1), length.out = target_active)
      centered_active_effect <-
        centered_active_effect - mean(centered_active_effect)
      centered_rms <- sqrt(mean(centered_active_effect^2))
    }

    # Standardize every setting to the same target RMS.  This prevents the
    # empirical signal magnitude from becoming confounded with phylogenetic
    # alignment while preserving the relative pattern within the active set.
    centered_active_effect <- centered_active_effect *
      active_rms_target[j] / centered_rms
    beta.true[active_taxa, j] <- centered_active_effect
    active_rms_after_centering[j] <- sqrt(mean(centered_active_effect^2))

    # Retained for backward compatibility with existing evaluation code.
    beta_tilde.true[, j] <- beta.true[, j]
    
    selected_clades_by_exposure[[j]] <- selected_clades
    inactive_taxa <- setdiff(seq_len(K), active_taxa)
    beta.true[inactive_taxa, j] <- 0
    beta_tilde.true[inactive_taxa, j] <- 0
    
    if (sum(inclusion_indicators[, j] == 1L) != target_active) {
      stop(sprintf(
        "Exposure %d: inclusion count is %d rather than %d",
        j, sum(inclusion_indicators[, j] == 1L), target_active
      ))
    }
    if (sum(beta.true[, j] != 0) != target_active) {
      stop(sprintf(
        "Exposure %d: nonzero beta count is %d rather than %d",
        j, sum(beta.true[, j] != 0), target_active
      ))
    }
    if (abs(sum(beta.true[, j])) > 1e-10) {
      stop(sprintf(
        "Exposure %d: corrected beta does not sum to zero (sum=%.3e)",
        j, sum(beta.true[, j])
      ))
    }
    if (abs(active_rms_after_centering[j] - active_rms_target[j]) > 1e-10) {
      stop(sprintf(
        paste0(
          "Exposure %d: active RMS %.12f does not match target %.12f"
        ),
        j, active_rms_after_centering[j], active_rms_target[j]
      ))
    }
    if (!identical(beta.true[, j] != 0, inclusion_indicators[, j] == 1L)) {
      stop(sprintf(
        "Exposure %d: corrected beta support does not match inclusion truth",
        j
      ))
    }
    
    selected_nodes_by_exposure[[j]] <- selected_nodes
    phylo_taxa_by_exposure[[j]] <- phylo_taxa
    random_taxa_by_exposure[[j]] <- random_taxa
  }
  
  actual_phylo_fraction <- vapply(seq_len(p), function(j) {
    length(intersect(
      phylo_taxa_by_exposure[[j]],
      which(inclusion_indicators[, j] == 1L)
    )) / target_active
  }, numeric(1))
  
  selection_truth <- list(
    inclusion_indicators = inclusion_indicators,
    true_active_set = which(inclusion_indicators == 1L, arr.ind = TRUE),
    target_sparsity_level = sparsity_level,
    actual_sparsity_level = mean(inclusion_indicators),
    signal_structure = signal_structure,
    requested_phylo_alignment = phylo_alignment,
    actual_phylo_alignment = actual_phylo_fraction,
    phylo_taxa = phylo_taxa_by_exposure,
    random_taxa = random_taxa_by_exposure,
    selected_clades = selected_clades_by_exposure,
    selected_internal_nodes = selected_nodes_by_exposure,
    within_clade_sd = within_clade_sd,
    min_abs_effect = min_abs_effect,
    corrected_zero_sum_dgp = TRUE,
    active_mean_removed = active_mean_removed,
    active_rms_before_centering = active_rms_before_centering,
    active_rms_after_centering = active_rms_after_centering,
    active_rms_target = active_rms_target,
    beta_column_sums = colSums(beta.true)
  )
  
  # gamma: coefficients for Z covariates
  set.seed(seed + 2000003L)
  gamma.true <- matrix(rnorm(K * d, 0, 0.3), K, d)
  
  # sigma: sample-specific variance
  sigma.true <- runif(N, 0.4, 0.6)
  
  # ============================================================================
  # 4. Generate covariates
  # ============================================================================
  set.seed(seed + 3000003L)
  X <- matrix(rnorm(N * p), N, p)
  Z <- matrix(rnorm(N * d), N, d)
  
  # ============================================================================
  # 5. Generate latent abundances (u) and transform to theta
  # ============================================================================
  set.seed(seed + 4000003L)
  mu.true <- X %*% t(beta.true) + Z %*% t(gamma.true)
  u.true  <- mu.true + sigma.true * matrix(rnorm(N * K), N, K)
  theta.true <- exp(u.true)
  
  # ============================================================================
  # 6. Apply presence-absence and compute probabilities
  # ============================================================================
  c.true  <- eta.true * theta.true
  
  # Compute row sums (total abundance per sample)
  row_sums <- rowSums(c.true)
  
  # Check for zero row sums (should not happen after fix in step 2.5, but double check)
  if (any(row_sums == 0)) {
    stop("Error: Some samples have zero total abundance after applying presence-absence.")
  }
  
  # Normalize to probabilities
  pi.true <- c.true / row_sums
  
  # ============================================================================
  # 7. Generate observed counts
  # ============================================================================
  set.seed(seed + 5000003L)
  y <- matrix(0, N, K)
  for (i in 1:N) {
    # Safety check: ensure probabilities sum to 1 and contain no NA/NaN
    prob_vec <- pi.true[i, ]
    
    if (any(is.na(prob_vec)) || any(is.nan(prob_vec))) {
      stop(sprintf("Sample %d has NA/NaN in probability vector", i))
    }
    
    if (abs(sum(prob_vec) - 1) > 1e-10) {
      # Renormalize if numerical error
      prob_vec <- prob_vec / sum(prob_vec)
    }
    
    # Generate multinomial counts
    y[i, ] <- rmultinom(1, size = depth, prob = prob_vec)
  }
  
  # ============================================================================
  # 8. Name features and return results
  # ============================================================================
  feature_names <- if (is.null(tree)) paste0("taxon", seq_len(K)) else tree$tip.label
  dimnames(C) <- list(feature_names, feature_names)
  dimnames(chol_C) <- list(feature_names, feature_names)
  colnames(y) <- colnames(eta.true) <- colnames(pi.true) <-
    colnames(theta.true) <- colnames(u.true) <- feature_names
  rownames(beta.true) <- rownames(beta_tilde.true) <-
    rownames(gamma.true) <- feature_names
  colnames(X) <- paste0("x", seq_len(p))
  colnames(Z) <- paste0("z", seq_len(d))
  truth <- list(
    u          = u.true,
    beta_tilde = beta_tilde.true,
    beta       = beta.true,
    gamma      = gamma.true,
    sigma      = sigma.true,
    inclusion  = selection_truth  # Ground truth for variable selection
  )
  
  return(list(
    y       = y,
    X       = X,
    Z       = Z,
    eta     = eta.true,
    C       = C,
    chol_C  = chol_C,
    tree    = tree,  # phylogenetic tree (NULL for iid method)
    truth   = truth,
    pi      = pi.true,
    theta   = theta.true,
    depth   = depth,
    dgp_settings = list(
      signal_structure = signal_structure,
      phylo_alignment = phylo_alignment,
      sparsity_level = sparsity_level,
      slab_variance = slab_variance,
      presence_prob = presence_prob,
      min_clade_size = min_clade_size,
      max_clade_size = max_clade_size,
      within_clade_sd = within_clade_sd,
      min_abs_effect = min_abs_effect
    )
  ))
}
