# Reference values for the tests and effect sizes of fastmath.stats, see also generate_stats_tests_reference.py.
# Tools: R 4.5.2 (stats, datasets), effectsize 1.0.3, pwr 1.3.0. The versions used are stored under :versions.
# Why R: the conventions of these functions (corrections, tie handling, intervals) follow R.
# Every case stores its data, so the Clojure tests need neither R nor its datasets.
# Run from the repository root: Rscript utils/fastmath/dev/generate_stats_tests_reference.R
# Output: test/resources/stats/tests_r_reference.edn (regeneration is byte-identical, no random numbers).
#
# Excluded: the exact Wilcoxon p-values of data with ties, R falls back to the normal approximation (stored as :method).
suppressMessages({library(effectsize); library(pwr)})

shortest <- function(v) {  # the shortest text read back as the same double
  s <- sprintf("%.15g", v)
  for (d in c("%.16g", "%.17g")) s <- ifelse(as.numeric(s) == v, s, sprintf(d, v))
  s
}
num <- function(v) ifelse(is.nan(v), "##NaN", ifelse(v == Inf, "##Inf", ifelse(v == -Inf, "##-Inf", shortest(v))))
edn <- function(v) {
  if (is.null(v)) return("nil")
  if (inherits(v, "kw")) return(paste0(":", unclass(v)))
  if (is.list(v) && !is.null(names(v)))
    return(paste0("{", paste0(":", names(v), " ", vapply(v, edn, ""), collapse = " "), "}"))
  if (is.list(v)) return(paste0("[", paste(vapply(v, edn, ""), collapse = if (any(vapply(v, is.list, TRUE))) "\n  " else " "), "]"))
  if (is.character(v)) s <- paste0("\"", v, "\"") else if (is.logical(v)) s <- tolower(as.character(v)) else s <- num(as.numeric(v))
  if (length(v) == 1) s else paste0("[", paste(s, collapse = " "), "]")
}
vec <- function(v) as.list(unname(v))  # a vector also for one element
kw <- function(v) structure(v, class = "kw")
quiet <- suppressWarnings
sides <- c("two-sided" = "two.sided", "one-sided-greater" = "greater", "one-sided-less" = "less")
by_side <- function(f) unname(lapply(names(sides), function(s) c(list(sides = kw(s)), f(sides[[s]]))))
val <- function(v) as.numeric(unname(v))

sleep1 <- sleep$extra[sleep$group == 1]; sleep2 <- sleep$extra[sleep$group == 2]
plants <- split(PlantGrowth$weight, PlantGrowth$group)
noties_x <- c(1.83, 0.50, 1.62, 2.48, 1.68, 1.88, 1.55, 3.06, 1.30)
noties_y <- c(0.878, 0.647, 0.598, 2.05, 1.06, 1.29, 1.06001, 3.14, 1.29002)
separated <- list(x = c(1, 2, 3), y = c(10, 11, 12, 13))

ks <- lapply(list(list(x = noties_x, y = noties_y), separated, list(x = 1, y = 2)), function(d)
  list(x = vec(d$x), y = vec(d$y), results = by_side(function(a) { r <- quiet(ks.test(d$x, d$y, alternative = a, exact = TRUE)); list(stat = val(r$statistic), p = r$p.value) })))

wilcox_case <- function(x, y, paired, mu = 0) {
  variants <- list()
  for (exact in c(TRUE, FALSE)) for (correct in c(TRUE, FALSE)) {
    if (exact && !correct) next
    variants[[length(variants) + 1]] <- list(exact = exact, correct = correct, results = by_side(function(a) {
      r <- quiet(wilcox.test(x, y, paired = paired, alternative = a, exact = exact, correct = correct, mu = mu, conf.int = TRUE))
      list(stat = val(r$statistic), p = r$p.value, estimate = val(r$estimate), ci = vec(r$conf.int), method = r$method) }))
  }
  list(x = vec(x), y = if (is.null(y)) NULL else vec(y), mu = mu, variants = variants)
}
mann_whitney <- list(wilcox_case(noties_x, noties_y, FALSE), wilcox_case(sleep1, sleep2, FALSE),
                     wilcox_case(plants$trt1, plants$trt2, FALSE), wilcox_case(noties_x, noties_y, FALSE, 0.5),
                     wilcox_case(separated$x, separated$y, FALSE), wilcox_case((1:60 * 23) %% 61 / 7, (1:41 * 17) %% 43 / 5, FALSE))
wilcoxon <- list(wilcox_case(noties_x, noties_y, TRUE), wilcox_case(sleep1, sleep2, TRUE), wilcox_case(noties_x, NULL, FALSE, 1.5),
                 wilcox_case(((1:60 * 23) %% 61 - 25)^3 / 1000, NULL, FALSE, 0.1))

fisher <- lapply(list(c(3, 1, 1, 3), c(8, 2, 1, 5), c(10, 0, 3, 7), c(0, 5, 6, 0), c(12, 30, 25, 17), c(5, 5, 5, 5)), function(v) {
  m <- matrix(v, 2, byrow = TRUE)
  list(table = list(vec(v[1:2]), vec(v[3:4])), results = by_side(function(a) { r <- fisher.test(m, alternative = a); list(p = r$p.value, "odds-ratio" = val(r$estimate), ci = vec(r$conf.int)) })) })

mcnemar <- lapply(list(c(794, 86, 150, 570), c(10, 2, 9, 12), c(5, 4, 4, 5)), function(v) {
  m <- matrix(v, 2, byrow = TRUE); b <- v[2]; k <- v[3]
  cc <- mcnemar.test(m); nc <- mcnemar.test(m, correct = FALSE)
  list(table = list(vec(v[1:2]), vec(v[3:4])), corrected = list(stat = val(cc$statistic), p = cc$p.value),
       uncorrected = list(stat = val(nc$statistic), p = nc$p.value), exact = list(p = binom.test(b, b + k)$p.value)) })

shapiro <- lapply(list(c(1, 2, 4), sleep1, noties_x, plants$ctrl, PlantGrowth$weight, as.vector(LakeHuron), faithful$eruptions, volcano[1:5000 %% 5307 + 1]), function(x) {
  r <- shapiro.test(x); list(x = vec(x), W = val(r$statistic), p = r$p.value) })

correlation <- lapply(list(list(x = noties_x, y = noties_y), list(x = sleep1, y = sleep2), list(x = mtcars$mpg, y = mtcars$wt),
                           list(x = 1:12, y = c(3, 1, 4, 2, 7, 5, 6, 12, 8, 11, 10, 9)), list(x = 1:12, y = 12:1), list(x = 1:60, y = (1:60 * 23) %% 61)), function(d)
  list(x = vec(d$x), y = vec(d$y), methods = lapply(c("pearson", "spearman", "kendall"), function(m)
    list(method = kw(m), results = by_side(function(a) { r <- quiet(cor.test(d$x, d$y, method = m, alternative = a))
      c(list(estimate = val(r$estimate), stat = val(r$statistic), p = r$p.value, "stat-name" = names(r$statistic)), if (m == "pearson") list(df = val(r$parameter), ci = vec(r$conf.int))) })))))

groups_unequal <- list(c(24, 27, 31, 22, 26), c(30, 35, 33, 38), c(21, 19, 25, 24, 20, 23, 22))
as_frame <- function(gs) data.frame(value = unlist(gs, use.names = FALSE), group = factor(rep(seq_along(gs), lengths(gs))))
tukey <- lapply(list(unname(plants), groups_unequal, groups_unequal[1:2]), function(gs) {
  h <- TukeyHSD(aov(value ~ group, as_frame(gs)))$group
  list(groups = lapply(gs, vec), pairs = lapply(rownames(h), function(n) vec(as.numeric(strsplit(n, "-")[[1]]) - 1)),
       difference = vec(h[, 1]), lower = vec(h[, 2]), upper = vec(h[, 3]), p = vec(h[, 4])) })

welch <- lapply(list(unname(plants), groups_unequal), function(gs) {
  w <- oneway.test(value ~ group, as_frame(gs)); e <- oneway.test(value ~ group, as_frame(gs), var.equal = TRUE)
  list(groups = lapply(gs, vec), welch = list(stat = val(w$statistic), df = vec(w$parameter), p = w$p.value),
       classic = list(stat = val(e$statistic), df = vec(e$parameter), p = e$p.value)) })

p_values <- list(c(0.01, 0.02, 0.03, 0.04, 0.05), c(0.0001, 0.5, 0.04, 0.04, 0.2, 0.011, 1), 0.03, c(0.6, 0.9))
adjust <- lapply(p_values, function(p) c(list(p = vec(p)), sapply(c("bonferroni", "holm", "hochberg", "BH", "BY"), function(m) vec(p.adjust(p, m)), simplify = FALSE)))

blocks <- list(matrix(c(5.40, 5.50, 5.55, 5.85, 5.70, 5.75, 5.20, 5.60, 5.50, 5.55, 5.50, 5.40, 5.90, 5.85, 5.70), 5, byrow = TRUE),
               matrix(c(1, 2, 3, 2, 3, 1, 1, 3, 2, 1, 2, 3), 4, byrow = TRUE))
friedman <- lapply(blocks, function(m) { r <- friedman.test(m); list(groups = lapply(seq_len(ncol(m)), function(i) vec(m[, i])), stat = val(r$statistic), df = val(r$parameter), p = r$p.value) })

power_r <- unlist(lapply(c("two-sided", "one-sided-greater", "one-sided-less"), function(s) lapply(list(c(30, 0.4, 0.05), c(4, 0.9, 0.01), c(200, 0.1, 0.1)), function(v) {
  r <- if (s == "one-sided-less") -v[2] else v[2]
  list(sides = kw(s), n = v[1], "effect-size" = r, alpha = v[3], power = pwr.r.test(v[1], r, v[3], alternative = sides[[s]])$power) })), recursive = FALSE)

d_ci <- lapply(list(list(sleep1, sleep2), list(plants$trt1, plants$trt2), list(noties_x, noties_y)), function(d) lapply(c(0.95, 0.9), function(l) {
  r <- cohens_d(d[[1]], d[[2]], ci = l); list(x = vec(d[[1]]), y = vec(d[[2]]), alpha = 1 - l, d = r$Cohens_d, ci = vec(c(r$CI_low, r$CI_high))) }))
eta_ci <- lapply(list(unname(plants), groups_unequal), function(gs) lapply(c(0.95, 0.9), function(l) {
  r <- eta_squared(aov(value ~ group, as_frame(gs)), ci = l, alternative = "two.sided"); list(groups = lapply(gs, vec), alpha = 1 - l, "eta-sq" = r$Eta2, ci = vec(c(r$CI_low, r$CI_high))) }))

out <- list(versions = list(R = paste(R.version$major, R.version$minor, sep = "."), effectsize = as.character(packageVersion("effectsize")), pwr = as.character(packageVersion("pwr"))),
            "ks-two-samples" = ks, "mann-whitney" = mann_whitney, wilcoxon = wilcoxon, fisher = fisher, mcnemar = mcnemar, shapiro = shapiro,
            correlation = correlation, tukey = tukey, anova = welch, adjust = adjust, friedman = friedman, "power-correlation" = power_r,
            "cohens-d-ci" = unlist(d_ci, recursive = FALSE), "anova-eta-sq-ci" = unlist(eta_ci, recursive = FALSE))
writeLines(paste0("{", paste0(":", names(out), " ", vapply(out, edn, ""), collapse = "\n "), "}"), "test/resources/stats/tests_r_reference.edn")
