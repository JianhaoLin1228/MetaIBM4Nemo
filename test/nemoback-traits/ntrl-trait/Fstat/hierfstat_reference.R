# hierfstat_reference.R -- hierfstat values for every dataset <name>.csv of a directory -> <name>.hier.json
# usage: Rscript hierfstat_reference.R <data dir> [R library holding hierfstat + jsonlite]
# called by test_ntrl_fstat_equivalence.py; a dataset = <name>.csv (pop, one 6-digit genotype column per locus: allele a -> a + 101)
#                                                      + <name>.json (ntrl_all, groupings = list of [name, patch index of each habitat])
# every value comes from a hierfstat function: getal, basic.stats (pop.freq, Ho, Hs, perloc, overall), nb.alleles, wc, varcomp.glob
# hierfstat quirks met here: one locus -> run on the locus and a copy of it; pop.freq tables carry no allele names (rows = the alleles present
# at the locus, ascending, named here from getal); nb.alleles needs >= 2 pops; wc stops on a locus with one allele -> wc on the polymorphic loci
args <- commandArgs(TRUE)
if (length(args) >= 2 && nzchar(args[2])) .libPaths(c(args[2], .libPaths()))
suppressMessages({library(hierfstat); library(jsonlite)})
safe <- function(expr) tryCatch(expr, error = function(e) list(error = conditionMessage(e)))

one_dataset <- function(d, meta) {
  L <- ncol(d) - 1; H <- length(unique(d$pop)); K <- meta$ntrl_all
  dd <- if (L == 1) data.frame(d, l0_copy = d[, 2]) else d                 # one locus: the locus and a copy of it
  ga <- getal(dd)                                                          # one row per allele copy: pop, individual, loci
  present <- lapply(1:L, function(l) sort(unique(ga[, 2 + l])))           # alleles present at each locus (codes a + 101)
  b <- safe(basic.stats(dd, digits = 15))
  pooled <- if (is.null(b$error)) sapply(1:L, function(l) nrow(b$pop.freq[[l]])) else NULL   # rows of pop.freq: alleles present, all pops together
  res <- list(L = L, H = H, version = as.character(packageVersion("hierfstat")))

  # ---- basic.stats: Nei & Chesser (1983) -- per pop Ho / Hs, per locus Ho / Hs / Ht, overall; pop.freq -> frequencies (H, L, K)
  res$basic <- safe({
    if (!is.null(b$error)) stop(b$error)
    freq <- array(0, dim = c(H, L, K))                                     # pop, locus, allele
    for (l in 1:L) {
      if (nrow(b$pop.freq[[l]]) != length(present[[l]])) stop("pop.freq rows != alleles present")
      freq[, l, present[[l]] - 100] <- t(b$pop.freq[[l]])
    }
    list(overall = as.list(b$overall), Ho_pop = unname(as.matrix(b$Ho))[1:L, , drop = FALSE], Hs_pop = unname(as.matrix(b$Hs))[1:L, , drop = FALSE],
         perloc_Ho = unname(b$perloc$Ho)[1:L], perloc_Hs = unname(b$perloc$Hs)[1:L], perloc_Ht = unname(b$perloc$Ht)[1:L],
         freq = as.vector(aperm(freq, c(3, 2, 1))))                         # flattened with the allele index fastest (= numpy C order of (H, L, K))
  })
  # ---- allele numbers: nb.alleles per pop (one pop: the pooled count), pooled = rows of pop.freq
  res$alleles <- safe({
    if (is.null(pooled)) stop(b$error)
    hab <- if (H >= 2) unname(as.matrix(nb.alleles(dd)))[1:L, , drop = FALSE] else matrix(pooled, ncol = 1)
    list(hab = hab, pooled = pooled)
  })
  # ---- wc: Weir & Cockerham (1984) on the polymorphic loci (a locus with one allele has a = b = c = 0)
  res$wc <- safe({
    poly <- which(sapply(present, length) > 1)
    if (length(poly) == 0) stop("no polymorphic locus")
    dw <- d[, c(1, 1 + poly), drop = FALSE]
    if (length(poly) == 1) dw <- data.frame(dw, poly_copy = dw[, 2])
    w <- suppressWarnings(wc(dw))
    s <- as.matrix(w$sigma.loc)[seq_along(poly), , drop = FALSE]
    list(loci = poly, FST = w$FST, FIS = w$FIS, siga = unname(s[, "lsiga"]), sigb = unname(s[, "lsigb"]), sigw = unname(s[, "lsigw"]))
  })
  # ---- each habitat -> patch grouping: varcomp.glob (Yang 1998) and allele numbers per patch
  res$hier <- list()
  for (g in meta$groupings) {
    patch_of_hab <- unlist(g[[2]]); patch <- patch_of_hab[d$pop]
    vc <- safe({
      v <- suppressWarnings(varcomp.glob(levels = data.frame(patch = patch, hab = d$pop), loci = dd[, -1]))
      list(overall = unname(v$overall), F = unname(v$F))
    })
    pa <- safe({
      if (is.null(pooled)) stop(b$error)
      if (length(unique(patch)) == 1) matrix(pooled, ncol = 1)
      else { byp <- dd; byp$pop <- patch + 1; unname(as.matrix(nb.alleles(byp)))[1:L, , drop = FALSE] }
    })
    res$hier[[g[[1]]]] <- list(patch_of_hab = patch_of_hab, varcomp = vc, patch_alleles = pa)
  }
  res
}

for (csv in list.files(args[1], pattern = "\\.csv$", full.names = TRUE)) {
  out <- sub("\\.csv$", ".hier.json", csv)
  if (file.exists(out)) next
  meta <- fromJSON(sub("\\.csv$", ".json", csv), simplifyVector = FALSE)
  res <- safe(one_dataset(read.csv(csv), meta))                            # a dataset hierfstat cannot read does not stop the others
  write(toJSON(res, auto_unbox = TRUE, digits = NA, na = "string", matrix = "rowmajor"), out)
}
