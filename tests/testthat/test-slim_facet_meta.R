key_cols <- c("facet", "subfacet", "facet.type", ".snp.id")


test_that("old 'wide' objects are upgraded and give identical results", {
  y <- calc_ho(stickSNPs, c("pop", "chr.pop"))
  
  # fake an object saved with the older layout
  old <- y
  old@facet.meta <- snpR:::.attach_snp_meta(old@facet.meta, old)
  old@stats <- snpR:::.attach_snp_meta(old@stats, old)
  expect_true(snpR:::.is_wide_layout(old))
  
  up <- snpR:::.upgrade_snpRdata(old)
  expect_false(snpR:::.is_wide_layout(up))
  expect_identical(up@facet.meta, y@facet.meta)
  expect_equal(as.data.frame(up@stats), as.data.frame(y@stats))
  expect_identical(snpR:::.upgrade_snpRdata(y), y) # no-op on slim objects
  
  # results from an old object are the same as from a new one
  expect_identical(get.snpR.stats(old, c("pop", "chr.pop")), get.snpR.stats(y, c("pop", "chr.pop")))
  old <- calc_pi(old, "pop")
  y <- calc_pi(y, "pop")
  expect_identical(get.snpR.stats(old, "pop"), get.snpR.stats(y, "pop"))
  expect_false(snpR:::.is_wide_layout(old))
})

test_that("facet.meta validity checks the key columns", {
  y <- calc_ho(stickSNPs, "pop")
  y@facet.meta$.snp.id <- NULL
  expect_true(grepl("Internal facet.meta is missing required columns", snpR:::.check.snpRdata(y)))
  
  y <- calc_ho(stickSNPs, "pop")
  y@facet.meta$.snp.id[1] <- max(y@snp.meta$.snp.id) + 1
  expect_true(grepl("Internal facet.meta contains unexpected .snp.ids", snpR:::.check.snpRdata(y)))
})

test_that("stats that still carry snp metadata are slimmed when merged", {
  y <- calc_ho(stickSNPs, "pop")
  wide_new <- data.table::as.data.table(get.snpR.stats(y, "pop"))[, c("facet", "subfacet", "chr", "position", ".snp.id", "ho")]
  colnames(wide_new)[6] <- "ho2"
  y <- snpR:::.merge.snpR.stats(y, wide_new)
  expect_equal(colnames(y@stats)[1:4], key_cols)
  expect_false(any(c("chr", "position") %in% colnames(y@stats)))
  expect_true("ho2" %in% colnames(y@stats))
})


test_that("pairwise.stats stores only key columns and joins snp metadata back", {
  y <- suppressWarnings(calc_pairwise_fst(stickSNPs, c("pop", "chr.pop")))
  expect_equal(colnames(y@pairwise.stats)[1:3], c("facet", "comparison", ".snp.id"))
  expect_false(any(c("chr", "position") %in% colnames(y@pairwise.stats)))
  expect_false(snpR:::.is_wide_layout(y))
  
  res <- get.snpR.stats(y, c("pop", "chr.pop"), "fst")$pairwise
  expect_equal(colnames(res)[1:5], c("facet", "comparison", "chr", "position", ".snp.id"))
  expect_equal(nrow(res), nrow(y@pairwise.stats))
  ref <- snp.meta(y)[match(res$.snp.id, snp.meta(y)$.snp.id),]
  expect_identical(res$chr, ref$chr)
  expect_identical(res$position, ref$position)
})

test_that("old 'wide' pairwise.stats are upgraded and give identical results", {
  y <- suppressWarnings(calc_pairwise_fst(stickSNPs, "pop"))
  
  old <- y
  old@pairwise.stats <- snpR:::.attach_snp_meta(old@pairwise.stats, old)
  expect_true(snpR:::.is_wide_layout(old))
  expect_equal(colnames(old@pairwise.stats)[1:5], c("facet", "comparison", "chr", "position", ".snp.id"))
  
  up <- snpR:::.upgrade_snpRdata(old)
  expect_false(snpR:::.is_wide_layout(up))
  expect_identical(up@pairwise.stats, y@pairwise.stats)
  expect_identical(snpR:::.upgrade_snpRdata(y), y)
  
  expect_identical(get.snpR.stats(old, "pop", "fst"), get.snpR.stats(y, "pop", "fst"))
  
  # new calculations on an old object work and leave a slim object
  old <- suppressWarnings(calc_pairwise_fst(old, "pop.fam"))
  y <- suppressWarnings(calc_pairwise_fst(y, "pop.fam"))
  expect_false(snpR:::.is_wide_layout(old))
  expect_identical(get.snpR.stats(old, c("pop", "pop.fam"), "fst"), get.snpR.stats(y, c("pop", "pop.fam"), "fst"))
})


test_that("pairwise.stats validity checks the key columns", {
  y <- suppressWarnings(calc_pairwise_fst(stickSNPs, "pop"))
  y@pairwise.stats <- y@pairwise.stats[, -".snp.id"]
  expect_true(grepl("stored pairwise statistics are missing required columns", snpR:::.check.snpRdata(y)))
})

