counts <- matrix(c(0, 0, 0, 0, 10, 20, 30, 40, 5, 5, 5, 5), nrow = 3, byrow = TRUE,
                 dimnames = list(c("zero", "varies", "flat"), c("s1", "s2", "s3", "s4")))

test_that("metadata is matched on sample name, not row order", {
  meta <- data.frame(id = c("s4", "s2", "s1", "s3"), group = c("d", "b", "a", "c"))
  expect_equal(align_samples(meta, counts)$group, c("a", "b", "c", "d"))
  expect_error(align_samples(meta[1:2, ], counts), "No metadata")
})

test_that("Excel's byte-order mark does not leak into the first column name", {
  f <- tempfile(fileext = ".csv")
  writeBin(c(as.raw(c(0xEF, 0xBB, 0xBF)), charToRaw("Sample title,PMI\nC_1,2\n")), f)
  expect_equal(names(read_table(f)), c("Sample title", "PMI"))
})

test_that("the non-zero filter is a percentage of samples", {
  s <- gene_stats(counts)
  expect_equal(passes_filter(s, 0, 50), c(FALSE, TRUE, TRUE))
  expect_equal(passes_filter(s, 90, 0), c(FALSE, TRUE, FALSE))
})

test_that("DE status handles missing p-values and direction", {
  de <- data.frame(log2FoldChange = c(2, -2, 3, 0.1), padj = c(0.001, 0.001, NA, 0.001))
  expect_equal(as.character(de_status(de, 0.05, 1)),
               c("Higher in HD", "Lower in HD", "Not significant", "Not significant"))
})
