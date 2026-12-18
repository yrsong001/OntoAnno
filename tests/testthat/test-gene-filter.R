test_that("default_gene_filter removes mitochondrial and ribosomal-protein genes only", {
  removed <- c("MT-CO1", "mt-Nd1", "RPL10A", "Rps27a", "RPL7L1", "RPS4X", "Rplp0", "RPSA", "Rpl41")
  kept <- c("Rps6ka1", "RPS6KB1", "Mrpl12", "MRPS5", "Actc1", "Rplp", "Mt1", "Rpl13a-ps1")
  expect_false(any(default_gene_filter(removed)))
  expect_true(all(default_gene_filter(kept)))
})

test_that("gene_filter is applied before the top genes are taken", {
  markers <- data.frame(
    cluster = c(rep("0", 5), rep("1", 3)),
    gene = c("mt-Co1", "Rpl10a", "Actc1", "Myh6", "Tnnt2", "Pecam1", "Rps27a", "Cdh5"),
    avg_log2FC = 2
  )
  out <- OntoAnno:::.normalize_marker_input(markers, topgenenumber = 2, gene_filter = default_gene_filter)
  expect_identical(unname(out$all_input), c("Actc1,Myh6", "Pecam1,Cdh5"))

  out_all <- OntoAnno:::.normalize_marker_input(markers, topgenenumber = 2, gene_filter = NULL)
  expect_identical(unname(out_all$all_input), c("mt-Co1,Rpl10a", "Pecam1,Rps27a"))

  allowed <- c("Myh6", "Cdh5")
  out_allow <- OntoAnno:::.normalize_marker_input(markers, topgenenumber = 2,
                                                  gene_filter = function(g) default_gene_filter(g) & g %in% allowed)
  expect_identical(unname(out_allow$all_input), c("Myh6", "Cdh5"))
})

test_that("gene_filter removes genes from list input without refilling", {
  out <- OntoAnno:::.normalize_marker_input(list(a = "mt-Co1, Actc1,Myh6", b = c("Rpl10a", "Rps27a")),
                                            topgenenumber = 1, gene_filter = default_gene_filter)
  expect_identical(out$all_input[["a"]], "Actc1,Myh6")
  expect_true(is.na(out$all_input[["b"]]))
  expect_identical(out$empty_clusters, "b")
})

test_that("a gene_filter that is not a valid function is refused", {
  markers <- data.frame(cluster = "0", gene = c("Actc1", "Myh6"), avg_log2FC = 2)
  expect_error(OntoAnno:::.normalize_marker_input(markers, 2, gene_filter = "^mt-"), "must be NULL or a function")
  expect_error(OntoAnno:::.normalize_marker_input(markers, 2, gene_filter = function(g) TRUE), "one TRUE or FALSE per gene")
  expect_error(OntoAnno:::.normalize_marker_input(markers, 2, gene_filter = function(g) c(TRUE, NA)), "no NA")
})

test_that("marker inheritance applies gene_filter to parent and subcluster genes", {
  fake <- methods::setClass("FakeSeuratGeneFilter", representation(meta.data = "data.frame"))
  obj <- fake(meta.data = data.frame(sub = c("s1", "s1"), parent = c(3, 3), row.names = c("c1", "c2")))
  parent_markers <- data.frame(cluster = 3, gene = c("mt-Co1", "Actc1", "Myh6"), avg_log2FC = 2)
  sub_markers <- data.frame(cluster = "s1", gene = c("Rpl10a", "Nppa", "Nppb"), avg_log2FC = 2)
  out <- OntoAnno:::combine_parent_subcluster_markers_internal(
    parent_markers, sub_markers, obj, "sub", "parent",
    topgenenumber = 1, parent_topgenenumber = 1, min_log2fc = NULL, max_genes = NULL,
    gene_filter = default_gene_filter
  )
  expect_identical(out[["s1"]], "Nppa,Actc1")
})

test_that("public entry points take gene_filter and no longer take exclude_genes or keep_genes", {
  fns <- list(OntoAnno::gptcelltype, OntoAnno::summarize_gptcelltype, OntoAnno::ontoanno,
              OntoAnno::annotate_subclusters, OntoAnno::prepare_marker_inheritance_strategy,
              OntoAnno::run_subcluster_annotation_workflow)
  for (f in fns) {
    expect_true("gene_filter" %in% names(formals(f)))
    expect_false(any(c("exclude_genes", "keep_genes") %in% names(formals(f))))
  }
})
