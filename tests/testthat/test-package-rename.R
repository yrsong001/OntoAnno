test_that("OntoAnno exports the canonical annotation entry point", {
  expect_identical(unname(getNamespaceName(asNamespace("OntoAnno"))), "OntoAnno")
  expect_true(is.function(OntoAnno::ontoanno))
  expect_identical(
    OntoAnno::ontoanno(
      seurat_obj = NULL,
      resolutions = numeric(0),
      cl = NULL,
      graph = NULL
    ),
    list()
  )
})

test_that("removed functions are no longer exported", {
  removed <- c("gptanno", "gptanno_sub", "gptcelltype_sub", "summarize_gptcelltype_sub", "anno_subcluster",
               "anno_subcluster_ontology", "anno_subcluster_inherit", "summarize_annotation_scores_subclusters",
               "assign_best_subcluster_annotations", "assign_inherited_subcluster_annotations")
  expect_false(any(removed %in% getNamespaceExports("OntoAnno")))
})
