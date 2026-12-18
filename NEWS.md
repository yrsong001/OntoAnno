# OntoAnno 3.1.0

* New provider `"gemini_cli"`: Gemini models through the Gemini CLI in headless mode, using the CLI's own login
  instead of an API key. Claude, OpenAI and Gemini can now each be used through their API (`"anthropic"`, `"openai"`,
  `"gemini"`) or through their command-line tool (`"claude_cli"`, `"codex_cli"`, `"gemini_cli"`).
* `"codex_cli"` now stops with the CLI's error output when a run fails, instead of reporting only that it returned no
  output.
* README: how to use the command-line providers.

# OntoAnno 3.0.0

* Removed `gptanno()`, deprecated in 2.0.0: use `ontoanno()`.
* Removed the deprecated subcluster functions `anno_subcluster()`, `anno_subcluster_ontology()`,
  `anno_subcluster_inherit()`, `gptanno_sub()`, `gptcelltype_sub()`, `summarize_gptcelltype_sub()`,
  `summarize_annotation_scores_subclusters()`, `assign_best_subcluster_annotations()` and
  `assign_inherited_subcluster_annotations()`: use `run_subcluster_annotation_workflow()` and
  `assign_subcluster_annotations_to_full()`.
* The `openai` package is no longer a dependency; only `gptcelltype_sub()` used it. The OpenAI provider
  (`provider = "openai"`) is unchanged: it goes through ellmer.

# OntoAnno 2.1.0

* New argument `gene_filter` decides which marker genes may be sent to the LLM. It is a function of gene names that
  returns TRUE for each gene that may be sent, or NULL to send every gene. It is applied before the top genes are
  taken, so each list is refilled from genes that pass, and it is accepted by `gptcelltype()`,
  `summarize_gptcelltype()`, `ontoanno()`, `annotate_subclusters()`, `prepare_marker_inheritance_strategy()` and
  `run_subcluster_annotation_workflow()`.
* New `default_gene_filter()`, the default `gene_filter`: removes mitochondrial genes and ribosomal-protein genes.
  Annotations can therefore differ from 2.0.0 for the same input; `gene_filter = NULL` restores the 2.0.0 behaviour.
* To restrict the genes to a list, for example protein-coding genes:
  `gene_filter = function(g) default_gene_filter(g) & g %in% protein_coding_genes`.
