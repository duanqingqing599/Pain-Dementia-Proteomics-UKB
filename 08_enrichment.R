# ============================================================
# Functional enrichment and STRING analysis
# ============================================================

library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)

annotation <- read.csv(
  file.path(input_dir, "protein_annotation.csv"),
  colClasses = "character",
  check.names = FALSE
)

stopifnot(
  all(
    c(
      "protein",
      "SYMBOL",
      "ENTREZID",
      "STRING_ID"
    ) %in% names(annotation)
  )
)

# Retain the mapping corresponding to the assayed panel.

panel_map <- annotation[
  annotation$protein %in% colnames(Z),
]

get_entrez <- function(proteins) {

  ids <- panel_map$ENTREZID[
    panel_map$protein %in% proteins
  ]

  unique(ids[!is.na(ids) & nzchar(ids)])
}

background <- get_entrez(colnames(Z))

run_enrichment <- function(proteins, label) {

  genes <- get_entrez(proteins)

  stopifnot(
    length(genes) > 0,
    all(genes %in% background)
  )

  results <- list()

  for (ontology in c("BP", "CC", "MF")) {

    fit <- enrichGO(
      gene = genes,
      universe = background,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = ontology,
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      readable = TRUE
    )

    if (!is.null(fit)) {

      a <- as.data.frame(fit)

      if (nrow(a)) {
        a$category <- paste0("GO_", ontology)
        results[[ontology]] <- a
      }
    }
  }

  kk <- enrichKEGG(
    gene = genes,
    universe = background,
    organism = "hsa",
    keyType = "ncbi-geneid",
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1
  )

  if (!is.null(kk)) {

    kk <- setReadable(
      kk,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID"
    )

    a <- as.data.frame(kk)

    if (nrow(a)) {
      a$category <- "KEGG"
      results[["KEGG"]] <- a
    }
  }

  if (!length(results)) {
    stop("No enrichment result returned.")
  }

  common_columns <- Reduce(
    intersect,
    lapply(results, names)
  )

  out <- do.call(
    rbind,
    lapply(results, function(x) {
      x[, common_columns, drop = FALSE]
    })
  )

  stopifnot(
    all(c(
      "ID",
      "Description",
      "GeneRatio",
      "BgRatio",
      "pvalue",
      "p.adjust",
      "category"
    ) %in% names(out))
  )

  ratio_numeric <- function(x) {

    vapply(
      strsplit(as.character(x), "/"),
      function(a) {
        as.numeric(a[1]) / as.numeric(a[2])
      },
      numeric(1)
    )
  }

  out$FoldEnrichment <-
    ratio_numeric(out$GeneRatio) /
    ratio_numeric(out$BgRatio)

  out$significant <- out$p.adjust < 0.05

  out$minus_log10_FDR <- -log10(
    pmax(out$p.adjust, .Machine$double.xmin)
  )

  out <- out[
    order(
      out$category,
      out$p.adjust,
      out$pvalue,
      out$ID
    ),
  ]

  top5 <- do.call(
    rbind,
    lapply(
      split(out, out$category),
      function(x) head(x, 5)
    )
  )

  save_table(
    out,
    paste0(label, "_all_terms.csv")
  )

  save_table(
    top5,
    paste0(label, "_top5.csv")
  )

  save_table(
    subset(out, significant),
    paste0(label, "_significant.csv")
  )

  save_table(
    data.frame(
      input_proteins = length(proteins),
      mapped_genes = length(genes),
      panel_proteins = ncol(Z),
      mapped_background = length(background)
    ),
    paste0(label, "_mapping_summary.csv")
  )

  invisible(out)
}

candidate_enrichment <- run_enrichment(
  candidate_proteins,
  "candidate_proteins"
)

mediator_enrichment <- run_enrichment(
  significant_mediators$protein,
  "significant_mediators"
)

# ------------------------------------------------------------
# STRING version 12.5
# Submit protein identifiers only.
# No participant-level information is transmitted.
# ------------------------------------------------------------

string_map <- panel_map[
  panel_map$protein %in%
    significant_mediators$protein,
  c("protein", "STRING_ID")
]

string_map <- unique(string_map)

if (
  anyNA(string_map$STRING_ID) ||
  any(!nzchar(string_map$STRING_ID)) ||
  anyDuplicated(string_map$protein) ||
  anyDuplicated(string_map$STRING_ID) ||
  !setequal(
    string_map$protein,
    significant_mediators$protein
  )
) {
  stop("Review STRING identifier mappings.")
}

run_string <- function(ids) {

  library(httr)

  base_url <- paste0(
    "https://version-12-5.string-db.org",
    "/api/tsv/"
  )

  request <- function(method) {

    ans <- POST(
      paste0(base_url, method),
      body = list(
        identifiers = paste(ids, collapse = "\r"),
        species = 9606,
        required_score = cfg$string_score,
        network_type = "functional",
        caller_identity = "pain_dementia_proteomics"
      ),
      encode = "form",
      timeout(120)
    )

    stop_for_status(ans)

    read.delim(
      text = content(
        ans,
        as = "text",
        encoding = "UTF-8"
      ),
      check.names = FALSE
    )
  }

  edges <- request("network")

  Sys.sleep(1)

  stats <- request("ppi_enrichment")

  stopifnot(
    all(edges$stringId_A %in% ids),
    all(edges$stringId_B %in% ids)
  )

  save_table(edges, "STRING_network_edges.csv")

  save_table(
    stats,
    "Supplementary_Table20.csv"
  )

  invisible(list(edges = edges, statistics = stats))
}

# Execute only in an environment permitting submission
# of the approved protein list to STRING.

if (identical(Sys.getenv("RUN_STRING"), "yes")) {

  string_results <- run_string(
    string_map$STRING_ID
  )
}
