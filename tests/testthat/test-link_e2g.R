skip_if_not_installed("EnsDb.Hsapiens.v75")
suppressPackageStartupMessages(library(EnsDb.Hsapiens.v75))
data(SLE_gwas_sub)

# GRCh37 locus around IRF5 with rs4728142 as index SNP
loc0 <- suppressMessages(locus(SLE_gwas_sub, gene = "IRF5", flank = 1e5,
                                ens_db = "EnsDb.Hsapiens.v75",
                                index_snp = "rs4728142"))
pos37 <- loc0$data$pos[loc0$data$rsid == "rs4728142"]
pos38 <- pos37 + 400000  # stands in for the GRCh38 position

# IRF5 ENSG00000128604 and TNPO3 ENSG00000064419 are in v75; ENSG99 is not
e2g_row <- function(gene, id, bio, score, start = pos38 - 500, end = pos38 + 500) {
  list(start = start, end = end, score = score, biosampleName = bio,
       datasourceId = "E2G", distanceToTss = 1000,
       target = list(id = id, approvedSymbol = gene))
}
rows <- list(
  e2g_row("IRF5", "ENSG00000128604", "spleen", 0.9),
  e2g_row("IRF5", "ENSG00000128604", "liver", 0.95, start = pos38 - 800),
  e2g_row("TNPO3", "ENSG00000064419", "spleen", 0.6),
  e2g_row("GONE", "ENSG99", "spleen", 0.7))

# pages of 2 rows, like the API's page index and size
fake_graphql <- function(query, variables = list()) {
  k <- variables$i * 2 + 1:2
  k <- k[k <= length(rows)]
  list(variant = list(position = pos38,
                      enhancerToGenes = list(count = length(rows), rows = rows[k])))
}

le <- function(loc = loc0, graphql = fake_graphql, vid = "7_1_A_G") {
  local_mocked_bindings(mem_ot_graphql = graphql, ot_variant_id = function(...) vid)
  suppressMessages(link_e2g(loc))
}

test_that("link_e2g() collects every page of links", {
  e <- le()$OTe2g
  expect_equal(nrow(e), 4)
  expect_setequal(e$biosample, c("spleen", "liver"))
})

test_that("link_e2g() places enhancers relative to the index SNP in the data", {
  e <- le()$OTe2g
  expect_equal(e$start[1], pos37 - 500)
  expect_equal(e$end[2], pos37 + 500)
  expect_equal(e$start[2], pos37 - 800)
  expect_equal(unique(e$snp_pos), pos37)
})

test_that("link_e2g() takes TSSs from the locus' Ensembl database", {
  e <- le()$OTe2g
  g <- genes(EnsDb.Hsapiens.v75, filter = GeneIdFilter("ENSG00000128604"))
  tss <- if (as.character(BiocGenerics::strand(g)) == "+") start(g) else end(g)
  expect_equal(e$tss[e$gene == "IRF5"][1], tss)
  expect_true(is.na(e$tss[e$gene == "GONE"]))
})

test_that("link_e2g() leaves the locus unchanged if the SNP is not in Open Targets", {
  loc <- le(vid = NULL)
  expect_null(loc$OTe2g)
})

test_that("link_e2g() gives no rows when no enhancer overlaps the SNP", {
  none <- function(query, variables) {
    list(variant = list(position = pos38,
                        enhancerToGenes = list(count = 0, rows = list())))
  }
  e <- le(graphql = none)$OTe2g
  expect_equal(nrow(e), 0)
  expect_equal(attr(e, "snp_pos"), pos37)
})

test_that("link_e2g() needs an rsID index SNP", {
  loc <- loc0
  loc$index_snp <- "7:128577994"
  expect_error(link_e2g(loc), "rsID")
})

test_that("e2g_genes() keeps the best biosample per gene and counts biosamples", {
  b <- e2g_genes(le()$OTe2g)
  irf5 <- b[b$gene == "IRF5", ]
  expect_equal(nrow(b), 3)
  expect_equal(irf5$score, 0.95)
  expect_equal(irf5$biosample, "liver")
  expect_equal(irf5$n_bio, 2L)
})

arcs <- function(p) {
  b <- plotly::plotly_build(p)$x$data
  Filter(function(d) "e2g" %in% unlist(d$meta), b)
}

test_that("e2g_plotly() draws one arc per gene with a known TSS", {
  p <- e2g_plotly(le())
  expect_length(arcs(p), 2)
  expect_setequal(attr(p, "eqtl_genes"), c("IRF5", "TNPO3"))
})

test_that("e2g_plotly() uses only the selected biosamples", {
  loc <- le()
  p <- e2g_plotly(loc, biosample_filter = "liver")
  expect_length(arcs(p), 1)
  expect_equal(attr(p, "eqtl_genes"), "IRF5")
  # IRF5's best score within spleen is 0.9, not liver's 0.95
  p <- e2g_plotly(loc, biosample_filter = "spleen")
  irf5 <- Filter(function(d) grepl("<b>IRF5</b>", d$text[1]), arcs(p))
  expect_match(irf5[[1]]$text[1], "0\\.9 \\(spleen\\)")
})

test_that("e2g_plotly() explains an empty track", {
  ann <- function(p) {
    d <- plotly::plotly_build(p)$x$data
    paste(unlist(lapply(d, function(x) if (identical(x$mode, "text")) x$text)), collapse = " ")
  }
  expect_match(ann(e2g_plotly(le(), biosample_filter = character(0))),
               "selected biosamples")
  none <- function(query, variables) {
    list(variant = list(position = pos38,
                        enhancerToGenes = list(count = 0, rows = list())))
  }
  expect_match(ann(e2g_plotly(le(graphql = none))), "not in an enhancer")
})

test_that("e2g_col() darkens with score", {
  lum <- function(x) colSums(grDevices::col2rgb(x))
  expect_true(all(diff(lum(e2g_col(c(0.5, 0.75, 1)))) < 0))
  expect_equal(e2g_col(0.2), e2g_col(0.5))
})

test_that("locus_plotly() adds the enhancer track and hover hook", {
  p <- locus_plotly(le())
  expect_length(arcs(p), 2)
  expect_length(p$jsHooks$render, 1)
  expect_null(locus_plotly(loc0)$jsHooks$render)
})

test_that("e2g_plotly() keeps its text out of layout annotations", {
  expect_null(plotly::plotly_build(e2g_plotly(le()))$x$layout$annotations)
})

# --- marking significant SNPs that sit in enhancers ---

# stands in for batched Open Targets queries: aliased searches (s0, s1, ...)
# resolve rsIDs; aliased variant queries return link counts (c0, ...) or link
# rows (r0, ...). rsIDs ending in 1 have links: rs1001, rs1021, ... in liver
# (0.9, gene G1) and brain (0.55, G2); rs1011, rs1031, ... in brain only.
# rs..7 searches return only a prefix match.
batches <- new.env()
fake_links <- function(vid) {
  num <- as.integer(sub("7_([0-9]+)_A_G", "\\1", vid))
  if (num %% 10 != 1) return(list())
  brain <- list(biosampleName = "brain", score = 0.55,
                target = list(approvedSymbol = "G2"))
  liver <- list(biosampleName = "liver", score = 0.9,
                target = list(approvedSymbol = "G1"))
  if ((num %/% 10) %% 2 == 0) list(liver, brain) else list(brain)
}
fake_batch <- function(query, variables = list()) {
  batches$n <- c(batches$n, length(gregexpr("[scr][0-9]+:", query)[[1]]))
  batches$kind <- c(batches$kind, substr(sub("^\\{ ", "", query), 1, 1))
  out <- list()
  m <- regmatches(query, gregexpr('s([0-9]+): search\\(queryString: "(rs[0-9]+)"', query))[[1]]
  for (x in m) {
    a <- sub(":.*", "", x)
    rs <- sub('.*"(rs[0-9]+)"', "\\1", x)
    hit_rs <- if (grepl("7$", rs)) paste0(rs, "0") else rs
    out[[a]] <- list(hits = list(list(id = paste0("7_", sub("rs", "", hit_rs), "_A_G"),
                                      object = list(rsIds = list(hit_rs), chromosome = "7"))))
  }
  m <- regmatches(query, gregexpr('([cr][0-9]+): variant\\(variantId: "([0-9A-Z_]+)"', query))[[1]]
  for (x in m) {
    a <- sub(":.*", "", x)
    rows <- fake_links(sub('.*"([0-9A-Z_]+)"', "\\1", x))
    out[[a]] <- list(enhancerToGenes = if (substr(a, 1, 1) == "c") {
      list(count = length(rows))
    } else list(count = length(rows), rows = rows))
  }
  out
}

sig_loc <- function(n = 120, n_ns = 30) {
  loc <- loc0
  d <- data.frame(chrom = "7", pos = 128500000 + seq_len(n + n_ns) * 100,
                  rsid = paste0("rs", 1000 + seq_len(n + n_ns)),
                  p = c(10^-(20 + seq_len(n) / 10), rep(0.5, n_ns)))
  d$logP <- -log10(d$p)
  loc$data <- d
  loc
}

ls_snps <- function(loc, ...) {
  batches$n <- batches$kind <- NULL
  local_mocked_bindings(ot_graphql = fake_batch)
  e2g_snps_cache_clear()
  suppressMessages(link_e2g_snps(loc, ...))
}

test_that("link_e2g_snps() checks significant rsIDs in batches, then fetches links of hits", {
  loc <- ls_snps(sig_loc())
  # 120 searches, 108 counts (rs..7 are unresolved), then links for 12 hits
  expect_equal(batches$kind, c("s", "s", "s", "c", "c", "c", "r", "r"))
  expect_equal(batches$n, c(50, 50, 20, 50, 50, 8, 10, 2))
  s <- loc$e2g_snps
  expect_setequal(unique(s$rsid), paste0("rs", seq(1001, 1111, 10)))
  expect_equal(nrow(s), 18)
  expect_equal(s$pos, loc$data$pos[match(s$rsid, loc$data$rsid)])
  expect_setequal(s$biosample, c("liver", "brain"))
})

test_that("link_e2g_snps() reuses earlier answers", {
  loc <- sig_loc()
  batches$n <- NULL
  local_mocked_bindings(ot_graphql = fake_batch)
  e2g_snps_cache_clear()
  suppressMessages(link_e2g_snps(loc))
  batches$n <- NULL
  suppressMessages(link_e2g_snps(loc))
  expect_null(batches$n)
})

test_that("link_e2g_snps() ignores non-significant SNPs and caps the number checked", {
  loc <- ls_snps(sig_loc(), max_snps = 40)
  expect_equal(sum(batches$n[batches$kind != "r"]), 40 + 36)
  expect_equal(attr(loc$e2g_snps, "n_sig"), 120)
  expect_equal(attr(loc$e2g_snps, "n_checked"), 40)
  # the 40 most significant are rs1081 to rs1120
  expect_true(all(as.integer(sub("rs", "", loc$e2g_snps$rsid)) > 1080))
})

test_that("link_e2g_snps() gives no rows when nothing is significant", {
  loc <- ls_snps(sig_loc(n = 0))
  expect_equal(nrow(loc$e2g_snps), 0)
  expect_null(batches$n)
})

ring <- function(p) {
  Filter(function(x) grepl("in E2G enhancer", x$name %||% ""),
         plotly::plotly_build(p)$x$data)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

test_that("e2g_mark_snps() rings the SNPs in enhancers, keyed by rsID", {
  loc <- ls_snps(sig_loc())
  r <- ring(e2g_mark_snps(scatter_plotly(loc), loc))
  expect_length(r, 1)
  expect_setequal(as.character(unlist(r[[1]]$key)), paste0("rs", seq(1001, 1111, 10)))
  expect_equal(r[[1]]$marker$symbol, "circle-open")
})

test_that("e2g_mark_snps() follows the biosample filter and score threshold", {
  loc <- ls_snps(sig_loc())
  liver <- paste0("rs", seq(1001, 1111, 20))
  keys <- function(...) {
    sort(as.character(unlist(ring(e2g_mark_snps(scatter_plotly(loc), loc, ...))[[1]]$key)))
  }
  expect_equal(keys(biosample_filter = "liver"), sort(liver))
  expect_equal(keys(min_score = 0.6), sort(liver))
  expect_length(keys(biosample_filter = "brain"), 12)
  expect_length(ring(e2g_mark_snps(scatter_plotly(loc), loc,
                                   biosample_filter = "brain", min_score = 0.6)), 0)
})

test_that("e2g_plotly() drops links below the score threshold", {
  p <- e2g_plotly(le(), min_score = 0.8)
  expect_length(arcs(p), 1)
  expect_equal(attr(p, "eqtl_genes"), "IRF5")
})

test_that("locus_plotly() rings enhancer SNPs only when they have been checked", {
  loc <- ls_snps(sig_loc())
  expect_length(ring(locus_plotly(loc)), 1)
  expect_length(ring(locus_plotly(loc, e2g_min_score = 0.95)), 0)
  expect_length(ring(locus_plotly(sig_loc())), 0)
})

# --- static plots ---

test_that("e2g_plot() draws the linked genes and returns them with colours", {
  loc <- le()
  pdf(NULL)
  on.exit(dev.off())
  g <- e2g_plot(loc)
  expect_setequal(g$gene, c("IRF5", "TNPO3"))
  expect_equal(g$col, e2g_col(g$score))
  expect_equal(e2g_plot(loc, biosample_filter = "liver")$gene, "IRF5")
  expect_equal(e2g_plot(loc, min_score = 0.8)$gene, "IRF5")
  expect_equal(nrow(e2g_plot(loc, biosample_filter = "kidney")), 0)
  expect_equal(nrow(e2g_plot(loc0)), 0)
})

test_that("e2g_rings() rings the enhancer SNPs that pass the filters", {
  loc <- ls_snps(sig_loc())
  pdf(NULL)
  on.exit(dev.off())
  scatter_plot(loc)
  expect_length(e2g_rings(loc), 12)
  expect_setequal(e2g_rings(loc, biosample_filter = "liver"),
                  paste0("rs", seq(1001, 1111, 20)))
  expect_length(e2g_rings(loc, min_score = 0.95), 0)
  expect_null(e2g_rings(sig_loc()))
})

# --- figure code ---

fig_state <- function(...) {
  s <- list(call. = quote(zoom(data = alz, ens_db = "EnsDb.Hsapiens.v86")),
            man2 = FALSE, ens_db = "EnsDb.Hsapiens.v86", recomb_on = FALSE,
            gwas_catalog = NULL, catalog_on = FALSE,
            chrom = "CHR", pos = "BP", p = "P", labs = "rsID",
            chr = "8", xrange = c(27350000, 28120000),
            link_type = "Enhancers", link_snp = "rs867230",
            link_snp_in_view = TRUE, ld_token = "", ld_pop = "CEU",
            pcutoff = 5e-08, eqtl_gene = NULL, beta = NULL,
            select_gene = NULL, biotype = NULL, maxrows = 8, r2_min = 0,
            e2g_found = TRUE, e2g_biosample_filter = NULL, e2g_min_score = 0)
  utils::modifyList(s, list(...))
}

test_that("figure_code() reproduces the enhancer track and rings", {
  code <- figure_code(fig_state())
  expect_match(code, 'index_snp = "rs867230"')
  expect_match(code, "loc <- link_e2g(loc)", fixed = TRUE)
  expect_match(code, "loc <- link_e2g_snps(loc)", fixed = TRUE)
  expect_match(code, "oldpar <- set_layers(2)", fixed = TRUE)
  expect_match(code, "e2g_rings(loc)", fixed = TRUE)
  expect_match(code, "e2g <- e2g_plot(loc)", fixed = TRUE)
  expect_match(code, "highlight = e2g$gene", fixed = TRUE)
  expect_silent(parse(text = code))
})

test_that("figure_code() passes the enhancer filters", {
  code <- figure_code(fig_state(e2g_biosample_filter = c("liver", "spleen"),
                                e2g_min_score = 0.7))
  expect_match(code, 'e2g_rings(loc, biosample_filter = c("liver", "spleen"),', fixed = TRUE)
  expect_match(code, "min_score = 0.7", fixed = TRUE)
  expect_match(code, 'e2g <- e2g_plot(loc, biosample_filter = c("liver", "spleen"),', fixed = TRUE)
})

test_that("figure_code() rings SNPs without arcs when the pinned SNP is out of view", {
  code <- figure_code(fig_state(link_snp_in_view = FALSE))
  expect_no_match(code, "link_e2g(loc)", fixed = TRUE)
  expect_no_match(code, "e2g_plot", fixed = TRUE)
  expect_match(code, "loc <- link_e2g_snps(loc)", fixed = TRUE)
  expect_match(code, "e2g_rings(loc)", fixed = TRUE)
  expect_match(code, "set_layers(1)", fixed = TRUE)
})

test_that("figure_code() notes when the SNP is not in Open Targets", {
  code <- figure_code(fig_state(e2g_found = FALSE))
  expect_no_match(code, "link_e2g(loc)", fixed = TRUE)
  expect_match(code, "no Open Targets enhancer data")
})

# --- review fixes ---

test_that("rings without arcs don't stand in for enhancer links", {
  loc <- ls_snps(sig_loc())
  expect_null(loc[["OTe2g"]])
  expect_null(loc$OTe2g)
  p <- locus_plotly(loc)
  expect_no_match(plotly::plotly_json(p, FALSE), "Enhancer links", fixed = TRUE)
  expect_length(ring(p), 1)
})

test_that("link_e2g() stops for a GRCh37 index SNP missing from the data", {
  loc <- loc0
  loc$data <- loc$data[loc$data$rsid != "rs4728142", ]
  expect_error(le(loc), "not in the locus data")
  loc$genome <- "GRCh38"
  expect_equal(attr(le(loc)$OTe2g, "snp_pos"), pos38)
})

test_that("e2g_plot() returns only genes in the gene track data", {
  loc <- le()
  loc$TX <- loc$TX[loc$TX$gene_name != "TNPO3", ]
  pdf(NULL)
  on.exit(dev.off())
  expect_equal(e2g_plot(loc)$gene, "IRF5")
})

test_that("figure_code() keeps highlighted genes to the biotypes shown", {
  code <- figure_code(fig_state(biotype = "protein_coding"))
  expect_match(code, paste0('e2g <- e2g[e2g$gene %in% loc$TX$gene_name[',
                            'loc$TX$gene_biotype %in% "protein_coding"], ]'),
               fixed = TRUE)
  expect_silent(parse(text = code))
})

test_that("enhancer links with a missing score or gene are skipped", {
  rows2 <- rows
  rows2[[1]]$score <- NULL
  g <- function(query, variables = list()) {
    list(variant = list(position = pos38, enhancerToGenes = list(
      count = length(rows2), rows = rows2[variables$i * 2 + 1:2][!sapply(
        rows2[variables$i * 2 + 1:2], is.null)])))
  }
  loc <- le(graphql = g)
  expect_true(anyNA(loc$OTe2g$score))
  expect_length(arcs(e2g_plotly(loc)), 2)
  pdf(NULL)
  on.exit(dev.off())
  expect_setequal(e2g_plot(loc)$gene, c("IRF5", "TNPO3"))
  s <- data.frame(rsid = c("rs1", "rs2"), biosample = "liver",
                  score = c(NA, 0.7), gene = c("A", NA), pos = 1:2)
  expect_equal(e2g_snp_best(s, min_score = 0.5)$rsid, "rs2")
})

test_that("ot_batch_e2g_links() copes with links that lack a target", {
  local_mocked_bindings(ot_graphql = function(query) {
    list(r0 = list(enhancerToGenes = list(count = 2, rows = list(
      list(biosampleName = "liver", score = 0.9, target = NULL),
      list(biosampleName = "liver", score = 0.8,
           target = list(approvedSymbol = NULL, id = "ENSG1"))))))
  })
  x <- ot_batch_e2g_links("7_1_A_G", c("7_1_A_G" = 2L))[[1]]
  expect_equal(x$gene, c(NA, "ENSG1"))
})

test_that("an empty track says when linked genes are not in the Ensembl database", {
  e <- le()$OTe2g
  loc <- le()
  loc$OTe2g$tss <- NA
  txt <- function(p) {
    d <- plotly::plotly_build(p)$x$data
    paste(unlist(lapply(d, function(x) if (identical(x$mode, "text")) x$text)), collapse = " ")
  }
  expect_match(txt(e2g_plotly(loc)), "Ensembl database")
})

test_that("arcs have a height when the TSS is at the SNP", {
  loc <- le()
  loc$OTe2g <- loc$OTe2g[loc$OTe2g$gene == "IRF5", ]
  loc$OTe2g$tss <- loc$OTe2g$snp_pos
  y <- unlist(arcs(e2g_plotly(loc))[[1]]$y)
  expect_false(anyNA(y))
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(e2g_plot(loc))
})

test_that("link_e2g_snps() counts a duplicated significant rsID once", {
  loc <- sig_loc(n = 20)
  loc$data <- rbind(loc$data, loc$data[1, ])
  s <- ls_snps(loc)$e2g_snps
  expect_equal(attr(s, "n_sig"), 20)
  expect_equal(attr(s, "n_checked"), 20)
})

test_that("arc hover text gives the distance from the SNP", {
  irf5 <- Filter(function(d) grepl("<b>IRF5</b>", d$text[1]), arcs(e2g_plotly(le())))
  expect_match(irf5[[1]]$text[1], "SNP to TSS: ")
})
