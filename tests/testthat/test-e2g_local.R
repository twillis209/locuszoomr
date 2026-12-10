skip_if_not_installed("EnsDb.Hsapiens.v75")
skip_if_not_installed("arrow")
suppressPackageStartupMessages(library(EnsDb.Hsapiens.v75))
data(SLE_gwas_sub)

# the IRF5 locus is GRCh37; it stands in for a GRCh38 locus here
loc37 <- suppressMessages(locus(SLE_gwas_sub, gene = "IRF5", flank = 1e5,
                                 ens_db = "EnsDb.Hsapiens.v75",
                                 index_snp = "rs4728142"))
loc38 <- loc37
loc38$genome <- "GRCh38"
p0 <- loc38$data$pos[loc38$data$rsid == "rs4728142"]

# Open Targets enhancer_to_gene parts, with the nested column that comes
# before biosampleName in the real files
write_part <- function(file, d) {
  n <- nrow(d)
  tab <- arrow::arrow_table(
    chromosome = d$chr, start = as.integer(d$start), end = as.integer(d$end),
    geneId = d$gene, score = d$score, distanceToTss = rep(1L, n),
    resourceScore = lapply(seq_len(n), function(i) {
      data.frame(name = c("DNase", "HiC"), value = c(0.1, 0.2))
    }),
    datasourceId = rep("E2G", n), pmid = rep("38014075", n),
    biosampleName = d$bio)
  arrow::write_parquet(tab, file)
}
irf5 <- "ENSG00000128604"
tnpo3 <- "ENSG00000064419"
parts <- list(
  "00000000.parquet" = data.frame(
    chr = "7", start = c(p0 - 500, p0 - 5000), end = c(p0 + 500, p0 - 4000),
    gene = c(irf5, tnpo3), score = c(0.9, 0.8), bio = c("spleen", "liver")),
  "00000001.parquet" = data.frame(
    chr = c("7", "7", "7", "8"),
    start = c(p0 - 800, p0 + 1, p0 - 300, 1000),
    end = c(p0, p0 + 900, p0 + 300, 2000),
    gene = c(irf5, tnpo3, "ENSG99", irf5),
    score = c(0.95, 0.6, 0.69996, 0.5),
    bio = c("liver", "spleen", "spleen", "heart")))
src <- tempfile("e2gsrc")
dir.create(src)
for (f in names(parts)) write_part(file.path(src, f), parts[[f]])
sha <- vapply(names(parts), function(f) {
  as.character(openssl::sha1(file(file.path(src, f))))
}, character(1))

fake_parts <- function(release) {
  data.frame(file = names(parts), sha1 = unname(sha),
             url = paste0("https://example.org/", release, "/", names(parts)))
}

dl <- function(dir = tempfile("e2g"), fetch = NULL, ...) {
  fetched <- character(0)
  if (is.null(fetch)) {
    fetch <- function(url, sha1, dest, ...) {
      fetched <<- c(fetched, basename(url))
      file.copy(file.path(src, basename(url)), dest, overwrite = TRUE)
      dest
    }
  }
  local_mocked_bindings(e2g_latest_release = function() "26.12",
                        e2g_parts = fake_parts, e2g_fetch = fetch,
                        .env = parent.frame())
  res <- suppressMessages(download_e2g(dir, ask = FALSE, ...))
  list(dir = dir, res = res, fetched = fetched)
}

test_that("download_e2g() saves one file per chromosome, merged across parts", {
  d <- dl()
  expect_equal(d$res, d$dir)
  expect_setequal(list.files(d$dir), c("chr7.rds", "chr8.rds", "release.txt"))
  x <- readRDS(file.path(d$dir, "chr7.rds"))
  expect_equal(nrow(x), 5)
  expect_false(is.unsorted(x$start))
  expect_equal(readLines(file.path(d$dir, "release.txt")), "26.12")
})

test_that("download_e2g() keeps the right columns despite nested ones", {
  x <- readRDS(file.path(dl()$dir, "chr7.rds"))
  expect_setequal(as.character(x$biosample), c("spleen", "liver"))
  expect_setequal(as.character(x$gene_id), c(irf5, tnpo3, "ENSG99"))
  expect_true(is.integer(x$start) && is.integer(x$end))
})

test_that("download_e2g() keeps scores to 4 places, rounding down", {
  x <- readRDS(file.path(dl()$dir, "chr7.rds"))
  expect_equal(x$score[x$gene_id == "ENSG99"], 6999L)
})

test_that("download_e2g() skips a release already saved", {
  d <- dl()
  d2 <- dl(dir = d$dir)
  expect_length(d2$fetched, 0)
  d3 <- dl(dir = d$dir, overwrite = TRUE)
  expect_length(d3$fetched, 2)
})

test_that("download_e2g() resumes after the parts already converted", {
  dir <- tempfile("e2g")
  boom <- function(url, sha1, dest, ...) {
    if (basename(url) == "00000001.parquet") stop("network down")
    file.copy(file.path(src, basename(url)), dest)
    dest
  }
  expect_error(dl(dir = dir, fetch = boom), "network down")
  expect_false(file.exists(file.path(dir, "release.txt")))
  d <- dl(dir = dir)
  expect_equal(d$fetched, "00000001.parquet")
  expect_equal(nrow(readRDS(file.path(dir, "chr7.rds"))), 5)
  expect_false(dir.exists(file.path(dir, "staging")))
})

test_that("e2g_fetch() retries and checks the checksum", {
  f <- file.path(src, "00000000.parquet")
  n <- 0
  local_mocked_bindings(e2g_curl = function(url, dest) {
    n <<- n + 1
    if (n == 1) writeLines("partial", dest) else file.copy(f, dest, overwrite = TRUE)
  })
  dest <- tempfile()
  expect_equal(suppressMessages(e2g_fetch("u/00000000.parquet",
                                          sha[["00000000.parquet"]], dest)), dest)
  expect_equal(n, 2)
  local_mocked_bindings(e2g_curl = function(url, dest) writeLines("bad", dest))
  expect_error(suppressMessages(e2g_fetch("u", sha[[1]], tempfile(), tries = 2)),
               "checksum")
})

test_that("e2g_parts() reads the part names and checksums for a release", {
  local_mocked_bindings(e2g_get_text = function(url) {
    expect_match(url, "/26\\.12/release_data_integrity$")
    c("aaa  ./output/enhancer_to_gene/00000001.parquet",
      "bbb  ./excluded/enhancer_to_gene/00000000.parquet",
      "ccc  ./output/enhancer_to_gene/00000000.parquet",
      "ddd  ./output/variant/00000000.parquet")
  })
  p <- e2g_parts("26.12")
  expect_equal(p$file, c("00000000.parquet", "00000001.parquet"))
  expect_equal(p$sha1, c("ccc", "aaa"))
  expect_match(p$url[1], "/26\\.12/output/enhancer_to_gene/00000000\\.parquet$")
})

test_that("e2g_latest_release() picks the newest release", {
  local_mocked_bindings(e2g_get_text = function(url) {
    c('<a href="25.12/">25.12/</a>', '<a href="26.09/">26.09/</a>',
      '<a href="26.12/">26.12/</a>', '<a href="latest/">latest/</a>')
  })
  expect_equal(e2g_latest_release(), "26.12")
})

# --- lookups ---

saved <- dl()$dir
no_api <- function(...) stop("API called")

le_local <- function(loc = loc38, dir = saved) {
  local_mocked_bindings(mem_ot_graphql = no_api, ot_variant_id = no_api,
                        ot_graphql = no_api)
  suppressMessages(link_e2g(loc, dir = dir))
}

test_that("link_e2g() finds the enhancers over the SNP in local files", {
  e <- le_local()$OTe2g
  # closed intervals: the enhancer ending at the SNP counts, the one starting
  # just after it does not
  expect_equal(nrow(e), 3)
  expect_setequal(e$biosample, c("spleen", "liver"))
  expect_equal(sort(e$score), c(0.6999, 0.9, 0.95))
  expect_equal(unique(e$snp_pos), p0)
  expect_equal(attr(e, "snp_pos"), p0)
  expect_equal(unique(e$source), "E2G")
})

test_that("link_e2g() names local genes from the Ensembl database", {
  e <- le_local()$OTe2g
  expect_equal(e$gene[e$gene_id == irf5][1], "IRF5")
  expect_equal(e$gene[e$gene_id == "ENSG99"], "ENSG99")
  expect_true(is.na(e$tss[e$gene_id == "ENSG99"]))
  g <- genes(EnsDb.Hsapiens.v75, filter = GeneIdFilter(irf5))
  tss <- if (as.character(BiocGenerics::strand(g)) == "+") start(g) else end(g)
  expect_equal(e$tss[e$gene_id == irf5][1], tss)
})

test_that("link_e2g() uses local files for a non-rsID index SNP", {
  loc <- loc38
  i <- match("rs4728142", loc$data$rsid)
  loc$data$rsid[i] <- loc$index_snp <- "7:128577994"
  expect_equal(nrow(le_local(loc)$OTe2g), 3)
})

test_that("link_e2g() uses Open Targets for a GRCh37 locus", {
  called <- FALSE
  local_mocked_bindings(ot_variant_id = function(...) {
    called <<- TRUE
    NULL
  })
  suppressMessages(link_e2g(loc37, dir = saved))
  expect_true(called)
})

test_that("link_e2g() gives no rows on a chromosome without a local file", {
  loc <- loc38
  loc$seqname <- "21"
  e <- le_local(loc)$OTe2g
  expect_equal(nrow(e), 0)
  expect_equal(attr(e, "snp_pos"), p0)
})

test_that("link_e2g_snps() checks every significant SNP in local files", {
  loc <- loc38
  loc$data[, loc$p] <- 1
  far <- loc$data$rsid[abs(loc$data$pos - p0) > 10000][1]
  loc$data[loc$data$rsid %in% c("rs4728142", far), loc$p] <- 1e-10
  local_mocked_bindings(mem_ot_graphql = no_api, ot_variant_id = no_api,
                        ot_graphql = no_api)
  s <- suppressMessages(link_e2g_snps(loc, max_snps = 1, dir = saved))$e2g_snps
  expect_equal(attr(s, "n_sig"), 2)
  expect_equal(attr(s, "n_checked"), 2)
  expect_equal(unique(s$rsid), "rs4728142")
  expect_equal(nrow(s), 3)
  expect_setequal(s$gene, c("IRF5", "ENSG99"))
  expect_equal(unique(s$pos), p0)
})
