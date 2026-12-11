#' Download enhancer-to-gene links for use without Open Targets requests
#'
#' Saves the enhancer-to-gene (E2G) predictions of the Open Targets Platform,
#' currently from ENCODE-rE2G, so that [link_e2g()], [link_e2g_snps()] and
#' [zoom()]'s Enhancers mode look links up locally instead of querying Open
#' Targets. Local files are used only for loci on GRCh38, the build of the
#' predictions; other loci still query Open Targets.
#'
#' @details
#' The Open Targets release is downloaded as a set of parquet files, one at a
#' time, about 1.7 GB in total. Each is checked against its published checksum,
#' cut down to the enhancer position, gene, biosample and score, and deleted.
#' The saved files, one per chromosome, take about 140 MB. Converting the
#' files takes about 5 minutes and up to 4 GB of memory. A download that is
#' interrupted resumes from the last converted file when the function is run
#' again.
#'
#' Requires the `arrow`, `curl` and `openssl` packages.
#'
#' @param dir Directory in which to save the files. Defaults to a folder in the
#'   locuszoomr cache. [link_e2g()] and [link_e2g_snps()] look here by default.
#' @param release Open Targets release, such as `"26.12"`. Defaults to the
#'   latest.
#' @param overwrite Logical whether to replace a release already saved.
#' @param ask Logical whether to ask before downloading.
#' @returns The directory `dir`, invisibly. Each chromosome is saved as
#'   `chr<chr>.rds` and the release in `release.txt`.
#' @references Gschwind AR, et al. An encyclopedia of enhancer-gene regulatory
#'   interactions in the human genome. bioRxiv 2023.
#'   \doi{10.1101/2023.11.09.563812}
#' @seealso [link_e2g()] [link_e2g_snps()]
#' @examples
#' \dontrun{
#' download_e2g()
#' }
#' @export

download_e2g <- function(dir = e2g_dir(), release = NULL, overwrite = FALSE,
                         ask = interactive()) {
  for (pkg in c("arrow", "curl", "openssl")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' must be installed to use this feature",
           call. = FALSE)
    }
  }
  rel_file <- file.path(dir, "release.txt")
  if (!overwrite && file.exists(rel_file)) {
    message("Open Targets ", readLines(rel_file), " enhancer-to-gene links ",
            "are already saved in ", dir)
    return(invisible(dir))
  }
  if (is.null(release)) release <- e2g_latest_release()
  parts <- e2g_parts(release)
  if (nrow(parts) == 0) {
    stop("Open Targets release ", release, " lists no enhancer-to-gene files",
         call. = FALSE)
  }
  if (ask && !isTRUE(gcat_ask(sprintf(paste(
    "Download Open Targets %s enhancer-to-gene links (%d files, about 1.7 GB,",
    "one at a time) and save them in %s?"), release, nrow(parts), dir)))) {
    return(invisible(NULL))
  }
  staging <- file.path(dir, "staging")
  # a staging area from another release can't be reused
  stage_rel <- file.path(staging, "release.txt")
  if (overwrite || (file.exists(stage_rel) && readLines(stage_rel) != release)) {
    unlink(staging, recursive = TRUE)
  }
  dir.create(staging, recursive = TRUE, showWarnings = FALSE)
  writeLines(release, stage_rel)
  for (k in seq_len(nrow(parts))) {
    done <- file.path(staging, paste0(parts$file[k], ".done"))
    if (file.exists(done)) next
    message("File ", k, " of ", nrow(parts), ": downloading")
    src <- file.path(staging, parts$file[k])
    e2g_fetch(parts$url[k], parts$sha1[k], src)
    x <- e2g_read_part(src)
    for (ch in unique(x$chromosome)) {
      saveRDS(x[x$chromosome == ch, names(x) != "chromosome"],
              file.path(staging, paste0(parts$file[k], "_chr", ch, ".rds")))
    }
    rm(x)
    gc()
    unlink(src)
    file.create(done)
  }
  message("Saving by chromosome")
  pieces <- list.files(staging, pattern = "_chr.*\\.rds$")
  chr <- unique(sub(".*_chr(.*)\\.rds$", "\\1", pieces))
  unlink(file.path(dir, c("release.txt", list.files(dir, "^chr.*\\.rds$"))))
  for (ch in chr) {
    x <- do.call(rbind, lapply(pieces[endsWith(pieces, paste0("_chr", ch, ".rds"))],
                               function(f) readRDS(file.path(staging, f))))
    x <- x[order(x$start, x$end), ]
    rownames(x) <- NULL
    x$gene_id <- factor(x$gene_id)
    x$biosample <- factor(x$biosample)
    attr(x, "release") <- release
    out <- file.path(dir, paste0("chr", ch, ".rds"))
    tmp <- paste0(out, ".part")
    saveRDS(x, tmp, compress = "xz")
    if (!file.rename(tmp, out)) stop("could not write ", out, call. = FALSE)
  }
  writeLines(release, rel_file)
  unlink(staging, recursive = TRUE)
  e2g_local_cache$data <- NULL
  invisible(dir)
}

e2g_dir <- function() file.path(gwas_catalog_dir(), "e2g")

e2g_ftp <- "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/"

# the EBI server refuses connections now and then, so try a few times
e2g_get_text <- function(url, tries = 3) {
  old <- options(timeout = max(300, getOption("timeout")))
  on.exit(options(old))
  for (k in seq_len(tries)) {
    x <- try(suppressWarnings(readLines(url, warn = FALSE)), silent = TRUE)
    if (!inherits(x, "try-error")) return(x)
    if (k < tries) Sys.sleep(2)
  }
  stop("could not read ", url, call. = FALSE)
}

e2g_latest_release <- function() {
  x <- e2g_get_text(e2g_ftp)
  rel <- unique(regmatches(x, regexpr("[0-9]{2}\\.[0-9]{2}(?=/)", x,
                                      perl = TRUE)))
  if (length(rel) == 0) stop("no Open Targets releases found", call. = FALSE)
  rel[order(as.numeric(rel), decreasing = TRUE)][1]
}

# enhancer_to_gene files of a release, from its checksum list: file, sha1, url
e2g_parts <- function(release) {
  x <- e2g_get_text(paste0(e2g_ftp, release, "/release_data_integrity"))
  rx <- "^([0-9a-f]+) +\\./output/enhancer_to_gene/([^/]+\\.parquet)$"
  x <- x[grepl(rx, x)]
  p <- data.frame(file = sub(rx, "\\2", x), sha1 = sub(rx, "\\1", x))
  p <- p[order(p$file), ]
  p$url <- paste0(e2g_ftp, release, "/output/enhancer_to_gene/", p$file)
  rownames(p) <- NULL
  p
}

# download, resuming after a stall, until the sha1 checksum matches
e2g_fetch <- function(url, sha1, dest, tries = 5) {
  for (k in seq_len(tries)) {
    complete <- try(e2g_curl(url, dest), silent = TRUE)
    if (file.exists(dest) &&
        as.character(openssl::sha1(file(dest))) == sha1) return(dest)
    # a stalled download is resumed; a complete but wrong one is restarted
    if (isTRUE(complete)) unlink(dest)
    if (k < tries) message("Retrying download of ", basename(url))
  }
  stop("download of ", url, " failed or did not match its checksum",
       call. = FALSE)
}

# TRUE if the download finished
e2g_curl <- function(url, dest) {
  r <- curl::multi_download(url, dest, resume = TRUE, progress = FALSE,
                            low_speed_limit = 50000, low_speed_time = 30)
  isTRUE(r$success)
}

# The columns locuszoomr uses from one parquet file, projected by a dataset
# scanner: read_parquet(col_select =) miscounts past the nested resourceScore
# column, and reading every column takes several times the memory.
e2g_read_part <- function(file) {
  sb <- arrow::open_dataset(file)$NewScan()
  sb$Project(c("chromosome", "start", "end", "geneId", "score",
               "biosampleName"))
  t <- sb$Finish()$ToTable()
  for (n in c("chromosome", "geneId", "biosampleName")) {
    t[[n]] <- arrow::call_function("dictionary_encode", t[[n]])
  }
  x <- as.data.frame(t)
  data.frame(chromosome = as.character(x$chromosome),
             start = as.integer(x$start), end = as.integer(x$end),
             gene_id = x$geneId, score = as.integer(floor(x$score * 1e4)),
             biosample = x$biosampleName)
}

# --- lookups ---

# the last chromosome read is kept
e2g_local_cache <- new.env()

e2g_local_ok <- function(loc, dir) {
  !is.null(dir) && identical(loc$genome, "GRCh38") &&
    file.exists(file.path(dir, "release.txt"))
}

e2g_local_read <- function(dir, chr) {
  f <- file.path(dir, paste0("chr", sub("^chr", "", chr), ".rds"))
  if (identical(e2g_local_cache$file, f)) return(e2g_local_cache$data)
  x <- if (file.exists(f)) readRDS(f) else data.frame(
    start = integer(0), end = integer(0), gene_id = factor(), score = integer(0),
    biosample = factor())
  e2g_local_cache$file <- f
  e2g_local_cache$data <- x
  x
}

# links of the enhancers containing each position (start <= pos <= end, as in
# Open Targets), with i giving the position's index
e2g_local_links <- function(dir, chr, pos) {
  x <- e2g_local_read(dir, chr)
  ov <- IRanges::findOverlaps(IRanges::IRanges(pos, width = 1),
                              IRanges::IRanges(x$start, x$end))
  ov <- as.matrix(ov)
  j <- ov[, 2]
  data.frame(i = ov[, 1], start = x$start[j], end = x$end[j],
             gene_id = as.character(x$gene_id[j]), score = x$score[j] / 1e4,
             biosample = as.character(x$biosample[j]))
}

e2g_release <- function(dir) readLines(file.path(dir, "release.txt"))[1]

# gene symbols from the locus' Ensembl database, else the Ensembl ID
e2g_symbol <- function(loc, gene_id) {
  if (length(gene_id) == 0) return(character(0))
  edb <- if (is.character(loc$ens_db)) get(loc$ens_db) else loc$ens_db
  g <- genes(edb, filter = GeneIdFilter(unique(gene_id)),
             columns = c("gene_id", "gene_name"), return.type = "data.frame")
  s <- g$gene_name[match(gene_id, g$gene_id)]
  ifelse(is.na(s) | s == "", gene_id, s)
}

# local equivalent of the Open Targets part of link_e2g()
e2g_local_df <- function(loc, dir, snp_pos) {
  h <- e2g_local_links(dir, loc$seqname, snp_pos)
  e <- data.frame(gene = e2g_symbol(loc, h$gene_id), gene_id = h$gene_id,
                  biosample = h$biosample, score = h$score,
                  start = as.numeric(h$start), end = as.numeric(h$end))
  e$tss <- e2g_tss(loc, e$gene_id)
  e$distance <- abs(e$tss - snp_pos)
  e$source <- rep("E2G", nrow(e))
  e$snp_pos <- rep(snp_pos, nrow(e))
  attr(e, "snp_pos") <- snp_pos
  attr(e, "release") <- e2g_release(dir)
  e
}

# local equivalent of link_e2g_snps(), which checks every significant SNP
e2g_local_snps <- function(loc, p_cutoff, dir) {
  d <- loc$data
  d <- d[!is.na(d[, loc$p]) & d[, loc$p] < p_cutoff &
           !is.na(d[, loc$labs]), ]
  d <- d[!duplicated(d[, loc$labs]), ]
  h <- e2g_local_links(dir, loc$seqname, d[, loc$pos])
  res <- data.frame(rsid = d[h$i, loc$labs], biosample = h$biosample,
                    score = h$score, gene = e2g_symbol(loc, h$gene_id),
                    pos = d[h$i, loc$pos])
  attr(res, "n_sig") <- nrow(d)
  attr(res, "n_checked") <- nrow(d)
  loc$e2g_snps <- res
  loc
}
