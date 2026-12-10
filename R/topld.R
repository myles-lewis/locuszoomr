#' Download LD with GWAS Catalog SNPs from TopLD
#'
#' Downloads linkage disequilibrium (LD) from TopLD, which is based on TOPMed
#' whole genome sequencing, and saves the pairs of variants that include a SNP
#' in the local GWAS Catalog. The saved files can be used by [known_loci()] and
#' the 'Known loci' tab of [zoom()] in place of LDlink requests.
#'
#' @details
#' TopLD stores pairs of variants with r^2 >= 0.2 up to 1 Mb apart, with
#' positions on GRCh38. The files are downloaded from the IGVF data portal one
#' chromosome at a time, checked, filtered and deleted. For the European
#' population this means downloading about 26 GB in total, which takes an hour
#' or more, while the saved files take about 100 MB. Chromosomes already saved
#' are skipped, so an interrupted download can be resumed by running the
#' function again.
#'
#' The files only hold SNPs that were in the GWAS Catalog when they were made.
#' After updating the Catalog with [download_gwas_catalog()], run this again
#' with `overwrite = TRUE` to include newer Catalog SNPs.
#'
#' Requires the `httr` package.
#'
#' @param pop TopLD population: `"EUR"`, `"AFR"`, `"EAS"` or `"SAS"`.
#' @param dir Directory in which to save the files. Defaults to a folder for
#'   `pop` in the locuszoomr cache.
#' @param gwas_catalog Object of class 'gwas_catalog' from
#'   [load_gwas_catalog()] or [prep_gwas_catalog()]. Defaults to the copy
#'   saved by [download_gwas_catalog()].
#' @param chr Chromosomes to download.
#' @param overwrite Logical whether to replace chromosomes already saved.
#' @param ask Logical whether to ask before downloading.
#' @returns The directory `dir`, invisibly, for use as the `ld_ref` argument
#'   of [known_loci()]. Each chromosome is saved as `chr<chr>.rds`.
#' @references Huang L, et al. TOP-LD: A tool to explore linkage
#'   disequilibrium with TOPMed whole-genome sequence data. Am J Hum Genet
#'   2022;109:1175-1181.
#' @seealso [known_loci()] [download_gwas_catalog()]
#' @examples
#' \dontrun{
#' download_gwas_catalog()
#' download_topld("EUR")
#' known_loci(SLE_gwas_sub, genome = "GRCh37", ld_ref = "EUR")
#' }
#' @export

download_topld <- function(pop = "EUR", dir = topld_dir(pop),
                           gwas_catalog = load_gwas_catalog(),
                           chr = c(1:22, "X"), overwrite = FALSE,
                           ask = interactive()) {
  pop <- match.arg(pop, topld_pops)
  if (!requireNamespace("httr", quietly = TRUE)) {
    stop("Package 'httr' must be installed to use this feature", call. = FALSE)
  }
  if (!inherits(gwas_catalog, "gwas_catalog")) {
    stop("No GWAS Catalog: run download_gwas_catalog(), or pass an object ",
         "from prep_gwas_catalog()", call. = FALSE)
  }
  chr <- sub("^chr", "", as.character(chr))
  out <- file.path(dir, paste0("chr", chr, ".rds"))
  todo <- overwrite | !file.exists(out)
  if (!any(todo)) {
    message("TopLD ", pop, " files are already saved in ", dir)
    return(invisible(dir))
  }
  files <- topld_files(pop)
  ok <- vapply(chr[todo], function(ch) {
    setequal(files$type[files$chr == ch], c("info", "LD")) &&
      sum(files$chr == ch) == 2
  }, logical(1))
  if (!all(ok)) {
    stop("TopLD does not list one LD and one annotation file for ",
         paste0("chr", chr[todo][!ok], collapse = ", "), call. = FALSE)
  }
  gb <- sum(files$size[files$chr %in% chr[todo]]) / 1e9
  if (ask && !isTRUE(gcat_ask(sprintf(paste(
    "Download TopLD %s LD for %d chromosomes (%.1f GB, one at a time) and",
    "save the pairs with GWAS Catalog SNPs in %s?"), pop, sum(todo), gb, dir)))) {
    return(invisible(NULL))
  }
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile("topld")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  a <- gwas_catalog$assoc
  for (i in which(todo)) {
    ch <- chr[i]
    message("chr", ch, ": downloading")
    src <- vapply(c("info", "LD"), function(type) {
      f <- files[files$chr == ch & files$type == type, ]
      topld_fetch(f$url, f$md5, f$size, file.path(tmp, paste0(type, ".csv.gz")))
    }, character(1))
    message("chr", ch, ": finding pairs with GWAS Catalog SNPs")
    res <- topld_filter(src[["info"]], src[["LD"]],
                        unique(a$rs[as.character(a$chr) == ch]))
    attr(res, "pop") <- pop
    attr(res, "catalog_date") <- gwas_catalog$date
    # write then rename, so an interrupted run leaves no partial file
    part <- tempfile("chr", tmpdir = dir, fileext = ".part")
    on.exit(unlink(part), add = TRUE)
    saveRDS(res, part, compress = "xz")
    if (!file.rename(part, out[i])) stop("could not write ", out[i], call. = FALSE)
    unlink(src)
  }
  invisible(dir)
}

topld_pops <- c("EUR", "AFR", "EAS", "SAS")

topld_dir <- function(pop) file.path(gwas_catalog_dir(), "topld", pop)

topld_search <- function() {
  r <- httr::GET(paste0("https://api.data.igvf.org/search/?type=ReferenceFile",
                        "&content_type=linkage+disequilibrium&limit=all",
                        "&format=json&field=submitted_file_name&field=href",
                        "&field=md5sum&field=file_size"))
  httr::stop_for_status(r)
  httr::content(r, as = "parsed", simplifyVector = FALSE)[["@graph"]]
}

# TopLD files for a population on the IGVF portal: chr, type, url, md5, size
topld_files <- function(pop) {
  g <- topld_search()
  nm <- vapply(g, function(x) x$submitted_file_name, character(1))
  rx <- paste0("^", pop, "_chr([0-9XY]+)_no_filter_0\\.2_1000000_",
               "(LD|info_annotation)\\.csv\\.gz$")
  g <- g[grepl(rx, nm)]
  nm <- nm[grepl(rx, nm)]
  data.frame(chr = sub(rx, "\\1", nm),
             type = sub("info_annotation", "info", sub(rx, "\\2", nm)),
             url = paste0("https://api.data.igvf.org",
                          vapply(g, function(x) x$href, character(1))),
             md5 = vapply(g, function(x) x$md5sum, character(1)),
             size = vapply(g, function(x) as.numeric(x$file_size), numeric(1)))
}

# download with retries until the md5 checksum matches
topld_fetch <- function(url, md5, size, dest, tries = 3) {
  old <- options(timeout = max(600 + size / 1e5, getOption("timeout")))
  on.exit(options(old))
  for (k in seq_len(tries)) {
    ok <- try(suppressWarnings(topld_download(url, dest)), silent = TRUE)
    if (identical(ok, 0L) && file.exists(dest) &&
        unname(tools::md5sum(dest)) == md5) return(dest)
    if (k < tries) message("Retrying download of ", basename(url))
  }
  stop("download of ", url, " failed or did not match its checksum",
       call. = FALSE)
}

topld_download <- function(url, dest) {
  utils::download.file(url, dest, mode = "wb", quiet = TRUE)
}

# Pairs in a TopLD LD file that include a Catalog SNP, oriented as (variant,
# Catalog SNP); a pair of two Catalog SNPs appears both ways. Variants without
# an rsID are dropped. Files are read
# in chunks, the annotation file twice, to limit memory.
topld_filter <- function(info, ld, cat_rs, chunk = 2e6) {
  rsnum <- function(x) suppressWarnings(as.numeric(sub("^rs", "", x)))
  cat_id <- cat_num <- list()
  scan_chunks(info, c("rsID", "Uniq_ID"), list("", ""), chunk, function(x) {
    rs <- rsnum(x[[1]])
    k <- rs %in% cat_rs
    cat_id[[length(cat_id) + 1]] <<- x[[2]][k]
    cat_num[[length(cat_num) + 1]] <<- rs[k]
  })
  cat_id <- unlist(cat_id)
  cat_num <- unlist(cat_num)
  pairs <- list()
  scan_chunks(ld, c("Uniq_ID_1", "Uniq_ID_2", "SNP1", "SNP2", "R2"),
              list("", "", 0L, 0L, 0), chunk, function(x) {
    k1 <- x[[2]] %in% cat_id
    k2 <- x[[1]] %in% cat_id
    pairs[[length(pairs) + 1]] <<- data.frame(
      snp = c(x[[1]][k1], x[[2]][k2]), snp_pos = c(x[[3]][k1], x[[4]][k2]),
      cat = c(x[[2]][k1], x[[1]][k2]), r2 = c(x[[5]][k1], x[[5]][k2]))
  })
  pairs <- do.call(rbind, c(pairs, list(data.frame(
    snp = character(0), snp_pos = integer(0), cat = character(0),
    r2 = numeric(0)))))
  ids <- unique(pairs$snp)
  part_id <- part_num <- list()
  scan_chunks(info, c("rsID", "Uniq_ID"), list("", ""), chunk, function(x) {
    k <- x[[2]] %in% ids
    part_id[[length(part_id) + 1]] <<- x[[2]][k]
    part_num[[length(part_num) + 1]] <<- rsnum(x[[1]][k])
  })
  res <- data.frame(
    snp_rs = unlist(part_num)[match(pairs$snp, unlist(part_id))],
    snp_pos = pairs$snp_pos,
    cat_rs = cat_num[match(pairs$cat, cat_id)],
    r2 = as.integer(round(pairs$r2 * 1000)))
  res <- res[!is.na(res$snp_rs), ]
  res <- res[order(res$snp_pos, res$cat_rs), ]
  rownames(res) <- NULL
  res
}

# apply fun to successive chunks of the named columns of a gzipped csv file;
# fields after the last wanted column may contain quoted commas
scan_chunks <- function(file, cols, types, chunk, fun) {
  con <- gzfile(file, "r")
  on.exit(close(con))
  hdr <- strsplit(readLines(con, n = 1), ",")[[1]]
  j <- match(cols, hdr)
  if (anyNA(j)) {
    stop(basename(file), " lacks columns ", paste(cols[is.na(j)], collapse = ", "),
         call. = FALSE)
  }
  what <- rep(list(NULL), max(j))
  what[j] <- types
  repeat {
    x <- scan(con, what = what, sep = ",", quote = "", nmax = chunk,
              flush = TRUE, quiet = TRUE, na.strings = character(0))
    if (length(x[[j[1]]]) == 0) break
    fun(x[j])
  }
  invisible(NULL)
}
