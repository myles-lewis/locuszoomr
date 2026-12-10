
#' Check GWAS peaks against the GWAS Catalog
#'
#' Finds the peaks in a GWAS dataset with [quick_peak()] and checks each one
#' against a local copy of the GWAS Catalog, to show which loci have been
#' reported before and which may be novel. A peak is flagged as known if the
#' Catalog has an association within `window` base pairs of it. This is based
#' on distance alone. If an LDlink token is supplied, linkage disequilibrium
#' (LD) between each peak and the Catalog SNPs in its window is also obtained,
#' and the peak is flagged by whether any of them is in LD with it.
#'
#' @details
#' LD is obtained with one LDlink LDproxy request per peak, which takes several
#' seconds each. Requests are cached during an R session. LDproxy covers
#' variants within 500 kb of the peak, and LD depends on the reference
#' population chosen. LD is not available for peaks whose lead SNP is not an
#' rsID or is absent from the 1000 Genomes reference panel.
#'
#' Alternatively, `ld_ref` takes LD from local files made by
#' [download_topld()], which avoids the requests. These hold the pairs of
#' variants in TopLD (TOPMed) that include a Catalog SNP, with r^2 >= 0.2 up
#' to 1 Mb apart. Variants are matched by rsID, so either genome build can be
#' used. A lead SNP with no pairs in the files counts as not in LD with any
#' Catalog SNP, whether or not it is in TopLD.
#'
#' @param data GWAS dataset (data.frame), as for [quick_peak()].
#' @param gwas_catalog Object of class 'gwas_catalog' from
#'   [load_gwas_catalog()] or [prep_gwas_catalog()]. Defaults to the copy
#'   saved by [download_gwas_catalog()].
#' @param genome Genome build of the positions in `data`: `"GRCh38"` (or
#'   `"hg38"`) or `"GRCh37"` (or `"hg19"`). Must be specified.
#' @param window Maximum distance in base pairs between a peak and a Catalog
#'   association for the peak to count as known.
#' @param catalog_p P-value cut-off for Catalog associations. The Catalog
#'   holds associations up to p = 1e-5; by default only genome-wide significant
#'   ones are counted.
#' @param trait Optional regular expression, not case sensitive. Only Catalog
#'   traits matching it are counted, e.g. `"lupus"`.
#' @param category Optional character vector of GWAS Catalog trait categories,
#'   e.g. `"Immune system disorder"`. Only traits in these categories are
#'   counted.
#' @param exclude_pmid Optional vector of PubMed IDs of publications to ignore,
#'   e.g. the publication of `data` itself if it is already in the Catalog.
#' @param ld_token Optional LDlink API token (see [link_LD()]). If supplied, LD
#'   with Catalog SNPs is obtained for each peak.
#' @param pop A 1000 Genomes population or super-population code, passed to
#'   LDlink. See [link_LD()].
#' @param ld_ref Optional local LD files, used instead of `ld_token`: a TopLD
#'   population code (`"EUR"`, `"AFR"`, `"EAS"` or `"SAS"`) for files saved by
#'   [download_topld()] in the default location, or the path of a directory of
#'   files, one per chromosome, named `chr1.rds`, `chr2.rds`, ... `chrX.rds`.
#'   Each is a data.frame with numeric columns `snp_rs` and `cat_rs` (rsIDs
#'   without the 'rs' prefix of a variant and a Catalog SNP) and `r2` (r^2 x
#'   1000). `pop` is ignored.
#' @param r2 Minimum r^2 between a peak and a Catalog SNP for the peak to count
#'   as known by LD.
#' @param peaks Optional vector of row indices of peaks in `data`. If `NULL`,
#'   peaks are found using [quick_peak()].
#' @param chrom,pos,p,labs Determine which columns in `data` contain
#'   chromosome, position, p-value and SNP id. If `NULL` these are
#'   autodetected.
#' @param ... Optional arguments passed to [quick_peak()], e.g. `p_cutoff` or
#'   `span`.
#' @returns Dataframe with one row per peak, containing the chromosome,
#'   position, SNP id and p-value columns of `data` and the following:
#' \item{known}{Logical whether any Catalog association lies within `window`}
#' \item{n_assoc}{Number of Catalog associations within `window`}
#' \item{nearest_snp}{Nearest Catalog SNP}
#' \item{nearest_trait}{Trait reported for the nearest Catalog SNP}
#' \item{distance}{Distance in base pairs to the nearest Catalog SNP}
#' \item{nearest_p}{P-value of the nearest Catalog association}
#' \item{nearest_pmid}{PubMed ID of the nearest Catalog association}
#'
#' With `ld_token` or `ld_ref`, also:
#' \item{known_ld}{Logical whether any Catalog SNP within `window` has r^2 of
#'   at least `r2` with the peak; `NA` if LD is unavailable for the peak}
#' \item{n_assoc_ld}{Number of Catalog associations at such SNPs}
#' \item{ld_snp}{Catalog SNP in strongest LD with the peak}
#' \item{ld_trait}{Trait reported for that SNP}
#' \item{ld_r2}{Its r^2 with the peak}
#' @seealso [quick_peak()] [download_gwas_catalog()] [download_topld()]
#' @examples
#' \dontrun{
#' download_gwas_catalog()
#' data(SLE_gwas_sub)
#' known_loci(SLE_gwas_sub, genome = "GRCh37")
#'
#' ## only count previous reports of lupus
#' known_loci(SLE_gwas_sub, genome = "GRCh37", trait = "lupus")
#' }
#' @export

known_loci <- function(data, gwas_catalog = load_gwas_catalog(), genome,
                       window = 5e5, catalog_p = 5e-08,
                       trait = NULL, category = NULL, exclude_pmid = NULL,
                       ld_token = NULL, ld_ref = NULL, pop = "CEU", r2 = 0.6,
                       peaks = NULL,
                       chrom = NULL, pos = NULL, p = NULL, labs = NULL, ...) {
  if (missing(genome) || !genome %in% c("GRCh38", "hg38", "GRCh37", "hg19")) {
    stop("`genome` must be 'GRCh38' or 'GRCh37'", call. = FALSE)
  }
  if (length(window) != 1 || is.na(window)) {
    stop("`window` must be a single number", call. = FALSE)
  }
  use_ref <- !is.null(ld_ref)
  if (use_ref && !is.null(ld_token) && nzchar(ld_token)) {
    stop("Use either `ld_token` or `ld_ref`, not both", call. = FALSE)
  }
  if (use_ref && ld_ref %in% topld_pops && !dir.exists(ld_ref)) {
    ld_ref <- topld_dir(ld_ref)
  }
  if (use_ref && !dir.exists(ld_ref)) {
    stop("`ld_ref` directory not found: ", ld_ref,
         "; save TopLD files with download_topld()", call. = FALSE)
  }
  if (!inherits(gwas_catalog, "gwas_catalog")) {
    stop("No GWAS Catalog: run download_gwas_catalog(), or pass an object ",
         "from prep_gwas_catalog()", call. = FALSE)
  }
  a <- gwas_catalog$assoc
  build38 <- genome %in% c("GRCh38", "hg38")
  a$pos <- if (build38) a$pos38 else a$pos37
  if (all(is.na(a$pos))) {
    stop("Local GWAS Catalog has no ", if (build38) "GRCh38" else "GRCh37",
         " positions; prepare it with a liftOver chain", call. = FALSE)
  }
  ok <- !is.na(a$pos) & !is.na(a$logP) & a$logP >= -log10(catalog_p)
  if (!is.null(exclude_pmid)) ok <- ok & !a$PMID %in% exclude_pmid
  if (!is.null(trait)) {
    lev <- levels(a$GWAS_Trait)
    ok <- ok & a$GWAS_Trait %in% lev[grepl(trait, lev, ignore.case = TRUE)]
  }
  if (!is.null(category)) {
    tc <- gwas_catalog$category
    if (is.null(tc)) {
      stop("Local GWAS Catalog has no trait categories; prepare it with ",
           "trait mappings", call. = FALSE)
    }
    ok <- ok & a$GWAS_Trait %in% tc$trait[tc$category %in% category]
  }
  a <- a[ok, ]

  data <- as.data.frame(data)
  dc <- detect_cols(data, chrom, pos, p, labs)
  if (is.null(peaks)) {
    peaks <- quick_peak(data, chrom = dc$chrom, pos = dc$pos, p = dc$p, ...)
    peaks <- peaks[!is.na(peaks)]  # quick_peak() gives NA if nothing passes
  }
  res <- data[peaks, c(dc$chrom, dc$pos, dc$labs, dc$p)]
  rownames(res) <- NULL
  n <- length(peaks)
  res$known <- logical(n)
  res$n_assoc <- integer(n)
  res$nearest_snp <- rep(NA_character_, n)
  res$nearest_trait <- rep(NA_character_, n)
  res$distance <- rep(NA_real_, n)
  res$nearest_p <- rep(NA_real_, n)
  res$nearest_pmid <- rep(NA_integer_, n)
  use_ld <- use_ref || (!is.null(ld_token) && nzchar(ld_token))
  if (use_ld && (length(r2) != 1 || is.na(r2))) {
    stop("`r2` must be a single number", call. = FALSE)
  }
  if (use_ld) {
    res$known_ld <- rep(NA, n)
    res$n_assoc_ld <- rep(NA_integer_, n)
    res$ld_snp <- rep(NA_character_, n)
    res$ld_trait <- rep(NA_character_, n)
    res$ld_r2 <- rep(NA_real_, n)
    if (!use_ref) message("Obtaining LD for ", n, " peaks")
  }

  # Catalog chromosomes are 1-22, X, Y
  pk_chr <- sub("^chr", "", as.character(res[, dc$chrom]))
  pk_chr[pk_chr == "23"] <- "X"
  pk_chr[pk_chr == "24"] <- "Y"
  by_chr <- split(seq_len(nrow(a)), as.character(a$chr))
  ref <- new.env()
  ref$date <- gwas_catalog$date
  # by chromosome, so each local LD file is read once
  for (i in order(pk_chr)) {
    w <- by_chr[[pk_chr[i]]]
    d <- abs(a$pos[w] - res[i, dc$pos])
    w <- w[d <= window]
    d <- d[d <= window]
    if (length(w) > 0) {
      j <- order(d, -a$logP[w])[1]
      res$known[i] <- TRUE
      res$n_assoc[i] <- length(w)
      res$nearest_snp[i] <- sprintf("rs%.0f", a$rs[w[j]])
      res$nearest_trait[i] <- as.character(a$GWAS_Trait[w[j]])
      res$distance[i] <- d[j]
      res$nearest_p[i] <- a$P_value[w[j]]
      res$nearest_pmid[i] <- a$PMID[w[j]]
    }
    if (!use_ld) next
    ldp <- if (use_ref) {
      ref_proxy(as.character(res[i, dc$labs]), pk_chr[i], ld_ref, ref)
    } else peak_proxy(as.character(res[i, dc$labs]), pop, ld_token, build38)
    cat_snp <- sprintf("rs%.0f", a$rs[w])
    is_lead <- cat_snp %in% as.character(res[i, dc$labs])
    if (is.null(ldp) && !any(is_lead)) next
    # a pair can be listed twice (multi-allelic sites): keep the highest r2
    if (!is.null(ldp)) ldp <- ldp[order(-ldp$R2), ]
    ld <- if (is.null(ldp)) rep(NA_real_, length(w)) else
      ldp$R2[match(cat_snp, ldp$RS_Number)]
    # LDproxy doesn't reliably list the query SNP under its rsID
    ld[is_lead] <- 1
    res$known_ld[i] <- any(ld >= r2, na.rm = TRUE)
    res$n_assoc_ld[i] <- sum(ld >= r2, na.rm = TRUE)
    if (all(is.na(ld))) next
    j <- order(-ld, -a$logP[w])[1]
    res$ld_snp[i] <- sprintf("rs%.0f", a$rs[w[j]])
    res$ld_trait[i] <- as.character(a$GWAS_Trait[w[j]])
    res$ld_r2[i] <- ld[j]
  }
  res
}

# LDproxy results for a peak's lead SNP, or NULL with a message if unavailable
peak_proxy <- function(snp, pop, token, build38) {
  if (!grepl("^rs[0-9]+$", snp)) return(NULL)
  ldp <- try(suppressMessages(
    mem_LDproxy(snp, pop = pop, r2d = "r2", token = token,
                genome_build = if (build38) "grch38" else "grch37")),
    silent = TRUE)
  if (inherits(ldp, "try-error")) {
    message("LD unavailable for ", snp, ": ",
            trimws(attr(ldp, "condition")$message))
    return(NULL)
  }
  if (!ld_response_ok(ldp, c("RS_Number", "R2"))) {
    message("LD unavailable for ", snp, ": ", ld_response_error(ldp))
    return(NULL)
  }
  ldp
}

# Local LD file rows for a peak's lead SNP, shaped like LDproxy results
ref_proxy <- function(snp, chr, ld_ref, cache) {
  if (!grepl("^rs[0-9]+$", snp)) return(NULL)
  f <- file.path(ld_ref, paste0("chr", chr, ".rds"))
  if (!identical(cache$f, f)) {
    cache$f <- f
    cache$d <- if (file.exists(f)) readRDS(f)
    made <- attr(cache$d, "catalog_date")
    if (!is.null(made) && !is.null(cache$date) && made < cache$date &&
        is.null(cache$noted)) {
      cache$noted <- TRUE
      message("LD files were made with the GWAS Catalog of ", made,
              "; Catalog SNPs added since are not in them. Update with ",
              "download_topld(overwrite = TRUE)")
    }
  }
  if (is.null(cache$d)) {
    message("LD unavailable for ", snp, ": no file ", f)
    return(NULL)
  }
  x <- cache$d[which(cache$d$snp_rs == as.numeric(sub("^rs", "", snp))), ]
  data.frame(RS_Number = sprintf("rs%.0f", x$cat_rs), R2 = x$r2 / 1000)
}
