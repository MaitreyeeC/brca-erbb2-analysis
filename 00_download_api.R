# Download TCGA and METABRIC data from the public cBioPortal API.
# Run from the project folder:  Rscript 00_download_api.R

if (!requireNamespace("curl", quietly = TRUE))
  install.packages("curl", repos = "https://cloud.r-project.org")
library(jsonlite)

api <- "https://www.cbioportal.org/api"
dir.create("data/batches", recursive = TRUE, showWarnings = FALSE)
dir.create("data/tcga", showWarnings = FALSE)
dir.create("data/metabric", showWarnings = FALSE)

# Request JSON from the API, retrying if the connection drops
get_json <- function(url, body = NULL) {
  for (attempt in 1:4) {
    h <- curl::new_handle(accept_encoding = "gzip", connecttimeout = 30, timeout = 600)
    if (!is.null(body)) {
      curl::handle_setopt(h, copypostfields = as.character(toJSON(body, auto_unbox = TRUE)))
      curl::handle_setheaders(h, "Content-Type" = "application/json")
    }
    r <- try(curl::curl_fetch_memory(url, handle = h), silent = TRUE)
    if (!inherits(r, "try-error") && r$status_code == 200)
      return(fromJSON(rawToChar(r$content)))
    Sys.sleep(5 * attempt)
  }
  stop("Download failed: ", url)
}

# Protein-coding genes (ID and symbol)
genes <- get_json(paste0(api, "/genes?pageSize=100000"))
genes <- genes[genes$type == "protein-coding", c("entrezGeneId", "hugoGeneSymbol")]

# Download one data type and save it as a genes x samples table
fetch_table <- function(study, profile, ids, tag, outfile) {
  chunks <- split(ids, ceiling(seq_along(ids) / 200))
  files <- sprintf("data/batches/%s_%03d.rds", tag, seq_along(chunks))
  url <- sprintf("%s/molecular-profiles/%s/molecular-data/fetch", api, profile)
  for (i in seq_along(chunks)) {
    if (file.exists(files[i])) next
    x <- get_json(url, list(sampleListId = paste0(study, "_all"),
                            entrezGeneIds = as.list(chunks[[i]])))
    saveRDS(if (length(x)) x[, c("entrezGeneId", "sampleId", "value")] else NULL, files[i])
    message(format(Sys.time(), "%H:%M:%S"), "  ", tag, " batch ", i, " of ", length(chunks))
  }
  long <- do.call(rbind, lapply(files, readRDS))
  g <- unique(long$entrezGeneId)
  s <- unique(long$sampleId)
  m <- matrix(NA_real_, length(g), length(s), dimnames = list(NULL, s))
  m[cbind(match(long$entrezGeneId, g), match(long$sampleId, s))] <- as.numeric(long$value)
  out <- data.frame(Hugo_Symbol = genes$hugoGeneSymbol[match(g, genes$entrezGeneId)],
                    Entrez_Gene_Id = g, m, check.names = FALSE)
  write.table(out, outfile, sep = "\t", quote = FALSE, row.names = FALSE)
  message("Saved ", outfile, ": ", nrow(out), " genes, ", length(s), " samples")
}

tcga <- "brca_tcga_pan_can_atlas_2018"

# ERBB2 copy number (Entrez ID 2064) for both studies
fetch_table(tcga, paste0(tcga, "_gistic"), 2064, "tcga_cna", "data/tcga/data_cna.txt")
fetch_table("brca_metabric", "brca_metabric_cna", 2064, "metabric_cna",
            "data/metabric/data_cna.txt")

# Gene expression
fetch_table(tcga, paste0(tcga, "_rna_seq_v2_mrna"), genes$entrezGeneId, "tcga_expr",
            "data/tcga/data_mrna_seq_v2_rsem.txt")
fetch_table("brca_metabric", "brca_metabric_mrna", genes$entrezGeneId, "metabric_expr",
            "data/metabric/data_mrna_illumina_microarray.txt")

message("ALL DONE")