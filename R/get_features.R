#' GET features of protein(s) from UniProt API
#'
#' Retrieves UniProtKB entries as parsed JSON, one request per accession.
#' The returned entries can be passed to \code{\link{feature_to_dataframe}}.
#'
#' @param proteins_acc A character vector of UniProt accession numbers, or
#'   one or more strings containing accession numbers separated by whitespace.
#'
#' @return A list of parsed UniProtKB entries in the order requested.
#'   An invalid accession or failed request causes an error.
#'
#' @examples
#' \dontrun{
#' prot_data <- get_features("Q04206 Q01201 Q04864 P19838 Q00653")
#' features <- feature_to_dataframe(prot_data)
#' }
#'
#' @import httr
#'
#' @export
get_features <- function(proteins_acc){
    if (!is.character(proteins_acc) || anyNA(proteins_acc)) {
        stop("proteins_acc must be a character vector without NA values")
    }

    accessions <- unlist(
        strsplit(trimws(proteins_acc), "[[:space:]]+"),
        use.names = FALSE
    )
    accessions <- accessions[nzchar(accessions)]
    if (!length(accessions)) {
        stop("Provide at least one accession")
    }

    lapply(accessions, function(accession) {
        url <- paste0(
            "https://rest.uniprot.org/uniprotkb/",
            utils::URLencode(accession, reserved = TRUE),
            ".json"
        )
        response <- httr::GET(url, httr::accept_json())
        httr::stop_for_status(response, task = paste("retrieve accession", accession))
        httr::content(response, as = "parsed", type = "application/json")
    })
}
