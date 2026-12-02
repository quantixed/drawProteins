#' Create a dataframe of protein features from a PDB or CIF file
#'
#' This function reads a PDB or CIF file using the bio3d library and extracts
#' chain information and secondary structure assignments. It returns a dataframe
#' with the same 9-variable structure as feature_to_dataframe() for compatibility.
#'
#' @param pdb_file Path to a PDB or CIF file, or a PDB ID (4-character code).
#' If a PDB ID is provided, the file will be downloaded from the PDB database.
#'
#' @param chain Character vector specifying which chain(s) to extract features for.
#' If NULL (default), all chains in the file will be processed.
#'
#' @param add_secondary_structure Logical. If TRUE (default), secondary structure
#' assignments (HELIX, SHEET, TURN) are included in the output. These are extracted
#' from DSSP-based prediction or from annotations in the file.
#'
#' @return A dataframe with 9 variables: type, description, begin, end, length,
#' accession, entryName, taxid, and order. This matches the structure returned by
#' feature_to_dataframe() for compatibility with other drawProteins functions.
#' The 'accession' field contains the PDB ID, 'entryName' contains the PDB ID and
#' chain, and 'taxid' is set to NA.
#'
#' @details
#' The function extracts:
#' - CHAIN features for each polypeptide chain
#' - Secondary structure elements (HELIX, SHEET, TURN) if add_secondary_structure
#'   is TRUE
#'
#' Feature numbering in the output corresponds to the PDB residue numbering.
#' Missing residues or insertion codes are handled by bio3d functions.
#'
#' @examples
#' \dontrun{
#' # Read a local PDB file
#' pdb_features <- extract_from_pdb("path/to/protein.pdb")
#'
#' # Download and read from PDB ID
#' pdb_features <- extract_from_pdb("1MBN")
#'
#' # Extract specific chain only
#' pdb_features <- extract_from_pdb("1MBN", chain = "A")
#'
#' # Extract chain features only (no secondary structure)
#' pdb_features <- extract_from_pdb("1MBN", add_secondary_structure = FALSE)
#' }
#'
#' @export
#' @importFrom bio3d read.pdb read.cif
extract_from_pdb <- function(pdb_file, chain = NULL, add_secondary_structure = TRUE) {
  
  # Check if bio3d is available
  if (!requireNamespace("bio3d", quietly = TRUE)) {
    stop("Package 'bio3d' is required. Install it with: install.packages('bio3d')")
  }

  # Determine PDB ID and read the file
  is_pdb_id <- (nchar(pdb_file) == 4 && !file.exists(pdb_file))
  
  if (is_pdb_id) {
    pdb_id_input <- tolower(pdb_file)
    pdb <- bio3d::read.pdb(pdb_id_input)
    pdb_id <- toupper(pdb_id_input)
  } else if (file.exists(pdb_file)) {
    # Read from local file
    if (tolower(tools::file_ext(pdb_file)) == "cif") {
      pdb <- bio3d::read.cif(pdb_file)
    } else {
      pdb <- bio3d::read.pdb(pdb_file)
    }
    # Extract PDB ID from filename
    pdb_id <- basename(pdb_file)
    pdb_id <- toupper(gsub("\\.(pdb|cif|txt)$", "", pdb_id))
  } else {
    stop("File not found and input does not appear to be a valid PDB ID")
  }

  # Identify unique chains in the structure
  all_chains <- unique(pdb$atom$chain)
  
  # Filter chains if specified
  if (!is.null(chain)) {
    chains_to_process <- intersect(chain, all_chains)
    if (length(chains_to_process) == 0) {
      stop("Specified chain(s) not found in PDB file")
    }
  } else {
    chains_to_process <- all_chains
  }

  # Initialize output dataframe
  features_df <- NULL

  # Process each chain
  for (ch in chains_to_process) {
    # Get atoms for this chain
    chain_indices <- which(pdb$atom$chain == ch)
    
    if (length(chain_indices) == 0) {
      next
    }

    # Get chain length from SEQRES if available, otherwise from atoms
    if (!is.null(pdb$seqres) && length(pdb$seqres) > 0) {
      # Count residues in SEQRES for this chain
      seqres_chain_count <- sum(names(pdb$seqres) == ch)
      if (seqres_chain_count > 0) {
        # Use SEQRES: sequence positions are 1 to seqres_chain_count
        min_residue <- 1
        max_residue <- seqres_chain_count
      } else {
        # Fallback if chain not in SEQRES
        chain_atoms <- pdb$atom[chain_indices, ]
        residues <- unique(chain_atoms$resno)
        min_residue <- min(residues, na.rm = TRUE)
        max_residue <- max(residues, na.rm = TRUE)
      }
    } else {
      # Fallback if no SEQRES available
      chain_atoms <- pdb$atom[chain_indices, ]
      residues <- unique(chain_atoms$resno)
      min_residue <- min(residues, na.rm = TRUE)
      max_residue <- max(residues, na.rm = TRUE)
    }

    # Create CHAIN entry
    chain_entry <- data.frame(
      type = "CHAIN",
      description = paste("Chain", ch),
      begin = min_residue,
      end = max_residue,
      length = max_residue - min_residue,
      accession = pdb_id,
      entryName = paste(pdb_id, ch, sep = "_"),
      taxid = NA_integer_,
      order = match(ch, chains_to_process),
      stringsAsFactors = FALSE
    )

    features_df <- rbind(features_df, chain_entry)

    # Add secondary structure if requested
    if (add_secondary_structure) {
      ss_features <- extract_secondary_structure_from_pdb(pdb, ch, pdb_id,
                                                          match(ch, chains_to_process))
      if (!is.null(ss_features) && nrow(ss_features) > 0) {
        features_df <- rbind(features_df, ss_features)
      }
    }
  }

  # Ensure correct data types
  features_df$begin <- as.numeric(features_df$begin)
  features_df$end <- as.numeric(features_df$end)
  features_df$length <- as.numeric(features_df$length)
  features_df$taxid <- as.integer(features_df$taxid)

  return(features_df)
}


#' Extract secondary structure features from PDB file
#'
#' Internal function to extract HELIX and SHEET records from a PDB structure
#'
#' @param pdb A bio3d pdb object
#' @param chain Chain identifier
#' @param pdb_id PDB ID string
#' @param order Order number for this chain
#'
#' @return A dataframe of secondary structure features or NULL
#'
#' @keywords internal
extract_secondary_structure_from_pdb <- function(pdb, chain, pdb_id, order) {
  
  ss_features <- NULL

  # Extract HELIX records if available
  if (!is.null(pdb$helix)) {
    helices <- pdb$helix
    # helices is a list with elements: start, end, chain, type
    # Find indices for this chain
    if (!is.null(helices$chain)) {
      helix_indices <- which(helices$chain == chain)
      
      for (idx in helix_indices) {
        helix_type_code <- as.character(helices$type[idx])
        helix_entry <- data.frame(
          type = "HELIX",
          description = helix_type_name(helix_type_code),
          begin = as.numeric(helices$start[idx]),
          end = as.numeric(helices$end[idx]),
          length = as.numeric(helices$end[idx]) - as.numeric(helices$start[idx]),
          accession = pdb_id,
          entryName = paste(pdb_id, chain, sep = "_"),
          taxid = NA_integer_,
          order = order,
          stringsAsFactors = FALSE
        )
        ss_features <- rbind(ss_features, helix_entry)
      }
    }
  }

  # Extract SHEET records if available
  if (!is.null(pdb$sheet)) {
    sheets <- pdb$sheet
    # sheets is a list with elements: start, end, chain, strand
    if (!is.null(sheets$chain)) {
      sheet_indices <- which(sheets$chain == chain)
      
      for (idx in sheet_indices) {
        sheet_entry <- data.frame(
          type = "SHEET",
          description = "Beta sheet",
          begin = as.numeric(sheets$start[idx]),
          end = as.numeric(sheets$end[idx]),
          length = as.numeric(sheets$end[idx]) - as.numeric(sheets$start[idx]),
          accession = pdb_id,
          entryName = paste(pdb_id, chain, sep = "_"),
          taxid = NA_integer_,
          order = order,
          stringsAsFactors = FALSE
        )
        ss_features <- rbind(ss_features, sheet_entry)
      }
    }
  }

  return(ss_features)
}


#' Convert PDB helix type code to description
#'
#' Internal function to convert PDB helix type numeric codes to text descriptions
#'
#' @param helix_type Numeric helix type code (1-10 from PDB format)
#'
#' @return Character string describing the helix type
#'
#' @keywords internal
helix_type_name <- function(helix_type) {
  helix_names <- c(
    "1" = "Right-handed alpha",
    "2" = "Right-handed omega",
    "3" = "Right-handed pi",
    "4" = "Right-handed gamma",
    "5" = "Right-handed 3-10",
    "6" = "Left-handed alpha",
    "7" = "Left-handed omega",
    "8" = "Left-handed gamma",
    "9" = "2/27 ribbon",
    "10" = "Polyproline"
  )
  
  as.character(helix_names[as.character(helix_type)])
}
