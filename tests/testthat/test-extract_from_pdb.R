context("extract_from_pdb")

test_that("extract_from_pdb returns correct structure", {
  skip_if_not_installed("bio3d")
  
  # Download a small test PDB file (1MBN - a small protein structure)
  # Using a simple PDB ID that should be reliably available
  pdb_data <- extract_from_pdb("1MB1", add_secondary_structure = FALSE)
  
  # Check the basic structure
  expect_is(pdb_data, "data.frame")
  expect_equal(ncol(pdb_data), 9)
  expect_equal(colnames(pdb_data), 
               c("type", "description", "begin", "end", "length", 
                 "accession", "entryName", "taxid", "order"))
  
  # Should have at least one CHAIN entry
  expect_true(any(pdb_data$type == "CHAIN"))
  
  # Check data types
  expect_is(pdb_data$type, "character")
  expect_is(pdb_data$description, "character")
  expect_is(pdb_data$begin, "numeric")
  expect_is(pdb_data$end, "numeric")
  expect_is(pdb_data$length, "numeric")
  expect_is(pdb_data$accession, "character")
  expect_is(pdb_data$entryName, "character")
  expect_true(is.numeric(pdb_data$order))
})

test_that("extract_from_pdb includes secondary structure when requested", {
  skip_if_not_installed("bio3d")
  
  pdb_data_with_ss <- extract_from_pdb("1MB1", add_secondary_structure = TRUE)
  pdb_data_no_ss <- extract_from_pdb("1MB1", add_secondary_structure = FALSE)
  
  # With secondary structure should have more rows or same (if no SS in file)
  expect_gte(nrow(pdb_data_with_ss), nrow(pdb_data_no_ss))
  
  # Both should have CHAIN entries
  expect_true(any(pdb_data_with_ss$type == "CHAIN"))
  expect_true(any(pdb_data_no_ss$type == "CHAIN"))
})

test_that("extract_from_pdb filters chains correctly", {
  skip_if_not_installed("bio3d")
  
  # Get all chains
  pdb_all <- extract_from_pdb("1MB1")
  
  # Get specific chain if multiple chains exist
  if (length(unique(pdb_all$order)) > 1) {
    pdb_first_chain <- extract_from_pdb("1MB1", chain = "A")
    
    expect_equal(length(unique(pdb_first_chain$order)), 1)
    expect_equal(pdb_first_chain$order[1], 1)
  }
})

test_that("extract_from_pdb raises error for non-existent chain", {
  skip_if_not_installed("bio3d")
  
  expect_error(extract_from_pdb("1MB1", chain = "Z"), 
               "not found")
})

test_that("extract_from_pdb has compatible output with feature_to_dataframe", {
  skip_if_not_installed("bio3d")
  
  pdb_data <- extract_from_pdb("1MB1")
  
  # Load UniProt data for comparison structure
  data("rel_A_features")
  uniprot_data <- extract_feat_acc(rel_A_features)
  uniprot_data$order <- 1
  
  # Compare structure (column names and types)
  expect_equal(colnames(pdb_data), colnames(uniprot_data))
  expect_equal(class(pdb_data), class(uniprot_data))
  
  # Both should have CHAIN type with numeric begin/end
  pdb_chain <- pdb_data[pdb_data$type == "CHAIN", ]
  uniprot_chain <- uniprot_data[uniprot_data$type == "CHAIN", ]
  
  expect_true(is.numeric(pdb_chain$begin))
  expect_true(is.numeric(uniprot_chain$begin))
})
