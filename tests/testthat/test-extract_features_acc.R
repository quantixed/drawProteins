# trying to write some tests for my draw_proteins package
# my best schematic as of 20170630 only uses two functions
# extract_feat_acc
# and the phosphosite extraction function.

# the extract_feat_acc function works inside a loop which is NOT great.

# it works with multiple accession numbers and with one I think?


# write function to do unit tests with is extract_feat_acc
context("features_to_dataframe")

test_that("features_to_dataframe",{

  # load data from the package
  data("rel_json")
  # data for Rel A only
  rel_json %>%
    drawProteins::feature_to_dataframe() ->
    rel_data
  expect_is(rel_data, "data.frame")
  expect_equal(nrow(rel_data), 75)
  expect_equal(ncol(rel_data), 9)

  # load data from the package
  data("five_rel_list")
  # five_rel_list was created 20170818 using this code:
  # "Q04206 Q01201 Q04864 P19838 Q00653" %>%
  #   drawProteins::get_features() ->
  #   five_rel_list

  prot_data <- feature_to_dataframe(five_rel_list)

  expect_is(prot_data, "data.frame")

  # ncol at this point 9
  expect_equal(ncol(prot_data), 9)   # exact for sample data

  expect_equal(nrow(prot_data), 319)  # exact for sample data
  expect_match(prot_data[1,1], "CHAIN") # first element should be "CHAIN"
  expect_match(colnames(prot_data)[3], "begin") # 3rd column name is begin
  expect_match(colnames(prot_data)[4], "end") # 4th column name is end
  expect_match(colnames(prot_data)[5], "length") # 5th column name is length
  expect_match(colnames(prot_data)[6], "accession") # 6th col name - accession
  expect_match(colnames(prot_data)[7], "entryName") # 7th col name is entryName
  expect_match(colnames(prot_data)[8], "taxid") # 8th column name is taxid
  expect_match(colnames(prot_data)[9], "order") # 9th column name is order

})


# write function to do unit tests with is extract_feat_acc
context("extract_feat_acc")

test_that("extract_feat_acc works to give ",{

  # load data from the package - should I move it into the test folder
  data("rel_A_features")  # this is object created from whole Uniprot GET
  # creates JSON object  in the environment.
  # it's the json data for Q04206 - for the transcription factor RelA

  # Nice simple test
  res <- extract_feat_acc(rel_A_features)

  expect_is(res, "data.frame") # generic

  # ncol at this point only 8 as order is added later.
  expect_equal(ncol(res), 8)   # exact for sample data

  expect_equal(nrow(res), 75)  # exact for sample data
  expect_match(res[1,1], "CHAIN") # first element should be "CHAIN"
  expect_match(colnames(res)[3], "begin") # 3rd column name is begin
  expect_match(colnames(res)[4], "end") # 4th column name is end
  expect_match(colnames(res)[6], "accession") # 6th column name is accession

  # need to add tests to check structure is going to work for plotting...

})

test_that("current UniProt entries produce plotting-compatible features", {
  entry <- list(
    primaryAccession = "Q04206", uniProtkbId = "TF65_HUMAN",
    organism = list(taxonId = 9606), sequence = list(value = "ABCDE"),
    features = list(
      list(type = "Chain", description = "Protein",
           location = list(start = list(value = 1, modifier = "EXACT"),
                           end = list(value = 5, modifier = "EXACT"))),
      list(type = "Domain", description = "Domain",
           location = list(start = list(value = 2, modifier = "EXACT"),
                           end = list(value = 4, modifier = "EXACT"))),
      list(type = "Modified residue", description = "Phosphoserine",
           location = list(start = list(value = 3, modifier = "EXACT"),
                           end = list(value = 3, modifier = "EXACT")))
    )
  )
  result <- feature_to_dataframe(list(entry, entry))
  expect_equal(result$type, rep(c("CHAIN", "DOMAIN", "MOD_RES"), 2))
  expect_equal(result$begin, rep(c(1, 2, 3), 2))
  expect_equal(result$end, rep(c(5, 4, 3), 2))
  expect_equal(result$accession, rep("Q04206", 6))
  expect_equal(result$entryName, rep("TF65_HUMAN", 6))
  expect_equal(result$taxid, rep(9606, 6))
  expect_equal(result$order, rep(1:2, each = 3))
  expect_equal(nrow(phospho_site_info(result)), 2)

  entry$features <- list()
  chain <- extract_feat_acc(entry)
  expect_equal(chain$type, "CHAIN")
  expect_equal(chain$end, 5)
})

test_that("uncertain positions and unknown types are surfaced", {
  entry <- list(
    primaryAccession = "Q04206", uniProtkbId = "TF65_HUMAN",
    organism = list(taxonId = 9606), sequence = list(value = "ABCDE"),
    features = list(list(
      type = "Domain",
      location = list(start = list(modifier = "UNKNOWN"),
                      end = list(value = 4, modifier = "UNCERTAIN"))
    ))
  )
  expect_warning(result <- extract_feat_acc(entry), "Uncertain feature positions")
  expect_equal(result$type, c("DOMAIN", "CHAIN"))
  expect_true(is.na(result$begin[1]))
  expect_equal(result$end[1], 4)

  entry$features[[1]]$type <- "Future type"
  entry$features[[1]]$location$start <- list(value = 1, modifier = "EXACT")
  entry$features[[1]]$location$end$modifier <- "EXACT"
  expect_warning(result <- extract_feat_acc(entry), "Unrecognized UniProt feature types")
  expect_equal(result$type, c("Future type", "CHAIN"))
})



# write function to do unit tests with is extract_names
context("extract_names")

test_that("extract_names",{

  # load data from the package
  data("protein_json")
  prot_names <- extract_names(protein_json)

  expect_is(prot_names, "list")
  expect_equal(length(prot_names), 6)   # exact for sample data
  expect_equal(prot_names$accession, "Q04206")
  expect_equal(prot_names$name, "TF65_HUMAN")
  expect_equal(prot_names$protein.recommendedName.fullName,
                              "Transcription factor p65")
  expect_equal(prot_names$gene.name.primary, "RELA")
  expect_equal(prot_names$gene.name.synonym, "NFKB3")
  expect_equal(prot_names$organism.name.scientific, "Homo sapiens")
})
