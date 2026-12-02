context("get_features")

test_that("get_features requests each accession in input order", {
  urls <- character()
  local_mocked_bindings(
    GET = function(url, ...) {
      urls <<- c(urls, url)
      accession <- sub("\\.json$", "", basename(url))
      status <- if (accession == "BAD") 404L else 200L
      structure(list(
        url = url, status_code = status,
        headers = list("content-type" = "application/json"),
        content = charToRaw(paste0('{"primaryAccession":"', accession, '"}'))
      ), class = "response")
    },
    .package = "httr"
  )

  entries <- get_features(c(" Q04206  Q01201 ", "Q04864"))
  expect_equal(vapply(entries, function(x) x$primaryAccession, character(1)),
               c("Q04206", "Q01201", "Q04864"))
  expect_equal(urls, paste0("https://rest.uniprot.org/uniprotkb/",
                            c("Q04206", "Q01201", "Q04864"), ".json"))
  expect_length(get_features("Q04206"), 1)
  expect_error(get_features("BAD"), "BAD")
})

test_that("get_features rejects missing or invalid input", {
  expect_error(get_features("  "), "at least one accession")
  expect_error(get_features(character()), "at least one accession")
  expect_error(get_features(c("Q04206", NA_character_)), "without NA")
  expect_error(get_features(123), "character vector")
})
