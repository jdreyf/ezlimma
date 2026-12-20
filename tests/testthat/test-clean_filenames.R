context("clean filenames")

test_that("clean filenames", {
  expect_equal(clean_filenames("a"), "a")
  expect_equal(clean_filenames("."), "_")
  nm.test <- c("~", "`", "sulfate/sulfite met", "hi**", "hellohello", "hello world.", "CON", "coM2", "con.", "CON", "CON")
  res <- clean_filenames(nm.test)
  expect_false(any(duplicated(res)))
  expect_equal(res, c('_', '__', 'sulfate_sulfite_met', 'hi__', 'hellohello', "hello_world_",
                      'CON_', 'coM2_', 'con_', 'CON__', 'CON___'))
  
  # long nms
  nm <- "REACTOME_INHIBITION_OF_THE_PROTEOLYTIC_ACTIVITY_OF_APC_C_REQUIRED_FOR_THE_ONSET_OF_ANAPHASE_BY_MITOTIC_SPINDLE_CHECKPOINT_COMPONENTS"
  expect_equal(nchar(clean_filenames(nm, nm.nchar = 100)), 100)
})

test_that("names stay unique after they're shortened", {
  nm <- c("abcdef1", "abcdef2", "abcdeg", "xyz", "abc_2")
  res <- clean_filenames(nm, nm.nchar = 5)
  expect_equal(res[c(1, 4, 5)], c("abcde", "xyz", "abc_2"))
  expect_false(any(duplicated(res)))
  expect_true(all(nchar(res) <= 5))
  many <- clean_filenames(paste0("long_name_", 1:300), nm.nchar = 8)
  expect_false(any(duplicated(many)))
  expect_true(all(nchar(many) <= 8))
  # "." at the new end
  expect_equal(clean_filenames("ab.cd", nm.nchar = 3), "ab_")
  expect_error(clean_filenames(c("ab", "ac"), nm.nchar = 1), "too small")
})

test_that("names that differ only by case", {
  nm <- c("TCA_Cycle", "TCA_cycle", "tca_cycle", "other")
  expect_equal(clean_filenames(nm), nm)
  res <- clean_filenames(nm, ignore.case = TRUE)
  expect_equal(res[c(1, 4)], nm[c(1, 4)])
  expect_false(any(duplicated(tolower(res))))
})
