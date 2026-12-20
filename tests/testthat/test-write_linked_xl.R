context("write linked xl")

test_that("returned df & written out file", {
  wlx <- write_linked_xl(pwy.tab=rcn.f, feat.lst=fl, feat.tab=eztt, name="test_wlx")
  fmls <- xl_formula_text(wlx[,1])
  expect_equal(grep("=HYPERLINK(", fmls, fixed = TRUE), 1:nrow(wlx))
  expect_equal(wlx[,-1], rcn.f)
  expect_equal(fmls[1], '=HYPERLINK("pathways/pwy1.csv","pwy1")')
  expect_true(file.exists("test_wlx/test_wlx.xlsx"))
  expect_true(file.exists("test_wlx/pathways/pwy1.csv"))
  
  expect_silent(wlxr <- read_linked_xl("test_wlx/test_wlx.xlsx"))
  expect_equal(rcn.f, wlxr)
  
  rf <- rcn.f
  rownames(rf)[2] <- paste0(rownames(rf)[2], ".")
  rownames(rf)[3] <- "REACTOME_INHIBITION_OF_THE_PROTEOLYTIC_ACTIVITY_OF_APC_C_REQUIRED_FOR_THE_ONSET_OF_ANAPHASE_BY_MITOTIC_SPINDLE_CHECKPOINT_COMPONENTS"
  fl2 <- fl
  names(fl2)[2:3] <- rownames(rf)[2:3]
  wlx1 <- write_linked_xl(pwy.tab=rf, feat.lst=fl2, feat.tab=eztt, name="test_wlx", pwy.nchar = 100)
  expect_equal(grep("_", xl_formula_text(wlx1[,1])), 2:3)
  expect_true(file.exists("test_wlx/pathways/pwy2_.csv"))
  expect_true(file.exists("test_wlx/pathways/REACTOME_INHIBITION_OF_THE_PROTEOLYTIC_ACTIVITY_OF_APC_C_REQUIRED_FOR_THE_ONSET_OF_ANAPHASE_BY_MITOT.csv"))
  
  expect_silent(wlxr <- read_linked_xl("test_wlx/test_wlx.xlsx"))
  expect_equal(rf, wlxr)
})

teardown({
  unlink("test_wlx", recursive = TRUE)
})

with_dir <- function(code){
  dd <- tempfile("wlx")
  dir.create(dd)
  old <- setwd(dd)
  on.exit({
    setwd(old)
    if (nzchar(dd) && dir.exists(dd)) unlink(dd, recursive = TRUE)
  })
  force(code)
}

test_that("pathways whose names differ only by case have their own files", {
  with_dir({
    pt <- rcn.f
    rownames(pt) <- c("TCA_Cycle", "TCA_cycle", "tca cycle")
    fl2 <- setNames(fl[rownames(rcn.f)], rownames(pt))
    wlx <- write_linked_xl(pwy.tab=pt, feat.lst=fl2, feat.tab=eztt, name="case")
    expect_equal(length(list.files("case/pathways")), 3)
    for (ind in 1:3){
      csv <- sub('.+\\("(.+?)",.+', "\\1", xl_formula_text(wlx[,1])[ind], perl = TRUE)
      expect_setequal(rownames(read.csv(file.path("case", csv), row.names=1)), fl2[[ind]])
    }
    expect_equal(rownames(read_linked_xl("case/case.xlsx")), rownames(pt))
  })
})

test_that("shortened names have their own files", {
  with_dir({
    pt <- rcn.f
    rownames(pt) <- paste0("same_start_", 1:3)
    fl2 <- setNames(fl[rownames(rcn.f)], rownames(pt))
    write_linked_xl(pwy.tab=pt, feat.lst=fl2, feat.tab=eztt, name="short", pwy.nchar=10)
    expect_equal(length(list.files("short/pathways")), 3)
  })
})

test_that("only files that it writes are replaced", {
  with_dir({
    write_linked_xl(pwy.tab=rcn.f, feat.lst=fl, feat.tab=eztt, name="keep")
    writeLines("my notes", "keep/notes.txt")
    # an error doesn't remove anything
    bad <- eztt
    bad$First3.p <- 2
    expect_error(write_linked_xl(pwy.tab=rcn.f, feat.lst=fl, feat.tab=bad, name="keep"))
    expect_equal(length(list.files("keep/pathways")), 3)
    expect_true(file.exists("keep/keep.xlsx"))
    # old pathways are removed
    write_linked_xl(pwy.tab=rcn.f["pwy1",], feat.lst=fl, feat.tab=eztt, name="keep")
    expect_equal(list.files("keep/pathways"), "pwy1.csv")
    expect_equal(readLines("keep/notes.txt"), "my notes")
    expect_equal(nrow(read_linked_xl("keep/keep.xlsx")), 1)
  })
})

test_that("name can be a path", {
  with_dir({
    write_linked_xl(pwy.tab=rcn.f, feat.lst=fl, feat.tab=eztt, name="new/results/res")
    expect_true(file.exists("new/results/res/res.xlsx"))
    expect_equal(length(list.files("new/results/res/pathways")), 3)
  })
})

test_that("p-values missing for a whole gene set", {
  with_dir({
    ft <- eztt
    ft[fl$pwy1, "First3.p"] <- NA
    write_linked_xl(pwy.tab=rcn.f, feat.lst=fl, feat.tab=ft, name="na")
    tab <- read.csv("na/pathways/pwy1.csv", row.names=1)
    expect_equal(rownames(tab), fl$pwy1[order(combine_pvalues(ft[fl$pwy1, c("Last3.p", "Last3vsFirst3.p")]))])
    ft[fl$pwy1, grep("p$", colnames(ft))] <- NA
    write_linked_xl(pwy.tab=rcn.f, feat.lst=fl, feat.tab=ft, name="na")
    expect_equal(rownames(read.csv("na/pathways/pwy1.csv", row.names=1)), fl$pwy1)
  })
})

test_that("long paths", {
  skip_on_os(c("mac", "linux", "solaris"))
  with_dir({
    pt <- rcn.f
    rownames(pt) <- paste0(strrep("x", 190), 1:3)
    fl2 <- setNames(fl[rownames(rcn.f)], rownames(pt))
    name <- file.path(strrep("d", 60), "long")
    wlx <- write_linked_xl(pwy.tab=pt, feat.lst=fl2, feat.tab=eztt, name=name)
    expect_equal(sort(list.files(file.path(name, "pathways"))), sort(paste0(rownames(wlx), ".csv")))
    expect_equal(rownames(read_linked_xl(file.path(name, "long.xlsx"))), rownames(pt))
  })
})

test_that("names with commas, parentheses & quotes are read", {
  with_dir({
    pt <- rcn.f
    rownames(pt) <- c("Valine, Leucine and Isoleucine Degradation", "serine biosynthesis (phosphorylated route)", 
                      '"quoted", (via 24,25-dihydrolanosterol)')
    fl2 <- setNames(fl[rownames(rcn.f)], rownames(pt))
    write_linked_xl(pwy.tab=pt, feat.lst=fl2, feat.tab=eztt, name="chars")
    expect_equal(read_linked_xl("chars/chars.xlsx"), pt)
  })
})
