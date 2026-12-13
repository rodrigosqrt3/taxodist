clean <- function(x, ...) taxo_clean_names(x, ...)

test_that("authorship, years and parentheses are removed", {
  out <- clean(c("Panthera leo (Linnaeus, 1758)", "Quercus robur L.",
                 "Canis lupus Linnaeus, 1758", "Rosa canina ex Smith in Jones",
                 "Acer (Sect. Acer) campestre"))
  expect_identical(out$name, c("Panthera leo", "Quercus robur", "Canis lupus",
                               "Rosa canina", "Acer campestre"))
  expect_true(all(out$rank == "species"))
  expect_true(all(out$changed))
  expect_match(out$note[[2]], "authorship removed")
  expect_match(out$note[[1]], "parenthesised text removed")
})

test_that("open nomenclature and bare genera give the genus", {
  out <- clean(c("Carex sp.", "Carex spp.", "Carex sp.1", "Carex indet.", "Carex",
                 "Carex Linnaeus"))
  expect_identical(out$name, rep("Carex", 6))
  expect_true(all(out$rank == "genus"))
  expect_match(out$note[[1]], "open nomenclature")
  expect_match(out$note[[5]], "genus only")
  expect_identical(out$changed, c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE))
  expect_identical(out$note[[5]], "genus only")
})

test_that("qualifiers, hybrid signs, underscores and case are handled", {
  out <- clean(c("Rana cf. temporaria", "Rana aff temporaria", "Rana temporaria?",
                 "Mentha x piperita", "Mentha × piperita", "×Triticosecale rimpaui",
                 "homo_sapiens", "  PANTHERA   LEO  "))
  expect_identical(out$name, c(rep("Rana temporaria", 3), "Mentha piperita", "Mentha piperita",
                               "Triticosecale rimpaui", "Homo sapiens", "Panthera leo"))
  expect_match(out$note[[1]], "qualifier removed")
  expect_match(out$note[[4]], "hybrid sign removed")
  expect_match(out$note[[7]], "underscores replaced")
  expect_match(out$note[[7]], "case fixed")
})

test_that("infraspecific parts follow the level", {
  x <- c("Salix alba var. vitellina", "Homo sapiens sapiens", "Salix alba subsp. alba (L.) Jones")
  expect_identical(clean(x)$name, c("Salix alba", "Homo sapiens", "Salix alba"))
  expect_match(clean(x)$note[[1]], "infraspecific part dropped")
  out <- clean(x, level = "infraspecific")
  expect_identical(out$name, c("Salix alba vitellina", "Homo sapiens sapiens", "Salix alba alba"))
  expect_true(all(out$rank == "infraspecific"))
  expect_identical(clean("Salix alba", level = "infraspecific")$rank, "species")
  genus <- clean(c("Salix alba", "Salix sp."), level = "genus")
  expect_identical(genus$name, c("Salix", "Salix"))
  expect_match(genus$note[[1]], "reduced to the genus")
})

test_that("empty and unusable names give NA", {
  out <- clean(c(NA, "", "   ", "123", "()", "x", "cf."))
  expect_identical(out$name, rep(NA_character_, 7))
  expect_identical(out$note[1:5], c("empty", "empty", "empty", "no genus", "no genus"))
  expect_identical(out$note[[7]], "qualifier removed; no genus")
  expect_false(out$changed[[1]])
  expect_identical(clean(character())$name, character())
  expect_error(clean(1), "character vector")
  expect_error(clean("a", level = "family"), "should be one of")
})

test_that("a clean name is returned unchanged", {
  out <- clean(c("Homo sapiens", "Pan"))
  expect_false(any(out$changed))
  expect_identical(out$note, c("", "genus only"))
})

test_that("trailing commas and a leading hybrid sign are handled", {
  out <- taxo_clean_names(c("Canis lupus, Linnaeus 1758", "\u00d7 Festulolium", "\u00d7Festulolium"))
  expect_identical(out$name, c("Canis lupus", "Festulolium", "Festulolium"))
  expect_identical(out$note[2:3], rep("hybrid sign removed; genus only", 2))
  expect_identical(taxo_clean_names("; ,")$note, "empty")
})

test_that("odd spaces, leading brackets and lone markers are handled", {
  out <- taxo_clean_names(c("Aus\u00a0bus", "Aus bus\u00a0L.", "\u00a0", "Aus\u2009bus", "(Aus) bus",
                            "[Aus] bus", "x", "sp.", "Aus X bus", "Aus bus X cus"))
  expect_identical(out$name, c("Aus bus", "Aus bus", NA, "Aus bus", NA, NA, NA, NA, "Aus bus", "Aus bus"))
  expect_identical(out$note[[3]], "empty")
  expect_identical(out$note[[5]], "no genus")
  expect_match(out$note[[9]], "hybrid sign removed")
})

test_that("markup, abbreviated genera, capitalised epithets and a leading x are handled", {
  out <- taxo_clean_names(c("*Homo sapiens*", "H. sapiens", "H sapiens", "Homo Sapiens",
                            "x Festulolium", "X Festulolium"))
  # A capitalised second word is read as authorship ("Carex Linnaeus").
  expect_identical(out$name, c("Homo sapiens", NA, NA, "Homo", "Festulolium", "Festulolium"))
  expect_identical(out$note[[1]], "markup removed")
  expect_identical(out$note[[2]], "abbreviated genus")
  expect_match(out$note[[4]], "authorship removed")
  expect_match(out$note[[5]], "hybrid sign removed")
  expect_identical(out$rank[[1]], "species")
})