source_script("plots", "style.R")
source_script("plots", "tables.R")
source_script("plots", "tree.R")
source_script("plots", "pages.R")

NEWICK <- paste0(
  "((Homo_sapiens:0.1,'Mus musculus':0.2)Euarchontoglires:0.5,",
  "(Bat_a,Bat_b)Chiroptera);"
)
SPECIES <- c("Homo_sapiens", "Mus_musculus", "Bat_a", "Bat_b")
NAMES <- c("Homo sapiens", "Mus musculus", "Bat a", "Bat b")

test_that("a Newick tree is read into nodes with their parents and labels", {
  tree <- parse_newick(NEWICK)
  expect_equal(nrow(tree), 7)
  expect_equal(tree$parent, c(0, 1, 2, 2, 1, 5, 5))
  labels <- c(
    "", "Euarchontoglires", "Homo_sapiens", "Mus musculus",
    "Chiroptera", "Bat_a", "Bat_b"
  )
  expect_equal(tree$label, labels)
})

test_that("a single-species tree and a tree without names are read", {
  expect_equal(parse_newick("(A);")$label, c("", "A"))
  expect_equal(parse_newick("((A,B),C);")$parent, c(0, 1, 2, 2, 1))
})

test_that("tips take their species' row and inner nodes sit between their children", {
  placed <- tree_positions(parse_newick(NEWICK), SPECIES, NAMES)
  y <- stats::setNames(placed$y, placed$label)
  tips <- c("Homo_sapiens", "Mus musculus", "Bat_a", "Bat_b")
  expect_equal(unname(y[tips]), c(4, 3, 2, 1))
  expect_equal(unname(y["Euarchontoglires"]), 3.5)
  expect_equal(unname(y["Chiroptera"]), 1.5)
  expect_equal(placed$y[placed$parent == 0], 2.5)
  expect_equal(placed$x[placed$label == "Chiroptera"], -1)
  expect_equal(placed$x[placed$parent == 0], -2)
})

test_that("tips that are not configured species are left out with their branches", {
  tree <- parse_newick(
    "((Homo_sapiens,Pan_troglodytes),(Gallus_gallus,Danio_rerio),Bat_a);"
  )
  placed <- tree_positions(tree, c("Homo_sapiens", "Bat_a"), c("Homo sapiens", "Bat a"))
  expect_setequal(placed$label[placed$label != ""], c("Homo_sapiens", "Bat_a"))
  expect_equal(nrow(placed), 4) # root, the clade leading to human, and two tips
})

test_that("the drawing joins every node to its parent and spans each inner node", {
  placed <- tree_positions(parse_newick(NEWICK), SPECIES, NAMES)
  pieces <- tree_segments(placed)
  horizontal <- pieces[pieces$y == pieces$yend, ]
  vertical <- pieces[pieces$x == pieces$xend & pieces$y != pieces$yend, ]
  expect_equal(nrow(horizontal), 6) # every node but the root
  expect_equal(nrow(vertical), 3) # the root and the two clades
  expect_true(all(c(1, 2, 3, 4) %in% horizontal$y))
})

test_that("the tree page draws, with species the tree lacks named beneath it", {
  skip_if_not(capabilities("cairo"))
  layout <- list(
    species = c(SPECIES, "Extra_one"), species_names = c(NAMES, "Extra one"),
    tree = parse_newick(NEWICK)
  )
  drawn <- page_species_tree(layout)
  expect_s3_class(drawn$plot, "ggplot")
  expect_match(drawn$plot$labels$caption, "Extra one")
  expect_no_error(write_pdf(list(drawn), tempfile(fileext = ".pdf")))
})
