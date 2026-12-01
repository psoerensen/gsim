testthat::test_that("shared simulation workflow validates recipes without changing caller RNG", {
  set.seed(338);before<-.Random.seed
  bad<-list(schema="gsim.simulation/v1",inputs=list(),traits=c("t1","t2"))
  testthat::expect_error(gsim_simulate(bad,tempfile()),"inputs")
  bad$unexpected<-TRUE
  testthat::expect_error(gsim_simulate(bad,tempfile()),"schema|unknown")
  testthat::expect_true(is.function(gsim_simulate))
  testthat::expect_identical(before,.Random.seed)
})


test_that("prepared Gaussian simulation shares deterministic draws and checks", {
  root <- tempfile("gsim-gaussian-"); dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  binary <- function(name, x) {
    f <- file(file.path(root, name), "wb"); on.exit(close(f))
    writeBin(charToRaw("GSVEC001"), f)
    writeBin(as.integer(length(x)), f, size = 4L, endian = "little")
    writeBin(as.raw(rep(0, 4)), f)
    writeBin(as.double(x), f, size = 8L, endian = "little")
  }
  binary("K.bin", 2); binary("T.bin", c(0, 1))
  binary("mean.bin", c(1, 0)); binary("D.bin", c(1, 1))
  binary("R.bin", .7)
  writeLines(c("GSIM_GAUSSIAN_LABELS 1", '"r1" "t1" "id1"'), file.path(root, "labels.txt"))
  writeLines("{}", file.path(root, "provenance.json"))
  writeLines(c("GSIM_GAUSSIAN_INPUTS 1", 'latent_dimension "1"',
    'coefficient_dimension "2"', 'primary_dimension "2"', 'record_count "1"',
    'prior_covariance "K.bin"', 'coefficient_projection "T.bin"',
    'coefficient_mean "mean.bin"', 'record_design "D.bin"',
    'residual_covariance "R.bin"', 'record_labels "labels.txt"',
    'provenance "provenance.json"'), file.path(root, "spec.txt"))
  recipe <- list(schema = "gsim.gaussian_model/v1",
    inputs = list(specification = "spec.txt"), seed = 4401)
  set.seed(81); before <- .Random.seed
  gsim_simulate(recipe, file.path(root, "out"), base_directory = root)
  expect_identical(.Random.seed, before)
  b <- read.csv(file.path(root, "out", "coefficients.csv"))$value
  z <- read.csv(file.path(root, "out", "latent_innovations.csv"))$standard_normal
  e <- read.csv(file.path(root, "out", "residual_innovations.csv"))$standard_normal
  y <- read.csv(file.path(root, "out", "record_truth.csv"))$phenotype
  expect_equal(b, c(1, sqrt(2) * z), tolerance = 1e-14)
  expect_equal(y, sum(b) + sqrt(.7) * e, tolerance = 1e-14)
  expect_error(gsim_simulate(recipe, file.path(root, "out"), root), "existing")
  recipe$maximum_memory_bytes <- 1
  expect_error(gsim_simulate(recipe, file.path(root, "bad"), root), "memory")
  expect_false(dir.exists(file.path(root, "bad")))
  recipe$maximum_memory_bytes <- NULL; binary("K.bin", NaN)
  expect_error(gsim_simulate(recipe, file.path(root, "nonfinite"), root), "nonfinite")
})

test_that("marker dominance is reproducible and leaves additive and residual truth intact", {
  root <- tempfile("gsim-dominance-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  write_lf <- function(lines, path) {
    stream <- file(path, "wb")
    on.exit(close(stream))
    writeLines(lines, stream)
  }
  write_lf(c("F\ta\t0\t0\t1\t-9", "F\tb\t0\t0\t2\t-9",
               "F\tc\ta\tb\t1\t-9", "F\td\ta\tb\t2\t-9"),
             file.path(root, "pedigree.fam"))
  write_lf(c("1\tm1\t0\t1000\tA\tG", "1\tm2\t1\t2000\tA\tG",
               "1\tm3\t2\t3000\tA\tG"), file.path(root, "variants.bim"))
  write_lf(c("a 010 111", "b 001 100"), file.path(root, "founders.txt"))
  write_lf(c("m1 .2 .1", "m2 .3 -.1", "m3 -.2 .1"), file.path(root, "effects.txt"))
  recipe <- list(schema = "gsim.simulation/v1", traits = c("t1", "t2"),
    inputs = list(pedigree = "pedigree.fam", variants = "variants.bim",
                  founders = "founders.txt", effects = "effects.txt"),
    seed = 814, records_per_individual = 2L)
  set.seed(20); before <- .Random.seed
  gsim_simulate(recipe, file.path(root, "baseline"), root)
  recipe$dominance_covariance <- matrix(c(.4, .1, .1, .5), 2)
  recipe$dominance_ridge <- .05
  gsim_simulate(recipe, file.path(root, "dominance"), root)
  gsim_simulate(recipe, file.path(root, "replay"), root)
  expect_identical(before, .Random.seed)
  read <- function(folder, file) read.csv(file.path(root, folder, file))
  a <- read("baseline", "record_truth.csv")
  b <- read("dominance", "record_truth.csv")
  expect_equal(b$phenotype - a$phenotype, b$dominance, tolerance = 1e-14)
  expect_true(any(abs(b$dominance) > .01))
  expect_identical(b[names(a)[names(a) != "phenotype"]], a[names(a) != "phenotype"])
  truth <- read("dominance", "true_dominance.csv")
  expect_identical(truth, read("replay", "true_dominance.csv"))
  expect_equal(b$dominance, truth$true_dominance[match(paste(b$animal, b$trait),
    paste(truth$animal, truth$trait))])
  expect_identical(read("baseline", "true_breeding_values.csv"),
                   read("dominance", "true_breeding_values.csv"))
  recipe$dominance_covariance <- NULL
  expect_error(gsim_simulate(recipe, file.path(root, "bad"), root), "requires dominance_covariance")
})
