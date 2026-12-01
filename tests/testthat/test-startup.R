test_that("startup message has a plain fallback", {
  message <- exactt:::.startup_message(use_cli = FALSE)

  expect_match(message, "exactt: It's exact. | Version", fixed = TRUE)
  expect_match(message, as.character(utils::packageVersion("exactt")),
               fixed = TRUE)
  lines <- strsplit(message, "\n", fixed = TRUE)[[1L]]
  expect_identical(lines[2L],
                   'Type citation("exactt") for details on citing this R package.')
})

test_that("styled startup message spells exactt above the slogan and citation", {
  skip_if_not_installed("cli")
  old_options <- options(cli.unicode = TRUE)
  on.exit(options(old_options), add = TRUE)

  message <- exactt:::.startup_message(use_cli = TRUE)
  lines <- strsplit(cli::ansi_strip(message), "\n", fixed = TRUE)[[1L]]
  expect_length(lines, 10L)

  # Represent the light shade and full block as . and # for visual comparison.
  expect_true(all(grepl("^[ \u2591\u2588]+$", lines[1:7], perl = TRUE)))
  art <- chartr("\u2591\u2588", ".#", lines[1:7])
  stems <- paste0(strrep(" ", 47L), ".##       .##")
  expect_identical(trimws(art, which = "right"), c(
    stems,
    stems,
    " .#######  .##    .##  .######    .#######  .######## .########",
    ".##    .##  .##  .##        .##  .##    .##    .##       .##",
    ".#########   .#####    .#######  .##           .##       .##",
    ".##         .##  .##  .##   .##  .##    .##    .##       .##",
    " .#######  .##    .##  .#####.##  .#######      .####     .####"
  ))

  version <- as.character(utils::packageVersion("exactt"))
  expect_match(lines[8L], "^\u2014+It's exact\\. \u2014+ Version ")
  expect_true(endsWith(lines[8L], paste("Version", version)))
  expect_identical(lines[9L], "")
  expect_identical(lines[10L],
                   'Type citation("exactt") for details on citing this R package.')
})

test_that("consoles without Unicode support get the plain startup message", {
  skip_if_not_installed("cli")
  old_options <- options(cli.unicode = FALSE)
  on.exit(options(old_options), add = TRUE)

  expect_identical(exactt:::.startup_message(use_cli = TRUE),
                   exactt:::.startup_message(use_cli = FALSE))
})
