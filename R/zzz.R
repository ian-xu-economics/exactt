# Build the package startup message. The version is read from the installed
# exactt package.
.startup_message <- function(pkg = "exactt",
                                     use_cli = interactive() &&
                                       requireNamespace("cli", quietly = TRUE)) {
  version <- as.character(utils::packageVersion(pkg))
  citation_hint <- sprintf('Type citation("%s") for details on citing this R package.', pkg)
  use_cli <- isTRUE(use_cli) && requireNamespace("cli", quietly = TRUE)

  if (!use_cli || !cli::is_utf8_output()) {
    return(paste0("exactt: It's exact. | Version ", version, "\n", citation_hint))
  }

  blue <- cli::col_blue
  red <- cli::col_red
  # Each dot is a light shade and each hash a full block in the rendered art.
  art_rows <- c(
    "                                               .##       .##",
    "                                               .##       .##",
    " .#######  .##    .##  .######    .#######  .######## .########",
    ".##    .##  .##  .##        .##  .##    .##    .##       .##",
    ".#########   .#####    .#######  .##           .##       .##",
    ".##         .##  .##  .##   .##  .##    .##    .##       .##",
    " .#######  .##    .##  .#####.##  .#######      .####     .####"
  )
  art_rows <- gsub(".", "\u2591", art_rows, fixed = TRUE)
  art_rows <- gsub("#", "\u2588", art_rows, fixed = TRUE)
  last_t_column <- 55L
  ascii_art <- paste0(
    blue(substr(art_rows, 1L, last_t_column - 1L)),
    red(substring(art_rows, last_t_column)),
    collapse = "\n"
  )

  tagline_text <- "It's exact."
  tagline <- paste0(strrep("\u2014", 13L), "It's ", red("exact"), ".")
  bar_width <- max(8L, 40L - nchar(tagline_text) - nchar(version))

  blue(paste0(
    ascii_art,
    "\n",
    tagline,
    " ",
    paste(rep("\u2014", bar_width), collapse = ""),
    " Version ",
    version,
    "\n",
    "\n",
    citation_hint
  ))
}

# Display the startup message only for interactive attaches, not during checks.
.onAttach <- function(libname, pkgname) {
  if (interactive() && identical(Sys.getenv("R_TESTS"), "")) {
    packageStartupMessage(.startup_message(pkg = pkgname))
  }
}
