# prepare_species_data -------

#' Prepare Species Occurrence Data for Species Distribution Modelling using OneSDM
#'
#' @description Prepares species occurrence data from one or more sources —
#'    GBIF, EASIN, and user-provided data sets — for species distribution modelling.
#'    Handles data retrieval, validation, integration, and rasterisation, with optional
#'   exclusion of geographic areas and filtering of spatial outliers.
#'   Internally, delegates data retrieval and processing to [prepare_gbif_data()],
#'   [prepare_easin_data()], and [prepare_user_data()].
#'
#' @param gbif_ids (character) Vector of one or more GBIF (COL XR) taxon keys.
#'   Data for multiple keys are combined. If `NULL` (default),
#'   keys are retrieved from the `onesdm_gbif_ids` option.
#' @param easin_ids (character) Vector of one or more EASIN IDs,
#'   each starting with "R" followed by five digits (e.g., "R00544"). IDs can
#'   be obtained by searching for a taxon name on the
#'   [EASIN website](https://easin.jrc.ec.europa.eu/spexplorer/search/)
#'   by searching for a taxon name. Data for multiple IDs are combined.
#'   If `NULL` (default), IDs are retrieved from the `onesdm_easin_ids` option.
#' @param coordinates (data.frame or matrix) Two-column object
#'   containing longitude and latitude values. If `NULL`, coordinates are retrieved
#'   from `onesdm_coordinates` option.
#' @param model_dir (character) Directory for saving model outputs.
#'   A `data` subdirectory is created automatically to store raw and processed data.
#'   If `NULL` (default), path is retrieved from the `onesdm_model_dir` option.
#'   \strong{Required}.
#' @param climate_dir (character) Directory containing climate data files.
#'   Used to load mask layers matching the specified resolution. Can also be set
#'   via the `onesdm_climate_dir` option. Defaults to `NULL`.
#' @param resolution (numeric) Spatial resolution for data preparation.
#'   Accepted values are 5, 10, and 20, corresponding to approximately
#'   5, 10, and 20 km (2.5, 5, and 10 arc-minutes), respectively. Can also be
#'   set via the `onesdm_resolution` option. Defaults to `NULL`. \strong{Required}.
#' @param exclude_extents (list) List of `SpatExtent` objects defining
#'   geographic areas to exclude, created using [terra::ext()]. Defaults to an empty
#'   list (no areas excluded). Can also be set via the `onesdm_exclude_extents` option.
#' @param species_name (character) Species name used to label outputs, such
#'   as maps. Does not affect data retrieval from GBIF or EASIN. Can also be
#'   set via the `onesdm_species_name` option. Defaults to `"species"`.
#' @param outlier_dist_km (numeric) Distance threshold (kilometres) for identifying
#'   spatial outliers. If `0L` (default), outlier detection and filtering are
#'   disabled. Can also be set via the `onesdm_outlier_dist_km`
#'   option. See [ecokit::nearest_dist_sf()] for details.
#' @param outlier_resolution (numeric) Spatial resolution (degrees) for
#'   outlier detection. Only used when `outlier_dist_km` is greater than zero.
#'   Can also be set via the `onesdm_outlier_resolution`
#'   option. Defaults to `0.125`. See [ecokit::nearest_dist_sf()] for details.
#' @param outlier_n_cores (integer) Number of CPU cores for parallel outlier
#'   detection. Only used when `outlier_dist_km` is greater than zero. Can also be set
#'   via the `onesdm_outlier_n_cores` option. Defaults to `6L`.
#' @param plot_distribution (logical) If `TRUE` (default), generates and saves
#'   JPEG map of the final species distribution. Can also be set via the
#'   `onesdm_plot_distribution` option.
#' @param verbose (logical) If `TRUE` (default), prints progress messages during
#'   execution. Can also be set via the `onesdm_verbose` option.
#' @param overwrite (logical) If `TRUE`, re-processes the merged occurrence data
#'   and raster even when the final raster already exists. This does not force
#'   the GBIF or EASIN download helpers to refresh their own caches; configure
#'   `onesdm_gbif_overwrite` and `onesdm_easin_overwrite` for that. Defaults to
#'   `FALSE` and can also be set via `onesdm_species_data_overwrite`.
#'
#' @details
#' The function performs the following steps:
#'  - Validates input parameters.
#'  - Retrieves species occurrences from from GBIF, EASIN, and user-provided
#'    data using [prepare_gbif_data], [prepare_easin_data], and [prepare_user_data].
#'    - At least one of `easin_ids`, `gbif_ids`, or `coordinates` must be
#'       provided.
#'    - Not all arguments of these functions are exposed by this wrapper.
#'     Use the corresponding options or consult individual function
#'     documentation for additional configuration.
#'  - Merges occurrence data from all sources.
#'  - Optionally removes spatial outliers based on nearest neighbour distances.
#'  - Rasterises occurrence data at the specified spatial resolution.
#'  - Excludes specified geographic areas if `exclude_extents` is provided.
#'  - Generates visualisations if requested.
#'    - Maps rasterised species distribution overlaid on a world map.
#'    - Highlights excluded areas (`exclude_extents`) in red.
#'    - Highlights GBIF retrieval boundaries, if specified via the
#'        `onesdm_gbif_boundaries` option for [prepare_gbif_data()], in green.
#'    - Saves processed data.
#'  - Supports global configuration of default arguments via [base::options()]
#'   at the beginning of an R session, avoiding repeated specification in
#'   function calls.
#'    - Available options and corresponding arguments:
#'      - `onesdm_easin_ids`: `easin_ids`
#'      - `onesdm_gbif_ids`: `gbif_ids`
#'      - `onesdm_coordinates`: `coordinates`
#'      - `onesdm_model_dir`: `model_dir`
#'      - `onesdm_climate_dir`: `climate_dir`
#'      - `onesdm_resolution`: `resolution`
#'      - `onesdm_verbose`: `verbose`
#'      - `onesdm_exclude_extents`: `exclude_extents`
#'      - `onesdm_species_name`: `species_name`
#'      - `onesdm_outlier_dist_km`: `outlier_dist_km`
#'      - `onesdm_outlier_resolution`: `outlier_resolution`
#'      - `onesdm_outlier_n_cores`: `outlier_n_cores`
#'      - `onesdm_plot_distribution`: `plot_distribution`.
#'    - These options supplement those used by the internal functions.
#'
#' @return Invisibly returns path to the final processed species distribution
#'   raster (`species_data_r_<resolution>_km_PA.tif`) in the `data`
#'   subdirectory of `model_dir`.
#'
#' @examples
#' \dontrun{
#' options(
#'   onesdm_gbif_verbose = TRUE,
#'   onesdm_start_year = 1990L,
#'   onesdm_gbif_overwrite = FALSE,
#'   onesdm_gbif_boundaries = c(-170L, 170L, -80L, 80L),
#'   onesdm_gbif_max_uncertainty = 5L)
#'
#' prepare_species_data(
#'   easin_ids = "R00042", gbif_ids = "7F977", coordinates = NULL,
#'   model_dir = "test/Acacia_karroo", climate_dir = "test/climate_data",
#'   resolution = 10L, verbose = TRUE,
#'   exclude_extents = list(terra::ext(110, 180, -50, -10)),
#'   species_name = "Acacia_karroo",
#'   outlier_dist_km = 200L, outlier_resolution = 0.25, outlier_n_cores = 4L)
#' }
#'
#' @export
#' @author Ahmed El-Gabbas, Maryna Golivets

prepare_species_data <- function(
  gbif_ids = NULL,
  easin_ids = NULL,
  coordinates = NULL,
  model_dir = NULL,
  climate_dir = NULL,
  resolution = NULL,
  verbose = TRUE,
  exclude_extents = list(),
  species_name = "species",
  outlier_dist_km = 0L,
  outlier_resolution = 0.125,
  outlier_n_cores = 6L,
  plot_distribution = TRUE
) {
  valid <- xmin <- xmax <- ymin <- ymax <- nearest_dist <- value <- NULL

  # ---------------------------------------------------------------------------
  # Arguments from options
  # ---------------------------------------------------------------------------

  gbif_ids <- ecokit::assign_from_options(
    gbif_ids,
    "onesdm_gbif_ids",
    "character",
    allow_null = TRUE
  )
  easin_ids <- ecokit::assign_from_options(
    easin_ids,
    "onesdm_easin_ids",
    "character",
    allow_null = TRUE
  )
  coordinates <- ecokit::assign_from_options(
    coordinates,
    "onesdm_coordinates",
    c("data.frame", "matrix"),
    allow_null = TRUE
  )
  model_dir <- ecokit::assign_from_options(
    model_dir,
    "onesdm_model_dir",
    "character"
  )
  climate_dir <- ecokit::assign_from_options(
    climate_dir,
    "onesdm_climate_dir",
    "character"
  )
  resolution <- ecokit::assign_from_options(
    resolution,
    "onesdm_resolution",
    c("numeric", "integer")
  )
  verbose <- ecokit::assign_from_options(
    verbose,
    "onesdm_verbose",
    "logical"
  )
  exclude_extents <- ecokit::assign_from_options(
    exclude_extents,
    "onesdm_exclude_extents",
    "list"
  )
  species_name <- ecokit::assign_from_options(
    species_name,
    "onesdm_species_name",
    "character"
  )
  outlier_dist_km <- ecokit::assign_from_options(
    outlier_dist_km,
    "onesdm_outlier_dist_km",
    c("numeric", "integer")
  )
  outlier_resolution <- ecokit::assign_from_options(
    outlier_resolution,
    "onesdm_outlier_resolution",
    c("numeric", "integer")
  )
  outlier_n_cores <- ecokit::assign_from_options(
    outlier_n_cores,
    "onesdm_outlier_n_cores",
    c("numeric", "integer")
  )
  plot_distribution <- ecokit::assign_from_options(
    plot_distribution,
    "onesdm_plot_distribution",
    "logical"
  )

  overwrite <- ecokit::assign_from_options(
    overwrite,
    "onesdm_species_data_overwrite",
    "logical"
  )

  if (length(gbif_ids) == 0L) {
    gbif_ids <- NULL
  }
  if (length(easin_ids) == 0L) {
    easin_ids <- NULL
  }

  # ---------------------------------------------------------------------------
  # Packages
  # ---------------------------------------------------------------------------

  if (outlier_dist_km > 0L) {
    ecokit::check_packages("nngeo")
  }
  if (plot_distribution) {
    ecokit::check_packages(c("rworldmap", "tidyterra", "ragg"))
  }

  # ---------------------------------------------------------------------------
  # Validate arguments & packages
  # ---------------------------------------------------------------------------

  if (is.null(gbif_ids) && is.null(easin_ids) && is.null(coordinates)) {
    ecokit::stop_ctx(
      paste0(
        "At least one of the arguments `gbif_ids`, `easin_ids`, ",
        "or `coordinates` must be provided either directly or via the ",
        "corresponding options."
      ),
      gbif_ids = gbif_ids,
      easin_ids = easin_ids,
      coordinates = coordinates,
      cat_timestamp = FALSE
    )
  }

  if (
    is.null(model_dir) ||
      length(model_dir) != 1L ||
      is.na(model_dir) ||
      !nzchar(trimws(model_dir))
  ) {
    ecokit::stop_ctx(
      paste0(
        "model_dir must be provided either directly or via the ",
        "`onesdm_model_dir` option."
      ),
      cat_timestamp = FALSE
    )
  }

  if (
    is.null(climate_dir) ||
      length(climate_dir) != 1L ||
      is.na(climate_dir) ||
      !nzchar(trimws(climate_dir))
  ) {
    ecokit::stop_ctx(
      paste0(
        "`climate_dir` must be provided as a character string ",
        "indicating the directory to save the climate data files."
      ),
      cat_timestamp = FALSE
    )
  }

  fs::dir_create(climate_dir)

  if (
    length(resolution) != 1L ||
      !is.numeric(resolution) ||
      is.na(resolution) ||
      !is.finite(resolution) ||
      resolution != floor(resolution)
  ) {
    ecokit::stop_ctx(
      paste0(
        "`resolution` must be a single numeric value. ",
        "Provided: ",
        toString(resolution),
        "."
      ),
      cat_timestamp = FALSE
    )
  }

  valid_resolutions <- c(5L, 10L, 20L)
  if (!resolution %in% valid_resolutions) {
    ecokit::stop_ctx(
      paste0(
        "Invalid `resolution`: ",
        resolution,
        ".\n",
        "Valid options are: ",
        toString(valid_resolutions),
        "."
      ),
      cat_timestamp = FALSE
    )
  }

  if (
    !is.character(species_name) ||
      length(species_name) != 1L ||
      is.na(species_name) ||
      !nzchar(trimws(species_name))
  ) {
    ecokit::stop_ctx(
      "`species_name` must be a non-empty character scalar.",
      cat_timestamp = FALSE
    )
  }

  logical_args <- list(
    verbose = verbose,
    plot_distribution = plot_distribution,
    overwrite = overwrite
  )
  invalid_logical <- names(logical_args)[
    !purrr::map_lgl(
      logical_args,
      ~ is.logical(.x) && length(.x) == 1L && !is.na(.x)
    )
  ]
  if (length(invalid_logical) > 0L) {
    ecokit::stop_ctx(
      paste0(
        "These arguments must be single non-missing logical values: ",
        toString(invalid_logical),
        "."
      ),
      cat_timestamp = FALSE
    )
  }

  numeric_args <- list(
    outlier_dist_km = outlier_dist_km,
    outlier_resolution = outlier_resolution,
    outlier_n_cores = outlier_n_cores
  )
  invalid_numeric <- names(numeric_args)[
    !purrr::map_lgl(
      numeric_args,
      ~ is.numeric(.x) && length(.x) == 1L && !is.na(.x) && is.finite(.x)
    )
  ]
  if (length(invalid_numeric) > 0L) {
    ecokit::stop_ctx(
      paste0(
        "These arguments must be finite numeric scalars: ",
        toString(invalid_numeric),
        "."
      ),
      cat_timestamp = FALSE
    )
  }
  if (
    outlier_dist_km < 0 ||
      outlier_resolution <= 0 ||
      outlier_n_cores < 1 ||
      outlier_n_cores != floor(outlier_n_cores)
  ) {
    ecokit::stop_ctx(
      "`outlier_dist_km` must be >= 0, `outlier_resolution` > 0,",
      "and `outlier_n_cores` a positive integer.",
      cat_timestamp = FALSE
    )
  }

  if (!is.list(exclude_extents)) {
    ecokit::stop_ctx(
      "`exclude_extents` must be a list.",
      exclude_extents = exclude_extents,
      cat_timestamp = FALSE
    )
  }

  if (length(exclude_extents) > 0L) {
    valid_extents <- purrr::map_lgl(exclude_extents, inherits, "SpatExtent")
    if (!all(valid_extents)) {
      ecokit::stop_ctx(
        paste0(
          "All elements in the `exclude_extents` argument must ",
          "be SpatExtent objects."
        ),
        exclude_extents = exclude_extents,
        class_exclude_extents = purrr::map(exclude_extents, class),
        cat_timestamp = FALSE
      )
    }

    extents_vector <- purrr::map_dfr(exclude_extents, as.vector)
    invalid_extents_n <- extents_vector |>
      dplyr::mutate(
        ext_id = seq_along(exclude_extents),
        valid = is.finite(xmin) &
          is.finite(xmax) &
          is.finite(ymin) &
          is.finite(ymax) &
          xmin >= -180 &
          xmax <= 180 &
          ymin >= -90 &
          ymax <= 90 &
          xmin <= xmax &
          ymin <= ymax
      ) |>
      dplyr::filter(!valid)

    if (nrow(invalid_extents_n) > 0L) {
      ecokit::stop_ctx(
        paste0(
          "All extents in the `exclude_extents` argument must have valid ",
          "finite, ordered coordinate ranges within longitude [-180, 180] ",
          "and latitude [-90, 90]."
        ),
        invalid_extents_n = invalid_extents_n,
        invalid_extents_ids = invalid_extents_n$ext_id,
        cat_timestamp = FALSE
      )
    }
  }

  # ---------------------------------------------------------------------------
  # Paths
  # ---------------------------------------------------------------------------

  path_data <- fs::path(model_dir, "data")
  file_data_raw <- fs::path(path_data, "species_data_raw.RData")
  file_data_outliers <- fs::path(path_data, "species_data_outliers.RData")
  file_data <- fs::path(path_data, "species_data.RData")
  file_data_raster <- fs::path(
    path_data,
    paste0("species_data_r_", resolution, "_km.tif")
  )
  file_data_final <- fs::path(
    path_data,
    paste0("species_data_r_", resolution, "_km_PA.tif")
  )
  file_plot <- fs::path(
    path_data,
    paste0("species_data_", resolution, "_km_plot.jpeg")
  )
  fs::dir_create(path_data)

  # ---------------------------------------------------------------------------
  # Check if species data already exists on disk
  # ---------------------------------------------------------------------------

  if (!overwrite && ecokit::check_tiff(file_data_final, warning = FALSE)) {
    ecokit::cat_time(
      paste0(
        "Species data raster already exists at: ",
        crayon::blue(fs::path_abs(file_data_final)),
        "\nLoading existing data and skipping preparation steps."
      ),
      cat_timestamp = FALSE,
      verbose = verbose
    )
    return(invisible(file_data_final))
  }

  # ---------------------------------------------------------------------------
  # Print function arguments
  # ---------------------------------------------------------------------------

  ecokit::info_chunk(
    "Preparing species occurrence data",
    line_char = "=",
    cat_bold = TRUE,
    cat_red = TRUE,
    line_char_rep = 65L,
    verbose = verbose,
    cat_date = FALSE
  )

  if (verbose) {
    ecokit::cat_time(
      crayon::italic("Species data preparation parameters:"),
      cat_timestamp = FALSE,
      cat_bold = TRUE,
      cat_red = TRUE
    )

    ecokit::cat_time(
      paste0(crayon::italic("Species name: "), crayon::blue(species_name)),
      level = 1L,
      cat_timestamp = FALSE
    )
    ecokit::cat_time(
      paste0(
        crayon::italic("GBIF taxon key(s): "),
        crayon::blue(
          dplyr::if_else(length(gbif_ids) > 0L, toString(gbif_ids), "None")
        )
      ),
      level = 1L,
      cat_timestamp = FALSE
    )
    ecokit::cat_time(
      paste0(
        crayon::italic("EASIN ID(s): "),
        crayon::blue(
          dplyr::if_else(length(easin_ids) > 0L, toString(easin_ids), "None")
        )
      ),
      level = 1L,
      cat_timestamp = FALSE
    )
    ecokit::cat_time(
      paste0(
        crayon::italic("User coordinates: "),
        crayon::blue(
          dplyr::if_else(
            (!is.null(coordinates) && nrow(coordinates) > 0L),
            paste0(nrow(coordinates), " unique coordinates"),
            "None"
          )
        )
      ),
      level = 1L,
      cat_timestamp = FALSE
    )
    ecokit::cat_time(
      paste0(crayon::italic("Modelling directory: "), crayon::blue(model_dir)),
      level = 1L,
      cat_timestamp = FALSE
    )
    ecokit::cat_time(
      paste0(
        crayon::italic("Modelling directory (absolute): "),
        crayon::blue(fs::path_abs(model_dir))
      ),
      level = 1L,
      cat_timestamp = FALSE
    )
    ecokit::cat_time(
      paste0(
        crayon::italic("Climate data directory: "),
        crayon::blue(climate_dir)
      ),
      level = 1L,
      cat_timestamp = FALSE
    )
    ecokit::cat_time(
      paste0(
        crayon::italic("Climate data directory (absolute): "),
        crayon::blue(fs::path_abs(climate_dir))
      ),
      level = 1L,
      cat_timestamp = FALSE
    )
    ecokit::cat_time(
      paste0(
        crayon::italic("Modelling resolution: "),
        crayon::blue(resolution)
      ),
      level = 1L,
      cat_timestamp = FALSE
    )

    if (length(exclude_extents) > 0L) {
      ext_txt <- dplyr::mutate(
        extents_vector,
        ext_txt = paste0(
          "xmin: ",
          round(xmin, 2L),
          ", xmax: ",
          round(xmax, 2L),
          ", ymin: ",
          round(ymin, 2L),
          ", ymax: ",
          round(ymax, 2L)
        )
      ) |>
        dplyr::pull(ext_txt)

      ecokit::cat_time(
        crayon::italic("Excluded extents: "),
        level = 1L,
        cat_timestamp = FALSE
      )
      purrr::walk(ext_txt, ecokit::cat_time, level = 2L, cat_timestamp = FALSE)
    } else {
      ecokit::cat_time(
        paste0(
          crayon::italic("Excluded extents: "),
          crayon::blue("None")
        ),
        level = 1L,
        cat_timestamp = FALSE
      )
    }

    if (outlier_dist_km > 0L) {
      ecokit::cat_time(
        paste0(
          crayon::italic("Outlier distance threshold: "),
          crayon::blue(outlier_dist_km),
          " km"
        ),
        level = 1L,
        cat_timestamp = FALSE
      )
    } else {
      ecokit::cat_time(
        paste0(
          crayon::italic("Outlier distance threshold: "),
          crayon::blue("None")
        ),
        level = 1L,
        cat_timestamp = FALSE
      )
    }
  }

  # ---------------------------------------------------------------------------
  # Process GBIF data
  # ---------------------------------------------------------------------------

  if (is.null(gbif_ids)) {
    gbif_data <- tibble::tibble()
  } else {
    ecokit::info_chunk(
      paste0(
        "Preparing GBIF data for taxon ID(s): ",
        crayon::blue(toString(gbif_ids))
      ),
      line_char_rep = 65L,
      verbose = verbose,
      cat_date = FALSE,
      cat_bold = TRUE
    )

    start_year <- ecokit::get_option_with_default(
      "onesdm_start_year",
      "OneSDM::prepare_gbif_data",
      "start_year"
    )
    r_environ <- ecokit::get_option_with_default(
      "onesdm_r_environ",
      "OneSDM::prepare_gbif_data",
      "r_environ"
    )
    gbif_boundaries <- ecokit::get_option_with_default(
      "onesdm_gbif_boundaries",
      "OneSDM::prepare_gbif_data",
      "boundaries"
    )
    max_uncertainty <- ecokit::get_option_with_default(
      "onesdm_gbif_max_uncertainty",
      "OneSDM::prepare_gbif_data",
      "max_uncertainty"
    )
    overwrite_gbif <- ecokit::get_option_with_default(
      "onesdm_gbif_overwrite",
      "OneSDM::prepare_gbif_data",
      "overwrite"
    )
    verbose_gbif <- ecokit::get_option_with_default(
      "onesdm_gbif_verbose",
      "OneSDM::prepare_gbif_data",
      "verbose"
    )

    gbif_data <- OneSDM::prepare_gbif_data(
      gbif_ids = gbif_ids,
      model_dir = model_dir,
      verbose = verbose_gbif,
      start_year = start_year,
      r_environ = r_environ,
      boundaries = gbif_boundaries,
      max_uncertainty = max_uncertainty,
      overwrite = overwrite_gbif,
      return_data = TRUE
    )

    if (nrow(gbif_data) > 0L) {
      gbif_data <- dplyr::select(
        gbif_data,
        tidyselect::all_of(c("longitude", "latitude"))
      ) |>
        dplyr::mutate(source = "gbif")
    }
  }

  # ---------------------------------------------------------------------------
  # Process EASIN data
  # ---------------------------------------------------------------------------

  if (is.null(easin_ids)) {
    easin_data <- tibble::tibble()
  } else {
    ecokit::info_chunk(
      paste0(
        "Preparing EASIN data for taxon ID(s): ",
        crayon::blue(toString(easin_ids))
      ),
      line_char_rep = 65L,
      verbose = verbose,
      cat_date = FALSE,
      cat_bold = TRUE
    )

    timeout <- ecokit::get_option_with_default(
      "onesdm_easin_timeout",
      "OneSDM::prepare_easin_data",
      "timeout"
    )
    n_search <- ecokit::get_option_with_default(
      "onesdm_easin_n_search",
      "OneSDM::prepare_easin_data",
      "n_search"
    )
    n_attempts <- ecokit::get_option_with_default(
      "onesdm_easin_n_attempts",
      "OneSDM::prepare_easin_data",
      "n_attempts"
    )
    sleep_time <- ecokit::get_option_with_default(
      "onesdm_easin_sleep_time",
      "OneSDM::prepare_easin_data",
      "sleep_time"
    )
    exclude_gbif <- ecokit::get_option_with_default(
      "onesdm_easin_exclude_gbif",
      "OneSDM::prepare_easin_data",
      "exclude_gbif"
    )
    start_year <- ecokit::get_option_with_default(
      "onesdm_start_year",
      "OneSDM::prepare_easin_data",
      "start_year"
    )
    overwrite_easin <- ecokit::get_option_with_default(
      "onesdm_easin_overwrite",
      "OneSDM::prepare_easin_data",
      "overwrite"
    )
    verbose_easin <- ecokit::get_option_with_default(
      "onesdm_easin_verbose",
      "OneSDM::prepare_easin_data",
      "verbose"
    )

    easin_data <- OneSDM::prepare_easin_data(
      easin_ids = easin_ids,
      model_dir = model_dir,
      timeout = timeout,
      n_search = n_search,
      n_attempts = n_attempts,
      sleep_time = sleep_time,
      exclude_gbif = exclude_gbif,
      verbose = verbose_easin,
      start_year = start_year,
      overwrite = overwrite_easin,
      return_data = TRUE
    )

    if (nrow(easin_data) > 0L) {
      easin_data <- dplyr::select(
        easin_data,
        tidyselect::all_of(c("longitude", "latitude"))
      ) |>
        dplyr::mutate(source = "easin")
    }
  }

  # ---------------------------------------------------------------------------
  # Process user coordinates
  # ---------------------------------------------------------------------------

  if (is.null(coordinates)) {
    coordinates_data <- tibble::tibble()
  } else {
    ecokit::info_chunk(
      "Processing user-provided coordinates",
      line_char_rep = 65L,
      verbose = verbose,
      cat_date = FALSE,
      cat_bold = TRUE
    )

    coordinates_data <- OneSDM::prepare_user_data(
      coordinates = coordinates,
      model_dir = model_dir,
      return_data = TRUE
    ) |>
      dplyr::mutate(source = "user")
  }

  # ---------------------------------------------------------------------------
  # Merge all occurrence data
  # ---------------------------------------------------------------------------

  ecokit::info_chunk(
    "Processing combined occurrence data",
    line_char_rep = 65L,
    verbose = verbose,
    cat_date = FALSE,
    cat_bold = TRUE
  )

  # Initialise an empty sf data frame
  species_data <- sf::st_sf(
    longitude = numeric(0L),
    latitude = numeric(0L),
    geometry = sf::st_sfc(crs = 4326L)
  )

  if (nrow(gbif_data) > 0L) {
    species_data <- dplyr::bind_rows(species_data, gbif_data)
  }
  if (nrow(easin_data) > 0L) {
    species_data <- dplyr::bind_rows(species_data, easin_data)
  }
  if (nrow(coordinates_data) > 0L) {
    species_data <- dplyr::bind_rows(species_data, coordinates_data)
  }

  if (nrow(species_data) == 0L) {
    ecokit::stop_ctx(
      "The provided sources did not contain occurrence data.",
      easin_ids = easin_ids,
      gbif_ids = gbif_ids,
      coordinates = coordinates,
      cat_timestamp = FALSE
    )
  }

  # Save the total number of records before excluding outliers
  ecokit::cat_time(
    paste0(
      "Saving raw merged occurrence data to: ",
      crayon::blue(file_data_raw)
    ),
    verbose = verbose,
    cat_timestamp = FALSE
  )
  ecokit::save_as(
    object = species_data,
    object_name = "species_data_raw",
    out_path = file_data_raw
  )

  n_records <- nrow(species_data)
  ecokit::cat_time(
    paste0(
      "Total number of species records: ",
      ecokit::format_number(n_records)
    ),
    verbose = verbose,
    cat_timestamp = FALSE
  )

  # Ensure species_data2 is always defined
  species_data2 <- species_data

  # ---------------------------------------------------------------------------
  # Exclude spatial outliers
  # ---------------------------------------------------------------------------

  ecokit::cat_time(
    paste0(
      "Excluding spatial outliers beyond ",
      crayon::blue(outlier_dist_km),
      " km distance threshold using ",
      crayon::blue(outlier_n_cores),
      " cores"
    ),
    verbose = verbose,
    cat_timestamp = FALSE
  )

  species_data2 <- ecokit::nearest_dist_sf(
    sf_object = species_data,
    resolution = outlier_resolution,
    n_cores = outlier_n_cores
  )

  excluded_data <- species_data2 |>
    dplyr::filter(
      !is.na(nearest_dist) & nearest_dist >= outlier_dist_km
    )
  species_data2 <- species_data2 |>
    dplyr::filter(
      is.na(nearest_dist) | nearest_dist < outlier_dist_km
    )

  n_excluded <- nrow(excluded_data)
  ecokit::cat_time(
    paste0(
      "Number of records excluded as spatial outliers: ",
      ecokit::format_number(n_excluded),
      " (",
      round((n_excluded / n_records) * 100L, 2L),
      "%)"
    ),
    verbose = verbose,
    cat_timestamp = FALSE,
    level = 1L
  )

  if (nrow(excluded_data) > 0L) {
    ecokit::cat_time(
      paste0(
        "Saving excluded outlier species data to: ",
        crayon::blue(file_data_outliers)
      ),
      verbose = verbose,
      cat_timestamp = FALSE
    )
    ecokit::save_as(
      object = excluded_data,
      object_name = "species_data_outliers",
      out_path = file_data_outliers
    )
  } else if (fs::file_exists(file_data_outliers)) {
    fs::file_delete(file_data_outliers)
  } else if (fs::file_exists(file_data_outliers)) {
    # Avoid leaving an outdated outlier file from an earlier run.
    fs::file_delete(file_data_outliers)
  }

  # ---------------------------------------------------------------------------
  # Save occurrence data
  # ---------------------------------------------------------------------------

  ecokit::cat_time(
    paste0(
      "Saving processed species data to: ",
      crayon::blue(file_data)
    ),
    verbose = verbose,
    cat_timestamp = FALSE
  )

  ecokit::save_as(
    object = species_data2,
    object_name = "species_data",
    out_path = file_data
  )

  # ---------------------------------------------------------------------------
  # Load mask layer
  # ---------------------------------------------------------------------------

  ecokit::cat_time(
    paste0(
      "Loading mask layer at resolution of ",
      crayon::blue(resolution),
      " km"
    ),
    verbose = verbose,
    cat_timestamp = FALSE
  )

  mask_layer <- OneSDM::get_mask_layer(
    resolution = resolution,
    climate_dir = climate_dir,
    verbose = FALSE,
    overwrite = FALSE,
    return_spatraster = TRUE,
    wrap = FALSE
  )

  # ---------------------------------------------------------------------------
  # Rasterise occurrences
  # ---------------------------------------------------------------------------

  ecokit::cat_time(
    "Rasterising species occurrence data to match mask layer resolution",
    verbose = verbose,
    cat_timestamp = FALSE
  )

  species_data_r <- terra::rasterize(
    x = species_data2,
    y = mask_layer,
    field = 1L,
    background = 0L
  )
  species_data_r <- (species_data_r * mask_layer) |>
    stats::setNames(ecokit::replace_space(species_name))

  # Number of grid cells with species presence
  n_cells_presence <- terra::global(
    species_data_r,
    fun = "sum",
    na.rm = TRUE
  )[1L, 1L]

  ecokit::cat_time(
    paste0(
      "Number of grid cells at resolution of ",
      crayon::blue(resolution),
      " km with species presence: ",
      ecokit::format_number(n_cells_presence)
    ),
    verbose = verbose,
    cat_timestamp = FALSE,
    level = 1L
  )

  # Save rasterised species data
  ecokit::cat_time(
    paste0(
      "Saving rasterised species data to: ",
      crayon::blue(file_data_raster)
    ),
    verbose = verbose,
    cat_timestamp = FALSE
  )
  terra::writeRaster(
    species_data_r,
    filename = file_data_raster,
    overwrite = TRUE,
    gdal = c("COMPRESS=ZSTD", "ZSTD_LEVEL=22", "TILED=YES")
  )

  # ---------------------------------------------------------------------------
  # Exclude spatial extents
  # ---------------------------------------------------------------------------

  if (length(exclude_extents) > 0L) {
    ecokit::cat_time(
      "Excluding occurrences within provided spatial extent(s)",
      verbose = verbose,
      cat_timestamp = FALSE
    )

    for (ext in exclude_extents) {
      species_data_r <- terra::mask(
        species_data_r,
        ext,
        inverse = TRUE,
        updatevalue = 0L
      )
    }
    species_data_r <- (species_data_r * mask_layer) |>
      stats::setNames(ecokit::replace_space(species_name))

    n_cells_presence_2 <- terra::global(
      species_data_r,
      fun = "sum",
      na.rm = TRUE
    )[1L, 1L]
    n_cells_excluded <- n_cells_presence - n_cells_presence_2
    ecokit::cat_time(
      paste0(
        "Number of grid cells excluded: ",
        ecokit::format_number(n_cells_excluded),
        " (",
        round((n_cells_excluded / n_cells_presence) * 100L, 2L),
        "%)"
      ),
      verbose = verbose,
      cat_timestamp = FALSE,
      level = 1L
    )
    ecokit::cat_time(
      paste0(
        "Number of presence grid cells after exclusion: ",
        ecokit::format_number(n_cells_presence_2)
      ),
      verbose = verbose,
      cat_timestamp = FALSE,
      level = 1L
    )

    # Save the final rasterized species data after exclusion
    ecokit::cat_time(
      paste0(
        "Saving final rasterized species data to: ",
        crayon::blue(file_data_final)
      ),
      verbose = verbose,
      cat_timestamp = FALSE
    )

    terra::writeRaster(
      species_data_r,
      filename = file_data_final,
      overwrite = TRUE,
      gdal = c("COMPRESS=ZSTD", "ZSTD_LEVEL=22", "TILED=YES")
    )
  } else {
    ecokit::cat_time(
      "No spatial extents provided for exclusion",
      verbose = verbose,
      cat_timestamp = FALSE
    )

    # copy file_data_raster to file_data_final
    fs::file_copy(
      path = file_data_raster,
      new_path = file_data_final,
      overwrite = TRUE
    )
  }

  # ---------------------------------------------------------------------------
  # Plot data
  # ---------------------------------------------------------------------------

  n_cells_presence <- terra::global(
    species_data_r,
    fun = "sum",
    na.rm = TRUE
  )[1L, 1L]

  if (
    isTRUE(plot_distribution) &&
      is.finite(n_cells_presence) &&
      n_cells_presence > 0L
  ) {
    ecokit::cat_time(
      paste0(
        "Generating species distribution plot at: ",
        crayon::blue(file_plot)
      ),
      verbose = verbose,
      cat_timestamp = FALSE
    )

    # Aggregate species distribution to 0.5 degree resolution for plotting
    species_data_r_4_plot <- species_data_r |>
      terra::aggregate(
        fact = max(1L, as.integer(round(0.5 / (resolution / 111.32)))),
        fun = "max",
        na.rm = TRUE
      ) |>
      terra::classify(cbind(0L, NA)) |>
      terra::as.factor()

    ecokit::quietly(
      {
        species_data_plot <- ggplot2::ggplot() +
          ggplot2::geom_sf(
            data = sf::st_as_sf(rworldmap::getMap(resolution = "low")),
            fill = "lightgray",
            color = "black",
            linewidth = 0.1
          ) +
          tidyterra::geom_spatraster(
            data = species_data_r_4_plot,
            maxcell = 25e4L,
            mapping = ggplot2::aes(fill = ggplot2::after_stat(value)),
            na.rm = TRUE,
            alpha = 0.8,
            show.legend = FALSE
          ) +
          ggplot2::scale_fill_manual(
            values = "blue",
            na.value = "transparent"
          ) +
          ggplot2::coord_sf(
            xlim = c(-180L, 180L),
            ylim = c(-60L, 85L),
            expand = FALSE
          ) +
          ggplot2::annotate(
            "text",
            x = -175L,
            y = -57L,
            label = paste0("Distribution of ", species_name, " data"),
            hjust = 0L,
            vjust = 0L,
            size = 2L,
            fontface = "bold"
          )
      },
      "resampled to"
    )
    rm(species_data_r_4_plot, species_data_r, envir = environment())
    invisible(gc())

    # Plot excluded extents if provided
    if (length(exclude_extents) > 0L) {
      species_data_plot <- species_data_plot +
        ggplot2::geom_rect(
          data = extents_vector,
          mapping = ggplot2::aes(
            xmin = xmin,
            xmax = xmax,
            ymin = ymin,
            ymax = ymax
          ),
          fill = "red",
          color = "red",
          alpha = 0.1,
          linewidth = 0.1,
          linetype = "dashed"
        )
    }

    # Plot GBIF gbif_boundaries if not global
    is_global <- isTRUE(all.equal(
      as.numeric(gbif_boundaries),
      c(-180, 180, -90, 90)
    ))
    if (!is.null(gbif_ids) && !is_global) {
      boundaries_data <- as.data.frame(matrix(gbif_boundaries, nrow = 1L)) |>
        stats::setNames(c("xmin", "xmax", "ymin", "ymax"))
      species_data_plot <- species_data_plot +
        ggplot2::geom_rect(
          data = tibble::tibble(boundaries_data),
          mapping = ggplot2::aes(
            xmin = xmin,
            xmax = xmax,
            ymin = ymin,
            ymax = ymax
          ),
          fill = "green",
          color = "green",
          alpha = 0.1,
          linewidth = 0.1,
          linetype = "dashed"
        )
    }

    species_data_plot <- species_data_plot +
      ggplot2::theme(
        text = ggplot2::element_text(size = 6L),
        axis.title = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(
          size = 4L,
          margin = ggplot2::margin(t = -1L, b = 0L)
        ),
        axis.text.y = ggplot2::element_text(
          size = 4L,
          margin = ggplot2::margin(r = -1L, l = 0L)
        ),
        panel.grid = ggplot2::element_line(
          linewidth = 0.1,
          color = "gray80"
        ),
        panel.background = ggplot2::element_rect(fill = "white"),
        plot.margin = grid::unit(c(0L, 0L, 0L, 0L), "cm"),
        plot.background = ggplot2::element_blank(),
        legend.position = "none"
      )

    ragg::agg_jpeg(
      filename = file_plot,
      width = 18L,
      height = 7.5,
      res = 600L,
      quality = 100L,
      units = "cm"
    )
    tryCatch(
      print(species_data_plot),
      finally = grDevices::dev.off()
    )
  }

  return(invisible(file_data_final))
}
