#' Extract Trophic Levels from an Rpath Model
#'
#' This function extracts the calculated trophic level for each species or functional
#' group directly from a balanced Rpath object.
#'
#' @param rpath_obj A balanced Rpath model object.
#' @param epu_name Optional. A character string specifying the Ecological Production 
#'   Unit (e.g., "GB", "GOM", "MAB"). If provided, an `EPU` column will be appended 
#'   to the output data frame.
#'
#' @return A clean data frame containing `Species`, `Trophic_Level`, and 
#'   optionally `EPU`.
#' @export
#'
#' @examples
#' \dontrun{
#'   # Extract for Georges Bank
#'   gb_tl <- get_trophic_level(GB, epu_name = "GB")
#'   
#'   # Extract for Gulf of Maine
#'   gom_tl <- get_trophic_level(GOM, epu_name = "GOM")
#' }
get_trophic_level <- function(rpath_obj, epu_name = NULL) {
  
  # 1. Basic validation to ensure the object contains the expected elements
  if (is.null(rpath_obj$Group) || is.null(rpath_obj$TL)) {
    stop("The provided object does not contain 'Group' and/or 'TL' elements. ",
         "Please ensure this is a valid, balanced Rpath object.")
  }
  
  # 2. Extract and format the data (forcing row.names to NULL)
  tl_data <- data.frame(
    Species = as.character(rpath_obj$Group),
    Trophic_Level = as.numeric(rpath_obj$TL),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  
  # 3. Append EPU column if an EPU name was provided
  if (!is.null(epu_name)) {
    tl_data$EPU <- epu_name
  }
  
  return(tl_data)
}