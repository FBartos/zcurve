#' @title Prepare data for z-curve
#' 
#' @description \code{zcurve_data} is used to prepare data for the 
#' [zcurve()] function. The function transform strings containing 
#' reported test statistics \code{"z", "t", "f", "chi", "p"} into two-sided 
#' p-values. Test statistics reported as inequalities are as considered 
#' to be censored as well as test statistics reported with low accuracy 
#' (i.e., rounded to too few decimals). See details for more information.
#' 
#' @param data a vector strings containing the test statistics.
#' @param id a vector identifying observations from the same cluster.
#' @param rounded By default, \code{TRUE} de-rounds equalities with fewer than
#' \code{p_precise} or \code{stat_precise} decimal places and takes inequalities
#' literally. \code{FALSE} disables de-rounding. To choose rows explicitly,
#' supply one logical value per row. Each selected row uses its printed
#' precision, including inequalities. Alternatively, supply one non-negative
#' integer per row giving its number of decimal places. For a single
#' inequality, use a number (e.g., \code{rounded = 2}) to opt in.
#' Graded p-value cutoffs always use the exact legend boundaries.
#' @param p_graded A logical scalar or one logical value per input row. By default
#' \code{"p < .05"} means any p below .05. Set \code{TRUE} only for rows
#' from a source reporting the strongest applicable cutoff among .05, .01, and
#' .001. Their intervals are [.01, .05), [.001, .01), and [0, .001).
#' Graded rows require a less-than p-value inequality at one of these three cutoffs.
#' Cutoffs are matched numerically, so \code{"p < .05"}, \code{"p < 0.050"}
#' and \code{"<5e-2"} specify the same interval.
#' @param stat_precise an integer specifying the numerical precision of 
#' \code{"z", "t", "f"} statistics treated as exact values.
#' @param p_precise an integer specifying the numerical precision of 
#' p-values treated as exact values.
#'
#' @details By default, the function extract the type of test statistic:
#' \describe{
#'  \item{\code{"F(df1, df2)=x"}}{F-statistic with df1 and df2 degrees of freedom,}
#'  \item{\code{"chi(df)=x"}}{Chi-square statistic with df degrees of freedom,}
#'  \item{\code{"t(df)=x"}}{for t-statistic with df degrees of freedom,}
#'  \item{\code{"z=x"}}{for z-statistic,}
#'  \item{\code{"p=x"}}{for p-value.}
#' }
#' The input is case insensitive and white space is ignored. Both \code{"p < x"}
#' and \code{"p > x"} retain their direction. A lower bound such as
#' \code{"p > .05"} counts toward the total number of observations and does
#' not establish significance. Test statistics can be reported as lower bounds
#' on their magnitude, e.g., \code{"F(2,23) > 10"} or \code{"t(30) < -3"}.
#' An upper bound on a non-negative F or chi-square statistic, e.g.,
#' \code{"F(2,23) < 3"}, is a lower bound on p and is treated like
#' \code{"p > x"}. With row-wise rounding it uses the largest statistic the
#' rounded cutoff could represent. A signed inequality such as \code{"z < 2"}
#' leaves the magnitude unknown and raises an error. Fits check older saved
#' inputs for these ambiguous reports and restore lower p bounds when the
#' stored statistic or p-value cutoff determines them.
#' For equalities, the
#' automatic de-rounding procedure (if \code{rounded = TRUE}) treats
#' p-values with less decimal places than specified in \code{p_precise} or test statistics 
#' with less decimal places than specified in \code{stat_precise} as censored on an interval 
#' that could result in a given rounded value. I.e., a \code{"p = 0.03"} input would be 
#' de-rounded as a p-value lower than 0.035 but larger than 0.025. 
#'
#'
#' @return An object of type \code{"zcurve_data"}.
#' @export zcurve_data
#'
#' @examples
#' # Specify a character vector containing the test statistics
#' data <- c("z = 2.1", "t(34) = 2.21", "p < 0.03", "F(2,23) > 10", "p = 0.003")
#'
#' # Obtain the z-curve data object
#' data <- zcurve_data(data)
#' zcurve_data(c("p < .05", "p < .05", "p < .01"), p_graded = c(FALSE, TRUE, TRUE))
#' # Widen only the second inequality: [0, .01] and [.045, 1]
#' zcurve_data(c("p < .01", "p > .05"), rounded = c(FALSE, TRUE))
#' 
#' # inspect the resulting object
#' data
#' @seealso [zcurve()], [print.zcurve_data()], [head.zcurve_data()]
zcurve_data <- function(data, id = NULL, rounded = TRUE, p_graded = FALSE, stat_precise = 2, p_precise = 3){
  
  if(!is.character(data)){
    stop("'data' must be a character vector")
  }
  if(!is.logical(p_graded) || !is.null(dim(p_graded)) || anyNA(p_graded) ||
     !length(p_graded) %in% c(1L, length(data))){
    stop("p_graded must be TRUE or FALSE, once or once per input row.", call. = FALSE)
  }
  p_graded <- rep_len(p_graded, length(data))
  
  if(is.null(id)){
    id <- 1:length(data)
  }else if(is.vector(id) && length(data) == length(id)){
    id <- as.numeric(as.factor(as.character(id)))
  }else{
    stop("'id' must be a vector of the same length as the data")
  }
  
  data <- tolower(data) 
  data <- gsub("[[:space:]]", "", data)
  
  # deal with chi^2
  data <- gsub("chi2", "c", data)
  data <- gsub("chi",  "c", data)
  
  # extract the values
  # A bare inequality in a p-value column specifies the statistic.
  bare <- grepl("^[<>]", data)
  if(any(bare)) data[bare] <- paste0("p", data[bare])
  parsed    <- .split_stat_input(data)
  stat_type <- parsed$type
  operator  <- parsed$operator
  stat_val  <- parsed$value
  stat_df1  <- parsed$df1
  stat_df2  <- parsed$df2
  censored  <- operator %in% c("<", ">")

  # A legend defines exact category boundaries, even when printed with few decimals.
  # Only an explicitly graded row supplies a lower bound from the next threshold.
  p_less <- stat_type == "p" & operator == "<"
  p_greater <- stat_type == "p" & operator == ">"
  graded_cutoffs <- c(.05, .01, .001)
  graded_bin <- match(suppressWarnings(as.numeric(stat_val)), graded_cutoffs)
  invalid <- which(p_graded & (!p_less | is.na(graded_bin)))
  if(length(invalid)){
    stop("p_graded requires p < .05, p < .01, or p < .001 at row(s) ",
         paste(invalid, collapse = ", "), ".", call. = FALSE)
  }

  # check the input
  if(any(!stat_type %in% c("t", "z", "p", "f", "c")))
    stop(paste0("Unknown test statistic: ", paste0("'", unique(stat_type[!stat_type %in% c("t", "z", "p", "f", "c")]),"'", collapse = ", "), "."))
  
  
  # check that all matches are numeric
  digits   <- .n_decimals(stat_val)
  stat_val <- tryCatch(
    as.numeric(stat_val),
    warning = function(w) stop(paste0("The following input could not be decoded: ", paste0("'", data[which(is.na(suppressWarnings(as.numeric(stat_val))))], "'", collapse = ", "), "."), call. = FALSE)
  )
  stat_df1 <- tryCatch(
    as.numeric(stat_df1),
    warning = function(w) stop(paste0("The following input could not be decoded: ", paste0("'", data[which(is.na(suppressWarnings(as.numeric(stat_df1))))], "'", collapse = ", "), "."), call. = FALSE)
  )
  stat_df2 <- tryCatch(
    as.numeric(stat_df2),
    warning = function(w) stop(paste0("The following input could not be decoded: ", paste0("'", data[which(is.na(suppressWarnings(as.numeric(stat_df2))))], "'", collapse = ", "), "."), call. = FALSE)
  )
  # An empty value or missing or non-positive degrees of freedom would
  # otherwise produce NA and silently drop the row.
  valid_df  <- function(df) !is.na(df) & df > 0
  undecoded <- is.na(stat_val) |
    (stat_type %in% c("t", "f", "c") & !valid_df(stat_df1)) |
    (stat_type == "f" & !valid_df(stat_df2))
  if(any(undecoded))
    stop(paste0("The following input could not be decoded: ", paste0("'", data[undecoded], "'", collapse = ", "), "."), call. = FALSE)

  p_side <- .p_bound_side(stat_type, operator, stat_val)
  unsupported <- which(is.na(p_side))
  if(length(unsupported))
    stop("Test-statistic inequalities must bound |z| or |t| from below (e.g., 'z > 2' or 'z < -2') ",
         "or bound F or chi-square, which cannot be negative, by a positive value (e.g., 'F(1,20) < 3'). ",
         "Report other bounds as p-values (e.g., 'p > .05'). ",
         "See row(s) ", paste(unsupported, collapse = ", "), ".", call. = FALSE)

  # A printed inequality normally states a reporting threshold. Its decimal
  # places imply measurement precision only when rounding is requested by row.
  half_unit <- numeric(length(data))
  if(is.logical(rounded)){
    if(!is.null(dim(rounded)) || anyNA(rounded) || !length(rounded) %in% c(1L, length(data)))
      stop("rounded must be a logical scalar or have one value per input row.", call. = FALSE)
    use <- rounded
    if(length(rounded) == 1L)
      use <- rounded & !censored & digits < ifelse(stat_type == "p", p_precise, stat_precise)
    half_unit[use] <- 0.5 * 10^(-digits[use])
  }else{
    if(!is.numeric(rounded) || !is.null(dim(rounded)) || length(rounded) != length(data) ||
       any(!is.finite(rounded)) || any(rounded < 0 | rounded != floor(rounded)))
      stop("Numeric rounded must give a non-negative integer number of decimal places for each input row.", call. = FALSE)
    half_unit <- 0.5 * 10^(-rounded)
  }

  p_vals <- p_vals.rep <- p_vals.lb <- p_vals.ub <- rep(NA_real_, length(data))
  for(i in seq_along(data)){
    value <- stat_val[i]
    half <- half_unit[i]
    reported <- .stat_to_reported_p(value, stat_type[i], stat_df1[i], stat_df2[i])
    if(!censored[i] && half == 0){
      p_vals[i] <- reported
      next
    }

    p_vals.rep[i] <- reported
    if(p_graded[i]){
      # Graded bounds are legend categories and remain exact in every mode.
      p_vals.lb[i] <- c(.01, .001, 0)[graded_bin[i]]
      p_vals.ub[i] <- reported
    }else if(stat_type[i] == "p"){
      p_vals.lb[i] <- if(p_less[i]) 0 else max(0, reported - half)
      p_vals.ub[i] <- if(p_greater[i]) 1 else min(1, reported + half)
    }else if(p_side[i] == "lower"){
      # An upper bound on F or chi-square gives a lower bound on p. A rounded
      # cutoff could stand for a statistic up to half a unit larger.
      p_vals.lb[i] <- .stat_to_reported_p(value + half, stat_type[i], stat_df1[i], stat_df2[i])
      p_vals.ub[i] <- 1
    }else{
      # A reported lower bound on the test statistic's magnitude gives an
      # upper bound on p. For a rounded equality both endpoints are needed.
      lower <- max(0, abs(value) - half)
      p_vals.ub[i] <- if(half == 0) reported else
        .stat_to_reported_p(lower, stat_type[i], stat_df1[i], stat_df2[i])
      p_vals.lb[i] <- if(censored[i]) 0 else
        .stat_to_reported_p(abs(value) + half, stat_type[i], stat_df1[i], stat_df2[i])
    }
  }

  output <- list(
    precise  = data.frame(
      "input" = data[!is.na(p_vals)],
      "p"     = p_vals[!is.na(p_vals)],
      "id"    = id[!is.na(p_vals)]
    ),
    censored = data.frame(
      "input" = data[!is.na(p_vals.lb)],
      "p.lb"  = p_vals.lb[!is.na(p_vals.lb)],
      "p.ub"  = p_vals.ub[!is.na(p_vals.ub)],
      "p.rep" = p_vals.rep[!is.na(p_vals.rep)],
      "id"    = id[!is.na(p_vals.lb)]
    )
  )
  class(output) <- "zcurve_data"

  return(output)
}

.stat_to_reported_p <- function(value, type, df1, df2){
  switch(type,
    f = stats::pf(value, df1, df2, lower.tail = FALSE),
    c = stats::pchisq(value, df1, lower.tail = FALSE),
    t = 2 * stats::pt(abs(value), df1, lower.tail = FALSE),
    z = 2 * stats::pnorm(abs(value), lower.tail = FALSE),
    p = {
      if(!is.finite(value) || value < 0 || value > 1)
        stop("Reported p-values must be between zero and one.", call. = FALSE)
      value
    })
}

# Split cleaned input such as "f(2,20)<10" at its first operator. The first
# operator ends the label, so "p-value<.05" is a less-than p-value.
.split_stat_input <- function(data){
  type <- substr(data, 1, 1)
  operator_at <- regexpr("[=<>]", data)
  list(type     = type,
       operator = substr(data, operator_at, operator_at),
       value    = substr(data, operator_at + 1, nchar(data)),
       df1      = ifelse(type %in% c("t", "f", "c"), substr(data, regexpr("\\(", data) + 1, regexpr("[,]|[\\)]", data) - 1), NA),
       df2      = ifelse(type == "f", substr(data, regexpr(",", data) + 1, regexpr("[\\)]", data) - 1), NA))
}

# The side of p bounded by an inequality: "upper" (p <= bound) for "p < x" and
# for lower bounds on a statistic's magnitude ("z > 2", "z < -2", "F(1,20) > 4");
# "lower" (p >= bound) for "p > x" and for positive upper bounds on F or
# chi-square. Equalities give "". NA marks bounds that do not determine p, such
# as "z < 2" or "z > -2", and negative F or chi-square values.
.p_bound_side <- function(type, operator, value){
  stat   <- type %in% c("z", "t", "f", "c")
  nonneg <- type %in% c("f", "c")
  side <- rep("", length(type))
  side[type == "p" & operator == "<"] <- "upper"
  side[type == "p" & operator == ">"] <- "lower"
  side[stat & ((operator == ">" & value >= 0) | (!nonneg & operator == "<" & value < 0))] <- "upper"
  side[nonneg & operator == "<" & value > 0] <- "lower"
  side[(stat & operator %in% c("<", ">") & side == "") | (nonneg & value < 0)] <- NA
  side
}

# Use the reported value for descriptive counts before widening rounded bounds.
# A lower bound on p never establishes significance, even when it equals alpha.
.censored_z_bounds <- function(censored){
  input <- .split_stat_input(as.character(censored$input))
  value <- suppressWarnings(as.numeric(input$value))
  side  <- .p_bound_side(input$type, input$operator, value)
  if(anyNA(side))
    stop("zcurve 2.5.0 and earlier read test-statistic inequalities such as 'z < 2' as lower bounds ",
         "on the magnitude and accepted negative F or chi-square values. Recreate the data with ",
         "zcurve_data() and report such bounds as p-values. See censored row(s) ",
         paste(which(is.na(side)), collapse = ", "), ".", call. = FALSE)
  above <- side == "lower"
  p_count <- censored$p.rep
  p_count[above] <- 1
  # Saved zcurve_data objects from <= 2.5.0 placed p > x in [0, x] (and
  # sometimes widened x). Mirror any stored half-unit about the reported
  # cutoff so a saved rounding choice survives the change in direction.
  legacy <- above & input$type == "p" & censored$p.ub != 1
  half <- pmax(0, censored$p.ub[legacy] - censored$p.rep[legacy])
  censored$p.lb[legacy] <- pmax(0, censored$p.rep[legacy] - half)
  censored$p.ub[legacy] <- 1
  # They also stored F < x and chi2 < x as [0, p(x - h)], with h = 0 or half a
  # unit of the printed x. Keep that rounding, on the correct side, only when
  # the stored bound confirms it.
  for(i in which(above & input$type %in% c("f", "c") & censored$p.ub != 1)){
    p_at <- function(stat) .stat_to_reported_p(stat, input$type[i], as.numeric(input$df1[i]), as.numeric(input$df2[i]))
    half <- 0.5 * 10^-.n_decimals(input$value[i])
    # An unrounded legacy row stored exactly p.rep. Absolute tolerances can
    # mistake two different small tail probabilities for evidence of rounding.
    if(censored$p.ub[i] == censored$p.rep[i] ||
       !isTRUE(all.equal(p_at(max(0, value[i] - half)), censored$p.ub[i], scale = censored$p.ub[i])))
      half <- 0
    censored$p.lb[i] <- if(half > 0) p_at(value[i] + half) else censored$p.rep[i]
    censored$p.ub[i] <- 1
  }
  list(lb = .p_to_z(censored$p.ub), ub = .p_to_z(censored$p.lb),
       reported = .p_to_z(p_count))
}

# number of decimal places of the reported values (e.g., "0.03" -> 2, "1.5e-5" -> 6)
.n_decimals <- function(x){
  mantissa <- sub("e.*$", "", x)
  exponent <- rep(0, length(x))
  is_sci   <- grepl("^[^e]*e[+-]?[0-9]+$", x)
  exponent[is_sci] <- as.numeric(sub("^.*e", "", x[is_sci]))
  decimals <- ifelse(regexpr("\\.", mantissa) == -1, 0, nchar(mantissa) - regexpr("\\.", mantissa))
  return(pmax(decimals - exponent, 0))
}

### methods
#' Prints a z-curve data object
#' @param x z-curve data object
#' @param ... Additional arguments
#' @export  print.zcurve_data
#' @rawNamespace S3method(print, zcurve_data)
#' @seealso [zcurve_data()]
print.zcurve_data <- function(x, ...){
  cat(paste0("Object of class z-curve data with ", nrow(x$precise), " precise and ", nrow(x$censored), " censored p-values.\n\n"))
  cat("Precise p-values:\n")
  print(x$precise, ...)
  cat("\n")
  cat("Censored p-values:\n")
  print(x$censored, ...)
}

#' Prints first few rows of a z-curve data object
#' @param x z-curve data object
#' @param ... Additional arguments
#' @export  head.zcurve_data
#' @rawNamespace S3method(head, zcurve_data)
#' @seealso [zcurve_data()]
#' @importFrom utils head
head.zcurve_data <- function(x, ...){
  cat(paste0("Object of class z-curve data with ", nrow(x$precise), " precise and ", nrow(x$censored), " censored p-values.\n\n"))
  cat("Precise p-values:\n")
  print(head(x$precise, ...))
  cat("\n")
  cat("Censored p-values:\n")
  print(head(x$censored, ...))
}
