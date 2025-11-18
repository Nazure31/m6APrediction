#' Encode DNA strings into position-wise factors
#'
#' @description
#' Convert input DNA strings (e.g. 5-mer sequences) into a data.frame
#' of position-wise nucleotide factors that can be used as features
#' for machine learning models.
#'
#' @param dna_strings A character vector of DNA sequences. All sequences
#'   must have the same length and consist of the characters "A", "T",
#'   "C", and "G".
#'
#' @return
#' A data.frame where each row corresponds to one input sequence and
#' each column corresponds to one nucleotide position (nt_pos1, nt_pos2, ...).
#' The values are factors with levels \code{c("A", "T", "C", "G")}.
#'
#' @export
#'
#' @examples
#' example_seqs <- c("ATCGA", "GGGTT")
#' encoded <- dna_encoding(example_seqs)
#' head(encoded)
dna_encoding <- function(dna_strings){
  nn <- nchar( dna_strings[1] )
  seq_m <- matrix( unlist( strsplit(dna_strings, "") ), ncol = nn, byrow = TRUE)
  colnames(seq_m) <- paste0("nt_pos", 1:nn)
  seq_df <- as.data.frame(seq_m)
  seq_df[] <- lapply(seq_df, factor, levels = c("A", "T", "C", "G"))
  return(seq_df)
}

#' Predict m6A status for multiple sites
#'
#' @description
#' Use a pre-trained machine learning model (typically a random forest)
#' to predict m6A modification status for multiple candidate sites based
#' on sequence and genomic features.
#'
#' @param ml_fit A fitted classification model object used for prediction,
#'   usually a \code{randomForest} model trained on m6A features.
#' @param feature_df A data.frame containing the input features for each
#'   candidate site. It must include the following columns:
#'   \code{gc_content}, \code{RNA_type}, \code{RNA_region},
#'   \code{exon_length}, \code{distance_to_junction},
#'   \code{evolutionary_conservation}, and \code{DNA_5mer}.
#'   The \code{DNA_5mer} column should contain equal-length DNA strings.
#' @param positive_threshold A numeric value between 0 and 1 specifying
#'   the probability cutoff for classifying a site as \code{"Positive"}.
#'   The default is 0.5.
#'
#' @return
#' A data.frame based on \code{feature_df} with two additional columns:
#' \itemize{
#'   \item \code{predicted_m6A_prob}: predicted probability of being m6A-positive;
#'   \item \code{predicted_m6A_status}: factor with levels
#'     \code{c("Negative", "Positive")} giving the predicted class.
#' }
#'
#' @import randomForest
#' @export
#'
#' @examples
#' # Load pre-trained model and example input features from the package
#' rf_fit <- readRDS(system.file("extdata", "rf_fit.rds",
#'                               package = "m6APrediction"))
#' input_df <- read.csv(system.file("extdata", "m6A_input_example.csv",
#'                                  package = "m6APrediction"))
#'
#' # Run batch prediction on multiple sites
#' res <- prediction_multiple(ml_fit = rf_fit, feature_df = input_df,
#'                            positive_threshold = 0.5)
#' head(res)
prediction_multiple <- function(ml_fit, feature_df, positive_threshold = 0.5){
  stopifnot(all(c("gc_content", "RNA_type", "RNA_region", "exon_length", "distance_to_junction", "evolutionary_conservation", "DNA_5mer") %in% colnames(feature_df))) #Check errors if incorrect column names of input data.frame
  feature_df$RNA_type   <- factor(feature_df$RNA_type,   levels = c("mRNA","lincRNA","lncRNA","pseudogene"))
  feature_df$RNA_region <- factor(feature_df$RNA_region, levels = c("CDS","intron","3'UTR","5'UTR"))
  enc <- dna_encoding(feature_df$DNA_5mer)
  newdata <- cbind(feature_df, enc)
  p <- predict(ml_fit, newdata = newdata, type = "prob")[, "Positive"]
  feature_df$predicted_m6A_prob <- p
  feature_df$predicted_m6A_status <- factor(ifelse(p > positive_threshold, "Positive", "Negative"),
                                            levels = c("Negative","Positive"))
  return(feature_df) #return a data.frame with supplied columns of predicted m6A prob and predicted m6A status
}

#' Predict m6A status for a single site
#'
#' @description
#' Use the pre-trained m6A prediction model to predict the modification
#' status for a single candidate site based on its sequence and genomic
#' features. Internally this function constructs a one-row data.frame
#' and calls \code{prediction_multiple()}.
#'
#' @param ml_fit A fitted classification model object used for prediction,
#'   usually a \code{randomForest} model trained on m6A-related features.
#' @param gc_content Numeric value giving the GC content of the site
#'   or its surrounding region.
#' @param RNA_type Character string specifying the RNA type, one of
#'   \code{"mRNA"}, \code{"lincRNA"}, \code{"lncRNA"}, or \code{"pseudogene"}.
#' @param RNA_region Character string specifying the RNA region of the site,
#'   one of \code{"CDS"}, \code{"intron"}, \code{"3'UTR"}, or \code{"5'UTR"}.
#' @param exon_length Numeric value giving the exon length.
#' @param distance_to_junction Numeric value giving the distance from the
#'   site to the nearest exon–intron junction.
#' @param evolutionary_conservation Numeric score describing evolutionary
#'   conservation at the site.
#' @param DNA_5mer A character string containing the 5-mer DNA sequence
#'   around the site (e.g. "ATCGA").
#' @param positive_threshold A numeric value between 0 and 1 specifying
#'   the probability cutoff for classifying the site as \code{"Positive"}.
#'   The default is 0.5.
#'
#' @return
#' A named vector of length 2 containing:
#' \itemize{
#'   \item \code{predicted_m6A_prob}: predicted probability of being m6A-positive;
#'   \item \code{predicted_m6A_status}: predicted class label as a character
#'     string, either \code{"Negative"} or \code{"Positive"}.
#' }
#'
#' @export
#'
#' @examples
#' # Load pre-trained model and example input from the package
#' rf_fit <- readRDS(system.file("extdata", "rf_fit.rds",
#'                               package = "m6APrediction"))
#' input_df <- read.csv(system.file("extdata", "m6A_input_example.csv",
#'                                  package = "m6APrediction"))
#'
#' # Use the first row as an example single site
#' one <- input_df[1, ]
#' prediction_single(
#'   ml_fit = rf_fit,
#'   gc_content = one$gc_content,
#'   RNA_type = as.character(one$RNA_type),
#'   RNA_region = as.character(one$RNA_region),
#'   exon_length = one$exon_length,
#'   distance_to_junction = one$distance_to_junction,
#'   evolutionary_conservation = one$evolutionary_conservation,
#'   DNA_5mer = as.character(one$DNA_5mer),
#'   positive_threshold = 0.5
#' )
prediction_single <- function(ml_fit, gc_content, RNA_type, RNA_region, exon_length, distance_to_junction, evolutionary_conservation, DNA_5mer, positive_threshold = 0.5){
  one_row <- data.frame(
    gc_content = gc_content,
    RNA_type = factor(RNA_type, levels = c("mRNA","lincRNA","lncRNA","pseudogene")),
    RNA_region = factor(RNA_region, levels = c("CDS","intron","3'UTR","5'UTR")),
    exon_length = exon_length,
    distance_to_junction = distance_to_junction,
    evolutionary_conservation = evolutionary_conservation,
    DNA_5mer = DNA_5mer,
    stringsAsFactors = FALSE
  )

  res <- prediction_multiple(ml_fit, one_row, positive_threshold)

  returned_vector <- c(
    predicted_m6A_prob = res$predicted_m6A_prob[1],
    predicted_m6A_status = as.character(res$predicted_m6A_status[1])
  )
  return(returned_vector) #return a named vector with values for predicted m6A prob and predicted m6A status
}
