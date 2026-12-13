## ---- Some Useful Functions for Federated Summaries

#Table 1 Decomp:
tab_decomp <- function(table) {
  
  results_list <- list()  # Prepare an empty list to store results

  
#First Do Continuous Table  
if (!is.null(table$ContTable)) {
  strata <- rownames(table$ContTable)
  for (i in strata) {
    # Extract the relevant names and data for the current strata
    rows <- rownames(table$ContTable[[i]])
    cols <- colnames(table$ContTable[[i]])
    
    x <- as_tibble(table$ContTable[[i]])
    colnames(x) <- cols
    
    # Create a new tibble with the desired structure
    x <- x |>
      mutate(
        strata = i, 
        variable = rows) |>
      relocate(strata, variable, .before = 1)
    
    results_list[[i]] <- x  # Append result to the list
  }
  # Combine all results into a single tibble
  cont_table <- rowbind(results_list)
  
} else {
  cat('\n No Continuous Table for These Variables\n')
  cont_table <- NULL  # Assign NULL if there are no continuous tables
} 
  #Now Categorical Table
 results_list <- list() #Reinitialize List
if (!is.null(table$CatTable)) {  
    strata <- rownames(table$CatTable)
  for (i in strata) {
    category <- table$MetaData$varFactors
    for (z in category) {
    # Extract the relevant names and data for the current strata
    rows <- rownames(table$CatTable[[i]][[z]])
    cols <- colnames(table$CatTable[[i]][[z]])
    
    x <- as_tibble(table$CatTable[[i]][[z]])
    colnames(x) <- cols
    
    # Create a new tibble with the desired structure
    x <- x |>
      mutate(
        strata = i, 
        variable = z) |>
      relocate(strata, variable, level, .before = 1)
    
    results_list[[length(results_list) + 1]] <- x  # Append result to the list
    }
      }
  # Combine all results into a single tibble
  cat_table <- rowbind(results_list)
} else {
  cat('\n No Categorical Table for These Variables\n')
  cat_table <- NULL  # Assign NULL if there are no categorical tables
} 
  #Put Two Tables into  a List
  table_list <- list(continuous = cont_table, categorical = cat_table)
  return(table_list)
  }