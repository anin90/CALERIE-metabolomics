################################################
# RefMet API Function
################################################

# ---- RefMet API Function ----
base_url <- "https://www.metabolomicsworkbench.org/databases/refmet/name_to_refmet_new_minID.php?metabolite_name="
fetch_refmet_api <- function(metabolite, n_retry = 5, wait = 2) {
  encoded_name <- URLencode(metabolite, reserved = TRUE)
  url <- paste0(base_url, encoded_name)
  
  for (i in 1:n_retry) {
    try({
      response <- GET(url, timeout(20))
      if (status_code(response) == 200) {
        txt <- content(response, "text", encoding = "UTF-8")
        if (nchar(txt) > 0) {
          return(
            readr::read_tsv(
              I(txt),
              col_types = readr::cols(.default = readr::col_character()),
              show_col_types = FALSE) %>%
              mutate(across(everything(), as.character), Input_Name = metabolite)
          )
        }
      }
    }, silent = TRUE)
    
    message("Retry ", i, " for: ", metabolite)
    Sys.sleep(wait)
  }
  
  message("❌ Failed after retries: ", metabolite)
  return(NULL)
}