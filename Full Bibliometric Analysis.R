# Step 9.1: Install required packages
install.packages("revtools")

# Load packages
library(revtools)
library(bibliometrix)
library(dplyr)
library(stringr)

# Set working directory
setwd("C:/Users/User/Downloads/Bibliography analysis")

# Check available files
list.files()

# Import OpenAlex
openalex_raw <- read_bibliography("Openalex.ris")

# Import Europe PMC
europepmc_raw <- read_bibliography("europepmc.ris")

# Import PubMed
pubmed_raw <- read_bibliography("pubmed-DiabeticFo-set.nbib")

# Check imported record counts
cat("OpenAlex:", nrow(openalex_raw), "\n")
cat("Europe PMC:", nrow(europepmc_raw), "\n")
cat("PubMed:", nrow(pubmed_raw), "\n")

cat("Total records:",
    nrow(openalex_raw) + nrow(europepmc_raw) + nrow(pubmed_raw))


# Add database source identification

openalex_raw$database <- "OpenAlex"
europepmc_raw$database <- "Europe PMC"
pubmed_raw$database <- "PubMed"

# Re-create merged dataset with source information

merged_data <- bind_rows(
  openalex_raw,
  europepmc_raw,
  pubmed_raw
)

# Verify database-wise record counts

table(merged_data$database)

# Verify total records

nrow(merged_data)

# Count missing DOI values

missing_doi <- sum(
  is.na(merged_data$doi) |
    trimws(merged_data$doi) == ""
)

# Count available DOI values

available_doi <- nrow(merged_data) - missing_doi

# Display results

cat("Total records:", nrow(merged_data), "\n")
cat("Available DOI:", available_doi, "\n")
cat("Missing DOI:", missing_doi, "\n")



# Display records with missing DOI

missing_doi_records <- merged_data[
  is.na(merged_data$doi) |
    trimws(merged_data$doi) == "",
]

View(missing_doi_records)


# Standardise DOI format

merged_data$doi_clean <- tolower(
  trimws(as.character(merged_data$doi))
)

# Remove DOI URL prefixes
merged_data$doi_clean <- gsub(
  "^https?://(dx\\.)?doi\\.org/",
  "",
  merged_data$doi_clean
)

# Remove doi: prefix
merged_data$doi_clean <- gsub(
  "^doi:\\s*",
  "",
  merged_data$doi_clean
)

# Identify duplicate DOI records

doi_present <- !is.na(merged_data$doi_clean) &
  merged_data$doi_clean != ""

duplicate_doi_records <- merged_data[
  doi_present &
    (
      duplicated(merged_data$doi_clean) |
        duplicated(merged_data$doi_clean, fromLast = TRUE)
    ),
]

# Display results

cat("Records with DOI:", sum(doi_present), "\n")

cat("Records involved in duplicate DOI groups:",
    nrow(duplicate_doi_records), "\n")

cat("Number of duplicate DOI groups:",
    length(unique(duplicate_doi_records$doi_clean)), "\n")

# View duplicate records

View(duplicate_doi_records[
  , c("database", "title", "year", "doi_clean")
])


sum(doi_present)

nrow(duplicate_doi_records)

length(unique(duplicate_doi_records$doi_clean))



# Summarise duplicate DOI groups

doi_duplicate_summary <- duplicate_doi_records %>%
  group_by(doi_clean) %>%
  summarise(
    total_records = n(),
    databases = paste(sort(unique(database)),
                      collapse = " | "),
    titles = paste(unique(title),
                   collapse = " || "),
    .groups = "drop"
  ) %>%
  arrange(desc(total_records))

# Display duplicate groups

print(doi_duplicate_summary, n = Inf)

# Open in RStudio Viewer

View(doi_duplicate_summary)


# Create detailed duplicate comparison table

doi_duplicate_details <- duplicate_doi_records %>%
  select(
    doi_clean,
    database,
    title,
    year,
    author,
    journal,
    abstract
  ) %>%
  arrange(doi_clean, database)

# Display complete duplicate details

View(doi_duplicate_details)

doi_quality_check <- doi_duplicate_details %>%
  group_by(doi_clean) %>%
  summarise(
    records = n(),
    title_versions = n_distinct(title, na.rm = TRUE),
    year_versions = n_distinct(year, na.rm = TRUE),
    author_versions = n_distinct(author, na.rm = TRUE),
    journal_versions = n_distinct(journal, na.rm = TRUE),
    databases = paste(sort(unique(database)), collapse = " | "),
    .groups = "drop"
  )

print(doi_quality_check, n = Inf)

View(doi_quality_check)


# Compare title variations for each DOI

title_comparison <- doi_duplicate_details %>%
  group_by(doi_clean) %>%
  summarise(
    title_details = paste(
      paste(database, title, sep = " : "),
      collapse = "\n\n"
    ),
    .groups = "drop"
  )

print(title_comparison, n = Inf, width = Inf)

View(title_comparison)

# Display every title without truncation

for (i in seq_len(nrow(doi_duplicate_details))) {
  
  cat("\n====================================\n")
  cat("DOI:", doi_duplicate_details$doi_clean[i], "\n")
  cat("Database:", doi_duplicate_details$database[i], "\n")
  cat("Title:", doi_duplicate_details$title[i], "\n")
}


# Normalise titles for comparison

doi_duplicate_details <- doi_duplicate_details %>%
  mutate(
    title_normalised = title %>%
      str_to_lower() %>%
      str_replace_all("[[:punct:]]", " ") %>%
      str_squish()
  )

# Step 1: Create normalised titles

doi_duplicate_details <- doi_duplicate_details %>%
  mutate(
    title_normalised = title %>%
      str_to_lower() %>%
      str_replace_all("[[:punct:]]", " ") %>%
      str_squish()
  )

# Step 2: Check title consistency

title_match_check <- doi_duplicate_details %>%
  group_by(doi_clean) %>%
  summarise(
    records = n(),
    normalised_title_versions =
      n_distinct(title_normalised),
    databases = paste(
      sort(unique(database)),
      collapse = " | "
    ),
    .groups = "drop"
  )

# Step 3: Display results

print(title_match_check, n = Inf)

# Step 4: Count matching groups

cat(
  "\nGroups with matching normalised titles:",
  sum(title_match_check$normalised_title_versions == 1),
  "\n"
)


# Compare metadata completeness using available columns

metadata_fields <- c(
  "title",
  "year",
  "author",
  "journal",
  "abstract"
)

metadata_check <- doi_duplicate_details %>%
  mutate(
    metadata_score = rowSums(
      across(
        all_of(metadata_fields),
        ~ !is.na(.) & trimws(as.character(.)) != ""
      )
    )
  ) %>%
  select(
    doi_clean,
    database,
    title,
    year,
    author,
    journal,
    abstract,
    metadata_score
  ) %>%
  arrange(doi_clean, desc(metadata_score))

View(metadata_check)


# Create a simple score table
score_table <- metadata_check %>%
  select(doi_clean, database, metadata_score)

# Open results in RStudio Viewer
View(score_table)

# Calculate database-wise completeness
database_summary <- metadata_check %>%
  group_by(database) %>%
  summarise(
    total_records = n(),
    average_score = mean(metadata_score),
    minimum_score = min(metadata_score),
    maximum_score = max(metadata_score),
    .groups = "drop"
  )

# Open summary in Viewer
View(database_summary)

# Find records with incomplete metadata

incomplete_records <- metadata_check %>%
  filter(metadata_score < 5)

# Display incomplete records
View(incomplete_records)

# Identify exactly which field is missing

incomplete_field_check <- incomplete_records %>%
  mutate(
    missing_fields = apply(
      select(., all_of(metadata_fields)),
      1,
      function(x) {
        paste(
          names(x)[is.na(x) | trimws(as.character(x)) == ""],
          collapse = ", "
        )
      }
    )
  ) %>%
  select(doi_clean, database, title, metadata_score, missing_fields)

View(incomplete_field_check)



# Check all records for the two affected DOIs

affected_dois <- incomplete_records$doi_clean

affected_records <- doi_duplicate_details %>%
  filter(doi_clean %in% affected_dois) %>%
  mutate(
    abstract_available = !is.na(abstract) &
      trimws(abstract) != ""
  ) %>%
  select(
    doi_clean,
    database,
    title,
    abstract_available
  ) %>%
  arrange(doi_clean, database)

View(affected_records)


# Display all records without DOI

View(
  missing_doi_records %>%
    select(
      database,
      title,
      year,
      author,
      journal,
      abstract
    )
)


# Step 1: Normalise all titles

all_title_check <- merged_data %>%
  mutate(
    title_normalised = title %>%
      str_to_lower() %>%
      str_replace_all("[^[:alnum:]]+", " ") %>%
      str_squish()
  )

# Step 2: Separate records with and without DOI

no_doi_titles <- all_title_check %>%
  filter(is.na(doi) | trimws(doi) == "")

doi_titles <- all_title_check %>%
  filter(!is.na(doi), trimws(doi) != "")

# Step 3: Find exact title matches

no_doi_title_matches <- inner_join(
  no_doi_titles,
  doi_titles,
  by = "title_normalised",
  suffix = c("_no_doi", "_with_doi")
)

# Step 4: Display matching records

cat("Exact title matches:", nrow(no_doi_title_matches), "\n")

View(
  no_doi_title_matches %>%
    select(
      title_normalised,
      database_no_doi,
      title_no_doi,
      database_with_doi,
      title_with_doi
    )
)


# Check metadata scores within duplicate DOI groups

duplicate_score_review <- metadata_check %>%
  group_by(doi_clean) %>%
  summarise(
    records = n(),
    highest_score = max(metadata_score),
    lowest_score = min(metadata_score),
    tied_best_records = sum(
      metadata_score == max(metadata_score)
    ),
    .groups = "drop"
  )

print(duplicate_score_review, n = Inf)


# Compare missing metadata by database

duplicate_missing_summary <- doi_duplicate_details %>%
  group_by(database) %>%
  summarise(
    total_records = n(),
    missing_title = sum(is.na(title) | trimws(title) == ""),
    missing_year = sum(is.na(year) | trimws(as.character(year)) == ""),
    missing_author = sum(is.na(author) | trimws(author) == ""),
    missing_journal = sum(is.na(journal) | trimws(journal) == ""),
    missing_abstract = sum(is.na(abstract) | trimws(abstract) == ""),
    .groups = "drop"
  )

print(duplicate_missing_summary)

duplicate_missing_summary %>%
  select(database, total_records, missing_abstract) %>%
  print(n = Inf, width = Inf)


# Separate records with DOI

records_with_doi <- merged_data %>%
  filter(
    !is.na(doi_clean),
    trimws(doi_clean) != ""
  )

# Separate records without DOI

records_without_doi <- merged_data %>%
  filter(
    is.na(doi_clean) |
      trimws(doi_clean) == ""
  )

# Verify

cat("Records with DOI:", nrow(records_with_doi), "\n")
cat("Records without DOI:", nrow(records_without_doi), "\n")


# Count unique DOI values
unique_doi_count <- n_distinct(records_with_doi$doi_clean)

# Count duplicate DOI rows
duplicate_doi_count <- sum(
  duplicated(records_with_doi$doi_clean)
)

# Display results
cat("Total records with DOI:", nrow(records_with_doi), "\n")
cat("Unique DOI values:", unique_doi_count, "\n")
cat("Duplicate DOI records:", duplicate_doi_count, "\n")


# Keep original data unchanged
records_with_doi_original <- records_with_doi

# Remove duplicate DOI records
deduplicated_doi <- records_with_doi %>%
  distinct(doi_clean, .keep_all = TRUE)

# Verify
cat("Records before deduplication:",
    nrow(records_with_doi), "\n")

cat("Records after deduplication:",
    nrow(deduplicated_doi), "\n")

cat("Duplicates removed:",
    nrow(records_with_doi) - nrow(deduplicated_doi), "\n")


# Combine deduplicated DOI records and records without DOI

combined_records <- bind_rows(
  deduplicated_doi,
  records_without_doi
)

# Verify total records

cat("Unique DOI records:", nrow(deduplicated_doi), "\n")
cat("Records without DOI:", nrow(records_without_doi), "\n")
cat("Combined records:", nrow(combined_records), "\n")


# Display the 11 records
View(no_doi_review)




# Step 1: Create normalised titles

no_doi_review <- no_doi_review %>%
  mutate(
    title_normalised = str_squish(
      str_to_lower(
        str_replace_all(title, "[[:punct:]]", " ")
      )
    )
  )

# Step 2: Verify the new column

print(names(no_doi_review))

# Step 3: Check duplicate titles

no_doi_duplicates <- no_doi_review %>%
  group_by(title_normalised) %>%
  filter(n() > 1) %>%
  ungroup()

# Step 4: Display results

cat("Total records without DOI:",
    nrow(no_doi_review), "\n")

cat("Duplicate title records:",
    nrow(no_doi_duplicates), "\n")


# Check duplicate DOI values in combined dataset

combined_doi_duplicates <- combined_records %>%
  filter(!is.na(doi_clean), doi_clean != "") %>%
  count(doi_clean) %>%
  filter(n > 1)

cat("Remaining duplicate DOI groups:",
    nrow(combined_doi_duplicates), "\n")

cat("Final combined records:",
    nrow(combined_records), "\n")


# Check missing metadata

metadata_summary <- combined_records %>%
  summarise(
    Total_Records = n(),
    Missing_Title = sum(is.na(title) | trimws(title) == ""),
    Missing_Year = sum(is.na(year) | trimws(as.character(year)) == ""),
    Missing_Author = sum(is.na(author) | trimws(author) == ""),
    Missing_Journal = sum(is.na(journal) | trimws(journal) == ""),
    Missing_Abstract = sum(is.na(abstract) | trimws(abstract) == ""),
    Missing_Keywords = sum(is.na(keywords) | trimws(keywords) == "")
  )

print(metadata_summary)


# Identify records with missing author or journal

missing_critical_metadata <- combined_records %>%
  filter(
    is.na(author) | trimws(author) == "" |
      is.na(journal) | trimws(journal) == ""
  ) %>%
  select(database, title, year, author, journal, doi_clean)

# Display records

print(as.data.frame(missing_critical_metadata))


combined_records <- combined_records %>%
  mutate(
    author = case_when(
      doi_clean == "10.56726/irjmets38945" ~
        "Kannan, N.; Kaviprakash, T. A.; Kumaravel, R.; Poovarasan, S.; Prathab, J.",
      TRUE ~ author
    ),
    journal = case_when(
      doi_clean == "10.56726/irjmets38945" ~
        "International Research Journal of Modernization in Engineering Technology and Science",
      TRUE ~ journal
    )
  )

combined_records <- combined_records %>%
  mutate(
    author = case_when(
      doi_clean == "10.56726/irjmets38945" ~
        "Kannan, N.; Kaviprakash, T. A.; Kumaravel, R.; Poovarasan, S.; Prathab, J.",
      TRUE ~ author
    ),
    journal = case_when(
      doi_clean == "10.56726/irjmets38945" ~
        "International Research Journal of Modernization in Engineering Technology and Science",
      TRUE ~ journal
    )
  )
combined_records %>%
  filter(doi_clean == "10.56726/irjmets38945") %>%
  select(title, author, journal)


combined_records %>%
  filter(
    doi_clean %in% c(
      "10.37766/inplasy2025.2.0066",
      "10.1109/incode70499.2026.11826465",
      "10.6837/ncnu202500048"
    )
  ) %>%
  select(title, year, author, journal, doi_clean)

combined_records %>%
  filter(
    str_detect(
      str_to_lower(title),
      "advancing diabetic foot ulcer care"
    )
  ) %>%
  select(title, year, journal, doi_clean)


combined_records %>%
  filter(
    doi_clean == "10.3390/healthcare13060648"
  ) %>%
  select(title, year, journal, doi_clean)


# Create the published review record

published_review <- combined_records[1, ]

published_review[,] <- NA

published_review$title <-
  "Advancing Diabetic Foot Ulcer Care: AI and Generative AI Approaches for Classification, Prediction, Segmentation and Detection"

published_review$year <- "2025"

published_review$author <-
  "Alkhalefah, Suhaylah; AlTuraiki, Isra; Altwaijry, Najwa"

published_review$journal <- "Healthcare"

published_review$volume <- "13"

published_review$issue <- "6"

published_review$pages <- "648"

published_review$doi <-
  "10.3390/healthcare13060648"

published_review$doi_clean <-
  "10.3390/healthcare13060648"

published_review$database <- "PubMed"

# Add the published review to the dataset

combined_records <- bind_rows(
  combined_records,
  published_review
)

# Verify

cat("Updated total records:",
    nrow(combined_records), "\n")


combined_records %>%
  filter(
    doi_clean == "10.3390/healthcare13060648"
  ) %>%
  select(
    title, year, author, journal,
    volume, issue, pages, doi_clean, database
  )

combined_records <- combined_records %>%
  mutate(
    database = if_else(
      doi_clean == "10.3390/healthcare13060648",
      "Manually added",
      database
    )
  )


combined_records %>%
  filter(doi_clean == "10.3390/healthcare13060648") %>%
  select(title, doi_clean, database)


metadata_summary <- combined_records %>%
  summarise(
    Total_Records = n(),
    Missing_Title = sum(is.na(title) | trimws(title) == ""),
    Missing_Year = sum(is.na(year) | trimws(as.character(year)) == ""),
    Missing_Author = sum(is.na(author) | trimws(author) == ""),
    Missing_Journal = sum(is.na(journal) | trimws(journal) == ""),
    Missing_Abstract = sum(is.na(abstract) | trimws(abstract) == ""),
    Missing_Keywords = sum(is.na(keywords) | trimws(keywords) == "")
  )

print(metadata_summary)


missing_metadata_review <- combined_records %>%
  filter(
    is.na(journal) | trimws(journal) == "" |
      is.na(keywords) | trimws(keywords) == ""
  ) %>%
  select(
    title,
    year,
    author,
    journal,
    keywords,
    doi_clean,
    database
  )

print(as.data.frame(missing_metadata_review))


combined_records <- combined_records %>%
  mutate(
    keywords = if_else(
      doi_clean == "10.3390/healthcare13060648",
      "diabetic foot ulcers; artificial intelligence; machine learning; generative AI; mobile applications",
      keywords
    )
  )

combined_records %>%
  filter(doi_clean == "10.3390/healthcare13060648") %>%
  select(title, journal, keywords)


combined_records %>%
  filter(
    doi_clean %in% c(
      "10.37766/inplasy2025.2.0066",
      "10.1109/incode70499.2026.11826465",
      "10.6837/ncnu202500048"
    )
  ) %>%
  select(
    title,
    year,
    author,
    journal,
    doi_clean,
    database,
    type
  )


combined_records <- combined_records %>%
  filter(
    !doi_clean %in% c(
      "10.37766/inplasy2025.2.0066",
      "10.6837/ncnu202500048"
    )
  )

cat("Records remaining:", nrow(combined_records))



combined_records <- combined_records %>%
  mutate(
    title_normalised = str_squish(
      str_to_lower(
        str_replace_all(title, "[[:punct:]]", " ")
      )
    )
  )

title_duplicates <- combined_records %>%
  group_by(title_normalised) %>%
  filter(n() > 1) %>%
  ungroup()

cat("Duplicate title records:", nrow(title_duplicates))


View(year_summary)
range(as.numeric(combined_records$year), na.rm = TRUE)

document_type_summary <- combined_records %>%
  count(type, sort = TRUE)

View(document_type_summary)


other_type_records <- combined_records %>%
  filter(
    is.na(type) |
      !type %in% c("JOUR", "CPAPER")
  ) %>%
  select(
    title,
    year,
    author,
    journal,
    type,
    doi_clean,
    database
  )

View(other_type_records)


View(
  other_type_records %>%
    select(type, title, year, journal, doi_clean) %>%
    arrange(type)
)


write.csv(
  other_type_records %>%
    select(type, title, year, journal, doi_clean),
  "other_type_records_review.csv",
  row.names = FALSE
)


combined_records <- combined_records %>%
  mutate(
    screening_status = case_when(
      type == "JOUR" ~ "Include - Journal",
      type == "CPAPER" ~ "Include - Conference",
      type == "THES" ~ "Exclude - Thesis",
      type == "CHAP" ~ "Exclude - Book Chapter",
      type == "BOOK" ~ "Exclude - Book",
      type == "DATA" ~ "Exclude - Dataset",
      type == "ABST" ~ "Exclude - Abstract Only",
      TRUE ~ "Needs Verification"
    )
  )


combined_records %>%
  count(screening_status, sort = TRUE)


verification_records <- combined_records %>%
  filter(screening_status == "Needs Verification") %>%
  select(
    title,
    year,
    author,
    journal,
    type,
    doi_clean,
    database
  )

View(verification_records)


combined_records <- combined_records %>%
  mutate(
    screening_status = case_when(
      doi_clean %in% c(
        "10.3390/s23208511",
        "10.1007/s10278-024-01193-9",
        "10.3389/fendo.2026.1986875",
        "10.3389/fendo.2026.1940557",
        "10.3390/healthcare13060648"
      ) ~ "Include - Verified",
      
      doi_clean %in% c(
        "10.1038/s41598-025-07774-0"
      ) ~ "Exclude - Not DFU Segmentation",
      
      TRUE ~ screening_status
    )
  )


combined_records %>%
  count(screening_status, sort = TRUE)

combined_records %>%
  filter(screening_status == "Include - Verified") %>%
  select(title, year, doi_clean)


combined_records %>%
  filter(screening_status == "Needs Verification") %>%
  select(
    title,
    year,
    author,
    journal,
    doi_clean,
    database
  ) %>%
  View()



combined_records <- combined_records %>%
  mutate(
    screening_status = case_when(
      doi_clean == "10.1016/j.compbiomed.2025.110172" ~
        "Include - Verified",
      
      title == "A Unified Deep Learning Framework for Simultaneous Segmentation and Multiclass Classification of Chronic Wounds" ~
        "Exclude - Dissertation",
      
      TRUE ~ screening_status
    )
  )


combined_records %>%
  filter(
    doi_clean == "10.1016/j.compbiomed.2025.110172" |
      str_detect(title, regex("Unified Deep Learning Framework", ignore_case = TRUE))
  ) %>%
  select(title, screening_status)


combined_records <- combined_records %>%
  mutate(
    screening_status = if_else(
      str_detect(
        title,
        regex("Unified Deep Learning Framework", ignore_case = TRUE)
      ),
      "Exclude - Dissertation",
      screening_status
    )
  )

combined_records %>%
  filter(
    str_detect(
      title,
      regex("Unified Deep Learning Framework", ignore_case = TRUE)
    )
  ) %>%
  select(title, year, screening_status)

combined_records %>%
  filter(
    doi_clean %in% c(
      "10.17605/osf.io/4hwwp",
      "10.17605/osf.io/uwy9m",
      "10.17605/osf.io/kv3sp",
      "10.17605/osf.io/mwd5q"
    )
  ) %>%
  select(title, year, author, doi_clean, journal)


combined_records %>%
  filter(
    doi_clean %in% c(
      "10.17605/osf.io/4hwwp",
      "10.17605/osf.io/uwy9m",
      "10.17605/osf.io/kv3sp",
      "10.17605/osf.io/mwd5q"
    )
  ) %>%
  select(
    title,
    year,
    author,
    journal,
    doi_clean,
    screening_status
  )


combined_records <- combined_records %>%
  mutate(
    screening_status = if_else(
      doi_clean == "10.17605/osf.io/mwd5q",
      "Exclude - Clinical Follow-up",
      screening_status
    )
  )

combined_records %>%
  filter(
    str_detect(title, regex("Evaluating machine learning methods", ignore_case = TRUE))
  ) %>%
  select(title, year, doi_clean, screening_status)


combined_records %>%
  filter(
    doi_clean %in% c(
      "10.17605/osf.io/4hvwp",
      "10.17605/osf.io/uwy9m",
      "10.17605/osf.io/kv3sp",
      "10.17605/osf.io/mwd5q"
    )
  ) %>%
  select(title, year, doi_clean, screening_status)

osf_pending <- combined_records %>%
  filter(
    doi_clean %in% c(
      "10.17605/osf.io/4hvwp",
      "10.17605/osf.io/uwy9m",
      "10.17605/osf.io/kv3sp"
    )
  )

write.csv(
  osf_pending,
  "OSF_pending_verification.csv",
  row.names = FALSE
)


combined_records <- combined_records %>%
  mutate(
    screening_status = case_when(
      doi_clean %in% c(
        "10.17605/osf.io/4hvwp",
        "10.17605/osf.io/uwy9m"
      ) ~ "Exclude - Review Protocol",
      TRUE ~ screening_status
    )
  )

combined_records %>%
  filter(
    doi_clean %in% c(
      "10.17605/osf.io/4hvwp",
      "10.17605/osf.io/uwy9m",
      "10.17605/osf.io/kv3sp"
    )
  ) %>%
  select(title, doi_clean, screening_status)

combined_records <- combined_records %>%
  mutate(
    screening_status = case_when(
      doi_clean %in% c(
        "10.17605/osf.io/4hvwp",
        "10.17605/osf.io/uwy9m",
        "10.17605/osf.io/kv3sp"
      ) ~ "Exclude - Not Formally Published",
      TRUE ~ screening_status
    )
  )


combined_records %>%
  filter(str_detect(doi_clean, "10.17605/osf.io")) %>%
  select(title, type, journal, doi_clean, screening_status)


combined_records %>%
  filter(
    doi_clean == "10.12435/j.issn.2095-5227.26050603"
  ) %>%
  select(title, year, journal, doi_clean)


combined_records <- combined_records %>%
  mutate(
    screening_status = case_when(
      doi_clean == "10.17605/osf.io/f5yr8" ~
        "Needs Verification - Journal Accepted",
      TRUE ~ screening_status
    )
  )

combined_records %>%
  filter(doi_clean == "10.17605/osf.io/f5yr8") %>%
  select(title, year, journal, doi_clean, screening_status)


combined_records %>%
  filter(str_detect(screening_status, "Needs Verification")) %>%
  select(title, year, type, journal, doi_clean, screening_status)


combined_records %>%
  count(screening_status, sort = TRUE)


na_records <- combined_records %>%
  filter(is.na(screening_status)) %>%
  select(title, year, type, journal, author, doi_clean)

View(na_records)



na_records <- combined_records %>%
  filter(is.na(screening_status)) %>%
  select(
    title,
    year,
    type,
    journal,
    author,
    doi_clean,
    abstract
  )

write.csv(
  na_records,
  "NA_records_for_screening.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)



combined_records <- combined_records %>%
  mutate(
    screening_status = case_when(
      
      str_detect(title, fixed("Machine Learning-Driven Diabetic Foot Ulcer Detection")) ~
        "Needs Verification - Segmentation Role",
      
      str_detect(title, fixed("Development of Infection Category Detection")) ~
        "Exclude - Infection Classification",
      
      str_detect(title, fixed("Desenvolvimento de base de dados")) ~
        "Exclude - Thesis",
      
      str_detect(title, fixed("System Designs for Diabetic Foot Ulcer")) ~
        "Exclude - Thesis",
      
      str_detect(title, fixed("A Unified Deep Learning Framework")) ~
        "Exclude - Dissertation",
      
      str_detect(title, fixed("Segmentation of Charcot")) ~
        "Exclude - Not DFU Wound Segmentation",
      
      str_detect(title, fixed("Diabeettisten jalkojen")) ~
        "Exclude - Thesis",
      
      str_detect(title, fixed("Foot Ulcer Image Based Diabetes Detection")) ~
        "Exclude - Not DFU Segmentation",
      
      str_detect(title, fixed("Entwicklung und Evaluation eines YOLO")) ~
        "Exclude - Thesis",
      
      str_detect(title, fixed("Multiphoton Microscopy")) ~
        "Exclude - Thesis",
      
      str_detect(title, fixed("Red neural convolucional")) ~
        "Exclude - Not DFU Segmentation",
      
      TRUE ~ screening_status
    )
  )


combined_records %>%
  filter(is.na(screening_status)) %>%
  nrow()


combined_records %>%
  count(screening_status, sort = TRUE)


combined_records %>%
  filter(str_detect(screening_status, "Needs Verification")) %>%
  select(
    title,
    year,
    type,
    journal,
    author,
    doi_clean,
    abstract,
    screening_status
  ) %>%
  View()

verification_records <- combined_records %>%
  filter(str_detect(screening_status, "Needs Verification"))

for (i in seq_len(nrow(verification_records))) {
  cat("\n\n====================================\n")
  cat("RECORD:", i, "\n")
  cat("TITLE:", verification_records$title[i], "\n")
  cat("ABSTRACT:\n")
  cat(verification_records$abstract[i], "\n")
}


combined_records <- combined_records %>%
  mutate(
    screening_status = case_when(
      str_detect(title, fixed("Machine Learning-Driven Diabetic Foot Ulcer Detection with YOLOv5")) ~
        "Exclude - Not DFU Segmentation",
      TRUE ~ screening_status
    )
  )

combined_records %>%
  filter(str_detect(screening_status, "Needs Verification"))



title_abstract_screening <- combined_records %>%
  filter(
    screening_status %in% c(
      "Include - Journal",
      "Include - Conference",
      "Include - Verified"
    )
  ) %>%
  mutate(
    relevance_status = "Not Screened",
    exclusion_reason = NA_character_
  ) %>%
  select(
    title,
    abstract,
    year,
    author,
    journal,
    doi_clean,
    database,
    screening_status,
    relevance_status,
    exclusion_reason
  )

nrow(title_abstract_screening)

title_abstract_screening %>%
  summarise(
    total_records = n(),
    missing_abstracts = sum(
      is.na(abstract) | trimws(abstract) == ""
    ),
    available_abstracts = sum(
      !is.na(abstract) & trimws(abstract) != ""
    )
  )

records_with_abstract <- title_abstract_screening %>%
  filter(!is.na(abstract), trimws(abstract) != "")

records_without_abstract <- title_abstract_screening %>%
  filter(is.na(abstract) | trimws(abstract) == "")

nrow(records_with_abstract)
nrow(records_without_abstract)

write.csv(
  records_without_abstract,
  "54_records_missing_abstracts.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

View(records_with_abstract)


for (i in 1:10) {
  cat("\n\n========== RECORD", i, "==========\n")
  cat("TITLE:", records_with_abstract$title[i], "\n")
  cat("ABSTRACT:", records_with_abstract$abstract[i], "\n")
}

records_with_abstract <- records_with_abstract %>%
  mutate(
    relevance_status = if_else(
      row_number() <= 10,
      "Include",
      relevance_status
    ),
    exclusion_reason = if_else(
      row_number() <= 10,
      NA_character_,
      exclusion_reason
    )
  )

table(records_with_abstract$relevance_status)

for (i in 11:20) {
  cat("\n\n========== RECORD", i, "==========\n")
  cat("TITLE:", records_with_abstract$title[i], "\n")
  cat("ABSTRACT:", records_with_abstract$abstract[i], "\n")
}

records_with_abstract <- records_with_abstract %>%
  mutate(
    relevance_status = case_when(
      row_number() %in% 11:19 ~ "Include",
      row_number() == 20 ~ "Exclude",
      TRUE ~ relevance_status
    ),
    exclusion_reason = case_when(
      row_number() == 20 ~ "Main task is classification; segmentation is auxiliary",
      row_number() %in% 11:19 ~ NA_character_,
      TRUE ~ exclusion_reason
    )
  )

table(records_with_abstract$relevance_status)
for (i in 21:30) {
  cat("\n\n========== RECORD", i, "==========\n")
  cat("TITLE:", records_with_abstract$title[i], "\n")
  cat("ABSTRACT:", records_with_abstract$abstract[i], "\n")
}

records_with_abstract <- records_with_abstract %>%
  mutate(
    relevance_status = case_when(
      row_number() %in% c(22:26, 28, 30) ~ "Include",
      row_number() == 21 ~ "Exclude",
      row_number() %in% c(27, 29) ~ "Maybe",
      TRUE ~ relevance_status
    ),
    exclusion_reason = case_when(
      row_number() == 21 ~
        "Mainly thermography classification and risk prediction; no substantial segmentation analysis",
      TRUE ~ exclusion_reason
    )
  )

table(records_with_abstract$relevance_status)


for (i in 31:40) {
  cat("\n\n========== RECORD", i, "==========\n")
  cat("TITLE:", records_with_abstract$title[i], "\n")
  cat("ABSTRACT:", records_with_abstract$abstract[i], "\n")
}

records_with_abstract <- records_with_abstract %>%
  mutate(
    relevance_status = case_when(
      row_number() %in% c(31, 33, 35, 37, 40) ~ "Include",
      row_number() %in% c(32, 34, 36, 38, 39) ~ "Exclude",
      TRUE ~ relevance_status
    ),
    exclusion_reason = case_when(
      row_number() == 32 ~ "Main focus is DFU classification and prediction; segmentation is preprocessing",
      row_number() == 34 ~ "Segments monofilament testing sites, not DFU wounds",
      row_number() == 36 ~ "Main focus is wound-healing prediction; segmentation is future work",
      row_number() == 38 ~ "Main focus is DFU classification; lesion isolation is preprocessing",
      row_number() == 39 ~ "Diabetic wound-healing study in rats, not DFU image segmentation",
      TRUE ~ exclusion_reason
    )
  )

table(records_with_abstract$relevance_status)

for (i in 41:50) {
  cat("\n\n========== RECORD", i, "==========\n")
  cat("TITLE:", records_with_abstract$title[i], "\n")
  cat("ABSTRACT:", records_with_abstract$abstract[i], "\n")
}

records_with_abstract <- records_with_abstract %>%
  mutate(
    relevance_status = case_when(
      row_number() %in% c(41, 43, 44, 46, 47, 49, 50) ~ "Include",
      row_number() %in% c(42, 45) ~ "Exclude",
      row_number() == 48 ~ "Maybe",
      TRUE ~ relevance_status
    ),
    exclusion_reason = case_when(
      row_number() == 42 ~ "Focuses on object detection and wound assessment, not wound segmentation",
      row_number() == 45 ~ "Rat wound histopathology study, not DFU image segmentation",
      TRUE ~ exclusion_reason
    )
  )

table(records_with_abstract$relevance_status)

for (i in 51:60) {
  cat("\n\n========== RECORD", i, "==========\n")
  cat("TITLE:", records_with_abstract$title[i], "\n")
  cat("ABSTRACT:", records_with_abstract$abstract[i], "\n")
}

records_with_abstract <- records_with_abstract %>%
  mutate(
    relevance_status = case_when(
      row_number() %in% c(54, 58, 60) ~ "Include",
      row_number() %in% c(56, 57, 59) ~ "Exclude",
      row_number() %in% c(51, 52, 53, 55) ~ "Maybe",
      TRUE ~ relevance_status
    ),
    exclusion_reason = case_when(
      row_number() == 56 ~ "Focuses on diabetic plantar-foot classification and risk assessment, not DFU wound segmentation",
      row_number() == 57 ~ "Main focus is diabetic foot sore classification; segmentation is a supporting step",
      row_number() == 59 ~ "Segments plantar foot contours, not DFU wounds",
      TRUE ~ exclusion_reason
    )
  )

table(records_with_abstract$relevance_status)

records_without_abstract %>%
  select(title, year, author, journal, doi_clean, database)


records_without_abstract %>%
  mutate(screening_number = row_number()) %>%
  select(screening_number, title, year, journal, doi_clean)


records_without_abstract <- records_without_abstract %>%
  mutate(
    relevance_status = case_when(
      row_number() %in% c(1, 2, 3, 5, 6) ~ "Include",
      row_number() %in% c(7) ~ "Exclude",
      row_number() %in% c(4, 8, 9, 10) ~ "Maybe",
      TRUE ~ relevance_status
    ),
    exclusion_reason = case_when(
      row_number() == 7 ~ "Classification only; no clear DFU wound segmentation",
      TRUE ~ exclusion_reason
    )
  )


records_without_abstract %>%
  count(relevance_status)

records_without_abstract <- records_without_abstract %>%
  mutate(
    relevance_status = case_when(
      row_number() %in% c(12, 16, 17, 18, 19, 20) ~ "Include",
      row_number() == 11 ~ "Exclude",
      row_number() %in% c(13, 14, 15) ~ "Maybe",
      TRUE ~ relevance_status
    ),
    exclusion_reason = case_when(
      row_number() == 11 ~ "Detection-focused; no clear wound segmentation",
      TRUE ~ exclusion_reason
    )
  )
records_without_abstract %>%
  count(relevance_status)


records_without_abstract <- records_without_abstract %>%
  mutate(
    relevance_status = case_when(
      row_number() %in% c(22, 27) ~ "Include",
      row_number() %in% c(21, 23, 24, 26, 28, 30) ~ "Exclude",
      row_number() %in% c(25, 29) ~ "Maybe",
      TRUE ~ relevance_status
    ),
    exclusion_reason = case_when(
      row_number() == 21 ~ "Tissue classification, not wound segmentation",
      row_number() == 23 ~ "Detection-focused, not segmentation",
      row_number() == 24 ~ "Detection and risk prediction, not segmentation",
      row_number() == 26 ~ "Plantar-foot region segmentation, not wound segmentation",
      row_number() == 28 ~ "Infection detection, not wound segmentation",
      row_number() == 30 ~ "Thermal foot-region segmentation, not clearly DFU wound segmentation",
      TRUE ~ exclusion_reason
    )
  )
records_without_abstract %>%
  count(relevance_status)


records_without_abstract <- records_without_abstract %>%
  mutate(
    relevance_status = case_when(
      row_number() %in% c(31, 32, 34, 35, 36, 39, 40) ~ "Maybe",
      row_number() %in% c(33, 37, 38) ~ "Exclude",
      TRUE ~ relevance_status
    ),
    exclusion_reason = case_when(
      row_number() == 33 ~ "Detection and classification focused; wound segmentation not established",
      row_number() == 37 ~ "Temperature-based diabetic foot assessment, not wound segmentation",
      row_number() == 38 ~ "Detection-focused, not wound segmentation",
      TRUE ~ exclusion_reason
    )
  )

records_without_abstract %>%
  count(relevance_status)

records_without_abstract %>%
  mutate(record_no = row_number()) %>%
  filter(record_no >= 41 & record_no <= 50) %>%
  select(record_no, title, year, author, journal, doi_clean)


records_without_abstract <- records_without_abstract %>%
  mutate(
    relevance_status = case_when(
      row_number() %in% c(47, 50) ~ "Include",
      row_number() %in% c(43, 44, 45) ~ "Exclude",
      row_number() %in% c(41, 42, 46, 48, 49) ~ "Maybe",
      TRUE ~ relevance_status
    ),
    exclusion_reason = case_when(
      row_number() == 43 ~ "Plantar pressure imaging analysis, not wound segmentation",
      row_number() == 44 ~ "Prediction-focused, not wound segmentation",
      row_number() == 45 ~ "Wound healing visualization and infection risk prediction, not segmentation",
      TRUE ~ exclusion_reason
    )
  )

records_without_abstract %>%
  count(relevance_status)

records_without_abstract %>%
  mutate(record_no = row_number()) %>%
  filter(record_no >= 51 & record_no <= 54) %>%
  select(record_no, title, year, author, journal, doi_clean)


records_without_abstract <- records_without_abstract %>%
  mutate(
    relevance_status = case_when(
      row_number() == 54 ~ "Include",
      row_number() == 53 ~ "Exclude",
      row_number() %in% c(51, 52) ~ "Maybe",
      TRUE ~ relevance_status
    ),
    exclusion_reason = case_when(
      row_number() == 53 ~ "No clear connection to DFU wound segmentation",
      TRUE ~ exclusion_reason
    )
  )

records_without_abstract %>%
  count(relevance_status)

records_with_abstract %>%
  count(relevance_status)


all_screened_records <- bind_rows(
  records_with_abstract,
  records_without_abstract
)

nrow(all_screened_records)

all_screened_records %>%
  count(relevance_status)

all_screened_records %>%
  filter(relevance_status == "Not Screened") %>%
  select(title, year, author, journal, doi_clean, abstract)

all_screened_records <- all_screened_records %>%
  mutate(
    relevance_status = case_when(
      doi_clean %in% c(
        "10.3389/fendo.2026.1986875",
        "10.3389/fendo.2026.1940557"
      ) ~ "Include",
      doi_clean == "10.1016/j.compbiomed.2025.110172" ~ "Maybe",
      TRUE ~ relevance_status
    )
  )
all_screened_records %>%
  count(relevance_status)

fulltext_candidates <- all_screened_records %>%
  filter(relevance_status %in% c("Include", "Maybe")) %>%
  mutate(
    fulltext_status = "Not Assessed",
    fulltext_exclusion_reason = NA_character_
  )

nrow(fulltext_candidates)

fulltext_candidates %>%
  count(relevance_status)

fulltext_extraction <- fulltext_candidates %>%
  mutate(
    record_id = row_number(),
    publication_type = NA_character_,
    fulltext_available = NA_character_,
    dfu_specific = NA_character_,
    wound_segmentation = NA_character_,
    dataset_used = NA_character_,
    model_used = NA_character_,
    segmentation_metrics = NA_character_,
    external_validation = NA_character_,
    explainability = NA_character_,
    reproducibility = NA_character_,
    final_decision = "Pending",
    fulltext_exclusion_reason = NA_character_
  ) %>%
  select(
    record_id, title, author, year, journal, doi_clean,
    relevance_status, publication_type, fulltext_available,
    dfu_specific, wound_segmentation, dataset_used,
    model_used, segmentation_metrics, external_validation,
    explainability, reproducibility, final_decision,
    fulltext_exclusion_reason
  )

nrow(fulltext_extraction)
names(fulltext_extraction)


fulltext_extraction %>%
  slice(1:10) %>%
  mutate(doi_link = paste0("https://doi.org/", doi_clean)) %>%
  select(record_id, title, year, doi_clean, doi_link)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(1, 2, 3, 4, 5, 6, 7, 9, 10) ~
        "Provisional Include",
      record_id == 8 ~ "Pending Verification",
      TRUE ~ final_decision
    )
  )

fulltext_extraction %>%
  slice(1:10) %>%
  select(record_id, title, final_decision)

fulltext_extraction %>%
  slice(11:20) %>%
  select(record_id, title, year, author, journal, doi_clean)


fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(11, 12, 15) ~ "Provisional Exclude",
      record_id %in% c(13, 14, 16, 17, 18, 19, 20) ~
        "Provisional Include",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 11 ~ "ArXiv preprint; formal journal or conference publication not verified",
      record_id == 12 ~ "DFU dataset protocol and bounding-box detection; no eligible pixel-level wound segmentation",
      record_id == 15 ~ "ArXiv preprint; formal journal or conference publication not verified",
      TRUE ~ fulltext_exclusion_reason
    ),
    doi_clean = case_when(
      record_id == 12 ~ "10.1186/s12938-024-01210-6",
      record_id == 13 ~ "10.5281/zenodo.7938409",
      TRUE ~ doi_clean
    )
  )

fulltext_extraction %>%
  slice(11:20) %>%
  count(final_decision)

fulltext_extraction %>%
  filter(record_id %in% c(12, 13)) %>%
  select(record_id, title, doi_clean)

fulltext_extraction %>%
  slice(21:30) %>%
  select(record_id, title, year, author, journal, doi_clean)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(21, 22, 23, 24, 25, 26, 28, 29) ~
        "Provisional Include",
      record_id %in% c(27, 30) ~ "Provisional Exclude",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 27 ~
        "Segmentation described as preprocessing; no evaluated DFU wound-segmentation model",
      record_id == 30 ~
        "ArXiv preprint; formal journal or conference publication not verified",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  slice(21:30) %>%
  count(final_decision)

fulltext_extraction %>%
  slice(31:40) %>%
  select(record_id, title, year, author, journal, doi_clean)


fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(31, 32, 33, 34, 35, 38, 40) ~
        "Provisional Include",
      record_id %in% c(36, 37, 39) ~
        "Pending Verification",
      TRUE ~ final_decision
    )
  )

fulltext_extraction %>%
  slice(31:40) %>%
  count(final_decision)

fulltext_extraction %>%
  slice(41:50) %>%
  select(record_id, title, year, author, journal, doi_clean)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(41, 42, 45, 47, 48, 49, 50) ~
        "Provisional Include",
      record_id %in% c(43, 44, 46) ~
        "Pending Verification",
      TRUE ~ final_decision
    )
  )


fulltext_extraction %>%
  slice(41:50) %>%
  count(final_decision)

fulltext_extraction %>%
  slice(51:60) %>%
  select(record_id, title, year, author, journal, doi_clean)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(51, 52, 53, 54, 55, 56, 57) ~
        "Provisional Include",
      record_id == 58 ~ "Provisional Exclude",
      record_id %in% c(59, 60) ~ "Pending Verification",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 58 ~
        "Wound detection and assessment; no eligible DFU pixel-level segmentation study",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  slice(51:60) %>%
  count(final_decision)

fulltext_extraction %>%
  slice(61:70) %>%
  select(record_id, title, year, author, journal, doi_clean)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(61, 62, 65, 66, 67, 68, 69, 70) ~
        "Provisional Include",
      record_id == 63 ~ "Pending Verification",
      record_id == 64 ~ "Provisional Exclude",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 64 ~
        "SSRN preprint; formal journal or conference publication not verified",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  slice(61:70) %>%
  count(final_decision)

fulltext_extraction %>%
  slice(71:80) %>%
  select(record_id, title, year, author, journal, doi_clean)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(72, 74, 75, 77) ~
        "Provisional Include",
      record_id == 71 ~ "Provisional Exclude",
      record_id %in% c(73, 76, 78, 79, 80) ~
        "Pending Verification",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 71 ~
        "Segmentation used as preprocessing; main evaluated outcome is DFU classification",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  slice(71:80) %>%
  count(final_decision)

fulltext_extraction %>%
  slice(81:90) %>%
  select(record_id, title, year, author, journal, doi_clean)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(81, 87, 90) ~
        "Provisional Include",
      record_id %in% c(84, 85, 89) ~
        "Provisional Exclude",
      record_id %in% c(82, 83, 86, 88) ~
        "Pending Verification",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 84 ~
        "Segments foot surface and geometry, not the DFU wound",
      record_id == 85 ~
        "Segments tissue oxygenation maps rather than the DFU wound itself",
      record_id == 89 ~
        "Segments diabetic-foot or ulcer-prone regions in thermal images, not the DFU wound boundary",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  slice(81:90) %>%
  count(final_decision)


fulltext_extraction %>%
  slice(1:90) %>%
  count(final_decision)


pending_records <- fulltext_extraction %>%
  filter(final_decision == "Pending Verification") %>%
  select(
    record_id,
    title,
    year,
    journal,
    doi_clean,
    fulltext_available,
    fulltext_exclusion_reason
  )

View(pending_records)
write.csv(
  pending_records,
  "pending_records_19.csv",
  row.names = FALSE,
  na = ""
)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(8, 36, 83) ~ "Provisional Include",
      record_id == 82 ~ "Provisional Exclude",
      TRUE ~ final_decision
    ),
    doi_clean = case_when(
      record_id == 8 ~ "10.5281/zenodo.25325935",
      TRUE ~ doi_clean
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 82 ~
        "Robotic diabetic-foot assessment; direct DFU wound segmentation not demonstrated",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  filter(record_id %in% pending_records$record_id) %>%
  count(final_decision)

fulltext_extraction %>%
  filter(record_id %in% c(37, 39, 43, 44)) %>%
  select(record_id, title, year, journal, doi_clean)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(39, 43, 44) ~
        "Provisional Exclude",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 39 ~
        "No clearly reproducible DFU segmentation study; literature evidence and references require validation",
      record_id == 43 ~
        "Review does not provide a sufficiently verifiable synthesis of DFU image segmentation studies",
      record_id == 44 ~
        "Claimed systematic review lacks a reproducible search and study-selection methodology",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  filter(record_id %in% c(37, 39, 43, 44)) %>%
  select(record_id, final_decision, fulltext_exclusion_reason)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id == 37 ~ "Provisional Exclude",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 37 ~ "Full text unavailable; paywalled article",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  filter(record_id == 37) %>%
  select(record_id, final_decision, fulltext_exclusion_reason)

fulltext_extraction %>%
  filter(record_id %in% c(59, 60)) %>%
  select(record_id, title, year, journal, doi_clean)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(59, 60) ~ "Provisional Exclude",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id %in% c(59, 60) ~ "Full text unavailable; paywalled article",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  filter(record_id %in% c(59, 60)) %>%
  select(record_id, title, final_decision, fulltext_exclusion_reason)

fulltext_extraction %>%
  filter(final_decision == "Pending Verification") %>%
  select(record_id, title, year, journal, doi_clean)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id %in% c(63, 79) ~ "Provisional Include",
      record_id == 76 ~ "Provisional Exclude",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 76 ~ "Broad wound-care AI review; DFU image-segmentation relevance not established",
      record_id %in% c(63, 79) ~ NA_character_,
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  filter(record_id %in% c(63, 76, 79)) %>%
  select(record_id, title, final_decision, fulltext_exclusion_reason)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id == 73 ~ "Provisional Exclude",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 73 ~ "Full text unavailable; paywalled article",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  filter(record_id == 73) %>%
  select(record_id, title, final_decision, fulltext_exclusion_reason)


fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id == 46 ~ "Provisional Exclude",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 46 ~ "Inadequate review methodology and insufficient verifiable DFU image-segmentation evidence",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  filter(record_id == 46) %>%
  select(record_id, title, final_decision, fulltext_exclusion_reason)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id == 78 ~ "Provisional Exclude",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 78 ~ "Full text unavailable; paywalled article",
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  filter(record_id == 78) %>%
  select(record_id, title, final_decision, fulltext_exclusion_reason)


fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id == 80 ~ "Provisional Exclude",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 80 ~ "Full text unavailable; paywalled article",
      TRUE ~ fulltext_exclusion_reason
    )
  )


fulltext_extraction %>%
  filter(record_id == 80) %>%
  select(record_id, title, final_decision, fulltext_exclusion_reason)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id == 86 ~ "Provisional Include",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 86 ~ NA_character_,
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  filter(record_id == 86) %>%
  select(record_id, title, final_decision, fulltext_exclusion_reason)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    final_decision = case_when(
      record_id == 88 ~ "Provisional Include",
      TRUE ~ final_decision
    ),
    fulltext_exclusion_reason = case_when(
      record_id == 88 ~ NA_character_,
      TRUE ~ fulltext_exclusion_reason
    )
  )

fulltext_extraction %>%
  filter(record_id == 88) %>%
  select(record_id, title, final_decision, fulltext_exclusion_reason)

fulltext_extraction %>%
  count(final_decision, sort = TRUE)

fulltext_extraction %>%
  filter(final_decision == "Pending") %>%
  select(record_id, title)

fulltext_extraction %>%
  filter(final_decision == "Provisional Exclude") %>%
  count(fulltext_exclusion_reason, sort = TRUE)

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    prisma_status = case_when(
      fulltext_exclusion_reason ==
        "Full text unavailable; paywalled article" ~
        "Report not retrieved",
      
      final_decision == "Provisional Exclude" ~
        "Report excluded after assessment",
      
      final_decision == "Provisional Include" ~
        "Provisional included",
      
      TRUE ~ "Pending"
    )
  )

fulltext_extraction %>%
  count(prisma_status, sort = TRUE)
write.csv(
  fulltext_extraction,
  "Fulltext_Screening_Results.csv",
  row.names = FALSE
)

provisional_included <- fulltext_extraction %>%
  filter(final_decision == "Provisional Include")

write.csv(
  provisional_included,
  "Provisional_Included_Studies.csv",
  row.names = FALSE
)

provisional_included %>%
  select(record_id, title, author, year, journal)


metadata_verification <- provisional_included %>%
  select(
    record_id,
    title,
    author,
    year,
    journal,
    doi_clean,
    publication_type
  )

View(metadata_verification)

write.csv(
  metadata_verification,
  "Metadata_Verification_67_Studies.csv",
  row.names = FALSE
)

metadata_verification %>%
  select(record_id, title, year, journal, doi_clean) %>%
  View()

metadata_verification <- metadata_verification %>%
  mutate(
    journal = case_when(
      record_id == 8 ~ "Birat Journal of Health Sciences",
      record_id == 13 ~ "International Journal of Multidisciplinary Research Transactions",
      TRUE ~ journal
    )
  )

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    journal = case_when(
      record_id == 8 ~ "Birat Journal of Health Sciences",
      record_id == 13 ~ "International Journal of Multidisciplinary Research Transactions",
      TRUE ~ journal
    )
  )

metadata_verification %>%
  filter(record_id %in% c(8, 13)) %>%
  select(record_id, title, year, journal, doi_clean) %>%
  View()


metadata_verification %>%
  filter(record_id == 21) %>%
  select(record_id, title, author, year, journal, doi_clean) %>%
  View()

metadata_verification <- metadata_verification %>%
  mutate(
    journal = if_else(
      record_id == 21,
      "Journal of Imaging Informatics in Medicine",
      journal
    )
  )

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    journal = if_else(
      record_id == 21,
      "Journal of Imaging Informatics in Medicine",
      journal
    )
  )

metadata_verification %>%
  filter(record_id == 21) %>%
  select(record_id, title, year, journal, doi_clean) %>%
  View()

metadata_verification %>%
  filter(record_id == 35) %>%
  select(record_id, title, author, year, journal, doi_clean) %>%
  View()


metadata_verification %>%
  filter(record_id == 63) %>%
  select(record_id, title, author, year, journal, doi_clean) %>%
  View()


metadata_verification %>%
  filter(record_id == 90) %>%
  select(record_id, title, author, year, journal, doi_clean) %>%
  View()


metadata_verification %>%
  filter(
    is.na(journal) |
      str_detect(
        str_to_lower(journal),
        "zenodo|pubmed central|arxiv|researchgate|ssrn|unknown"
      )
  ) %>%
  select(record_id, title, year, journal, doi_clean) %>%
  View()


metadata_verification <- metadata_verification %>%
  mutate(
    journal = if_else(
      record_id == 24,
      "Journal of Central South University (Medical Sciences)",
      journal
    )
  )

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    journal = if_else(
      record_id == 24,
      "Journal of Central South University (Medical Sciences)",
      journal
    )
  )

metadata_verification %>%
  filter(record_id == 24) %>%
  select(record_id, title, year, journal, doi_clean) %>%
  View()


metadata_verification %>%
  filter(
    is.na(journal) |
      str_detect(
        str_to_lower(journal),
        "zenodo|pubmed central|arxiv|researchgate|ssrn|unknown"
      )
  ) %>%
  select(record_id, title, year, journal, doi_clean) %>%
  View()

metadata_verification %>%
  mutate(
    title_clean = str_to_lower(str_squish(title))
  ) %>%
  count(title_clean) %>%
  filter(n > 1) %>%
  View()

metadata_verification %>%
  summarise(
    total_records = n(),
    missing_title = sum(is.na(title) | str_trim(title) == ""),
    missing_author = sum(is.na(author) | str_trim(author) == ""),
    missing_year = sum(is.na(year)),
    missing_journal = sum(is.na(journal) | str_trim(journal) == ""),
    missing_doi = sum(is.na(doi_clean) | str_trim(doi_clean) == "")
  ) %>%
  View()

write.csv(
  metadata_verification,
  "Verified_Metadata_67_Studies.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

metadata_verification <- metadata_verification %>%
  left_join(
    fulltext_extraction %>%
      select(record_id, publication_type),
    by = "record_id"
  )

table(fulltext_extraction$publication_type, useNA = "ifany")
table(combined_records$type, useNA = "ifany")
combined_records %>%
  select(title, doi_clean, type, screening_status) %>%
  head(10) %>%
  View()


publication_type_lookup <- combined_records %>%
  select(doi_clean, type) %>%
  filter(!is.na(doi_clean)) %>%
  distinct(doi_clean, .keep_all = TRUE)

metadata_verification <- metadata_verification %>%
  left_join(
    publication_type_lookup,
    by = "doi_clean"
  ) %>%
  rename(publication_type = type)

table(metadata_verification$publication_type, useNA = "ifany")


metadata_verification %>%
  filter(is.na(publication_type)) %>%
  select(record_id, title, year, journal, doi_clean) %>%
  View()


missing_type_check <- metadata_verification %>%
  filter(is.na(publication_type)) %>%
  mutate(title_key = str_to_lower(str_squish(title))) %>%
  left_join(
    combined_records %>%
      mutate(title_key = str_to_lower(str_squish(title))) %>%
      select(title_key, original_doi = doi_clean,
             original_type = type),
    by = "title_key"
  ) %>%
  select(
    record_id, title, doi_clean,
    original_doi, original_type
  )

View(missing_type_check)


combined_records %>%
  mutate(title_key = str_to_lower(str_squish(title))) %>%
  inner_join(
    missing_type_check %>%
      mutate(title_key = str_to_lower(str_squish(title))) %>%
      select(title_key),
    by = "title_key"
  ) %>%
  select(title, type, screening_status) %>%
  View()

metadata_verification <- metadata_verification %>%
  mutate(
    publication_type = case_when(
      record_id %in% c(8, 13, 48, 49, 50, 51, 90) ~ "JOUR",
      TRUE ~ publication_type
    )
  )

fulltext_extraction <- fulltext_extraction %>%
  mutate(
    publication_type = case_when(
      record_id %in% c(8, 13, 48, 49, 50, 51, 90) ~ "JOUR",
      TRUE ~ publication_type
    )
  )

table(metadata_verification$publication_type, useNA = "ifany")

metadata_verification %>%
  filter(is.na(publication_type)) %>%
  select(record_id, title) %>%
  View()

write.csv(
  metadata_verification,
  "Verified_Metadata_67_Studies_Final.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)


metadata_verification <- metadata_verification %>%
  select(
    record_id,
    title,
    author,
    year,
    journal,
    doi_clean,
    publication_type
  )

write.csv(
  metadata_verification,
  "Verified_Metadata_67_Studies_Clean.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)


repair_author_encoding <- function(x) {
  
  pattern <- "(<[0-9A-Fa-f]{2}>)+"
  
  vapply(x, function(author) {
    
    if (is.na(author)) return(NA_character_)
    
    matches <- gregexpr(pattern, author, perl = TRUE)
    parts <- regmatches(author, matches)
    
    if (length(parts[[1]]) == 0 || parts[[1]][1] == "") {
      return(author)
    }
    
    for (token in parts[[1]]) {
      hex_values <- regmatches(
        token,
        gregexpr("[0-9A-Fa-f]{2}", token)
      )[[1]]
      
      bytes <- as.raw(strtoi(hex_values, 16L))
      
      decoded <- tryCatch(
        rawToChar(bytes),
        error = function(e) token
      )
      
      decoded <- iconv(
        decoded,
        from = "UTF-8",
        to = "UTF-8",
        sub = NA
      )
      
      if (!is.na(decoded)) {
        author <- sub(
          token,
          decoded,
          author,
          fixed = TRUE
        )
      }
    }
    
    author
    
  }, character(1), USE.NAMES = FALSE)
}

metadata_verification$author <- repair_author_encoding(
  metadata_verification$author
)

metadata_verification %>%
  filter(str_detect(author, "<[0-9A-Fa-f]{2}>")) %>%
  select(record_id, author) %>%
  View()


metadata_verification %>%
  filter(record_id == 42) %>%
  select(record_id, title, author) %>%
  View()


combined_records %>%
  filter(str_detect(
    title,
    fixed("人工智能在伤口数字化成像评估中的应用与前景")
  )) %>%
  select(title, author, year, journal, doi_clean) %>%
  View()


metadata_verification %>%
  filter(record_id == 42) %>%
  select(record_id, title, author, year, journal, doi_clean) %>%
  View()

combined_records %>%
  filter(doi_clean == "PASTE_DOI_HERE") %>%
  select(title, author, year, journal, doi_clean, type) %>%
  View()

dput(
  metadata_verification$doi_clean[
    metadata_verification$record_id == 42
  ]
)

metadata_verification %>%
  filter(record_id == 42) %>%
  as.data.frame() %>%
  print(row.names = FALSE)


metadata_verification <- metadata_verification %>%
  mutate(
    title = if_else(
      record_id == 42,
      "人工智能在伤口数字化成像评估中的应用与前景",
      title
    ),
    author = if_else(
      record_id == 42,
      paste(
        "Li Fanfan", "Zhou Jing", "Ma Xiaoli",
        "Yu Youzhen", "He Wenhui", "Wang Ting",
        "Wang Xiaolan", "Luo Na", "Ma Guojing",
        "Wang Min", "Ma Minjie",
        sep = "; "
      ),
      author
    ),
    journal = if_else(
      record_id == 42,
      "Journal of Lanzhou University (Medical Sciences)",
      journal
    )
  )


fulltext_extraction <- fulltext_extraction %>%
  mutate(
    title = if_else(
      record_id == 42,
      "人工智能在伤口数字化成像评估中的应用与前景",
      title
    ),
    author = if_else(
      record_id == 42,
      paste(
        "Li Fanfan", "Zhou Jing", "Ma Xiaoli",
        "Yu Youzhen", "He Wenhui", "Wang Ting",
        "Wang Xiaolan", "Luo Na", "Ma Guojing",
        "Wang Min", "Ma Minjie",
        sep = "; "
      ),
      author
    ),
    journal = if_else(
      record_id == 42,
      "Journal of Lanzhou University (Medical Sciences)",
      journal
    )
  )

metadata_verification %>%
  filter(record_id == 42) %>%
  select(record_id, title, author, year, journal, doi_clean) %>%
  View()

write.csv(
  metadata_verification,
  "Verified_Metadata_67_Studies_Clean.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

dim(metadata_verification)
names(metadata_verification)
names(combined_records)


combined_records %>%
  summarise(
    total_records = n(),
    available_keywords = sum(!is.na(keywords) & str_trim(keywords) != ""),
    missing_keywords = sum(is.na(keywords) | str_trim(keywords) == ""),
    available_abstracts = sum(!is.na(abstract) & str_trim(abstract) != ""),
    missing_abstracts = sum(is.na(abstract) | str_trim(abstract) == ""),
    available_affiliations = sum(!is.na(affiliation) & str_trim(affiliation) != ""),
    available_author_full = sum(!is.na(author_full) & str_trim(author_full) != "")
  ) %>%
  View()

combined_records %>%
  filter(doi_clean %in% metadata_verification$doi_clean) %>%
  summarise(
    matched_records = n(),
    available_keywords = sum(!is.na(keywords) & str_trim(keywords) != ""),
    available_abstracts = sum(!is.na(abstract) & str_trim(abstract) != "")
  ) %>%
  View()

selected_metadata <- combined_records %>%
  filter(doi_clean %in% metadata_verification$doi_clean)

unmatched_records <- metadata_verification %>%
  anti_join(
    combined_records %>%
      distinct(doi_clean),
    by = "doi_clean"
  )

unmatched_records %>%
  select(record_id, title, doi_clean) %>%
  View()

unmatched_metadata <- metadata_verification %>%
  filter(record_id %in% c(8, 13)) %>%
  mutate(title_key = str_to_lower(str_squish(title)))

title_matched_records <- unmatched_metadata %>%
  left_join(
    combined_records %>%
      mutate(title_key = str_to_lower(str_squish(title))) %>%
      select(
        title_key,
        original_title = title,
        keywords,
        abstract,
        affiliation,
        author_full,
        volume,
        issue,
        pages,
        publisher,
        original_type = type
      ),
    by = "title_key"
  )

title_matched_records %>%
  select(
    record_id,
    title,
    original_title,
    keywords,
    abstract,
    original_type
  ) %>%
  View()

# Prepare original metadata using DOI matching
doi_metadata <- combined_records %>%
  distinct(doi_clean, .keep_all = TRUE) %>%
  select(
    doi_clean,
    keywords,
    abstract,
    affiliation,
    author_full,
    volume,
    issue,
    pages,
    publisher
  )

# Match all 67 records by DOI first
bibliometric_data <- metadata_verification %>%
  left_join(doi_metadata, by = "doi_clean")

# Identify records not matched by DOI
unmatched_ids <- bibliometric_data %>%
  filter(is.na(keywords) & is.na(abstract)) %>%
  pull(record_id)

# Recover unmatched records by exact title
title_metadata <- combined_records %>%
  mutate(title_key = str_to_lower(str_squish(title))) %>%
  distinct(title_key, .keep_all = TRUE) %>%
  select(
    title_key,
    keywords_title = keywords,
    abstract_title = abstract,
    affiliation_title = affiliation,
    author_full_title = author_full,
    volume_title = volume,
    issue_title = issue,
    pages_title = pages,
    publisher_title = publisher
  )

bibliometric_data <- bibliometric_data %>%
  mutate(title_key = str_to_lower(str_squish(title))) %>%
  left_join(title_metadata, by = "title_key") %>%
  mutate(
    keywords = coalesce(keywords, keywords_title),
    abstract = coalesce(abstract, abstract_title),
    affiliation = coalesce(affiliation, affiliation_title),
    author_full = coalesce(author_full, author_full_title),
    volume = coalesce(volume, volume_title),
    issue = coalesce(issue, issue_title),
    pages = coalesce(pages, pages_title),
    publisher = coalesce(publisher, publisher_title)
  ) %>%
  select(
    record_id, title, author, year, journal, doi_clean,
    publication_type, keywords, abstract, affiliation,
    author_full, volume, issue, pages, publisher
  )

dim(bibliometric_data)

bibliometric_data %>%
  summarise(
    total_records = n(),
    available_keywords = sum(!is.na(keywords) & str_trim(keywords) != ""),
    available_abstracts = sum(!is.na(abstract) & str_trim(abstract) != ""),
    available_affiliations = sum(!is.na(affiliation) & str_trim(affiliation) != "")
  ) %>%
  View()

# Check duplicate record IDs
sum(duplicated(bibliometric_data$record_id))

# Check duplicate DOIs
sum(duplicated(bibliometric_data$doi_clean))

# Check total records
nrow(bibliometric_data)


bibliometric_export <- bibliometric_data %>%
  mutate(
    AU = author,
    TI = title,
    PY = as.integer(year),
    SO = journal,
    DI = doi_clean,
    DE = keywords,
    AB = abstract,
    C1 = affiliation,
    DT = case_when(
      publication_type == "JOUR" ~ "Article",
      publication_type == "CPAPER" ~ "Conference Paper",
      TRUE ~ NA_character_
    )
  ) %>%
  select(
    record_id, AU, TI, PY, SO, DI,
    DT, DE, AB, C1,
    volume, issue, pages, publisher
  )

dim(bibliometric_export)

names(bibliometric_export)

table(bibliometric_export$DT, useNA = "ifany")


bibliometric_export %>%
  select(record_id, AU, DE) %>%
  head(10) %>%
  View()

head(bibliometric_export$AU, 5)
head(bibliometric_export$DE, 5)


bibliometric_export <- bibliometric_export %>%
  mutate(
    AU = str_replace_all(AU, " and ", "; ")
  )


head(combined_records$keywords, 10)

bibliometric_export <- bibliometric_export %>%
  mutate(
    DE = str_replace_all(DE, "\\s+and\\s+", "; ")
  )

bibliometric_export %>%
  select(record_id, AU, DE) %>%
  head(10) %>%
  View()

bibliometric_export %>%
  mutate(
    keyword_count = ifelse(
      is.na(DE) | DE == "",
      0,
      lengths(strsplit(DE, ";\\s*"))
    )
  ) %>%
  summarise(
    total_records = n(),
    minimum_keywords = min(keyword_count),
    maximum_keywords = max(keyword_count),
    average_keywords = round(mean(keyword_count), 2)
  )

bibliometric_export %>%
  filter(
    str_detect(
      DE,
      regex("classification; segmentation|research; development|detection; segmentation",
            ignore_case = TRUE)
    )
  ) %>%
  select(record_id, DE) %>%
  View()

write.csv(
  bibliometric_export,
  "DFU_Bibliometric_Analysis_67_Records.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

export_check <- read.csv(
  "DFU_Bibliometric_Analysis_67_Records.csv",
  fileEncoding = "UTF-8",
  stringsAsFactors = FALSE
)

dim(export_check)

sum(duplicated(export_check$record_id))
sum(duplicated(export_check$DI))

packageVersion("bibliometrix")

library(bibliometrix)

results <- biblioAnalysis(
  bibliometric_export,
  sep = ";"
)

S <- summary(
  object = results,
  k = 10,
  pause = FALSE
)
names(S)

library(ggplot2)
library(dplyr)

annual_data <- bibliometric_export %>%
  count(PY, name = "Articles") %>%
  arrange(PY)

ggplot(annual_data, aes(x = PY, y = Articles)) +
  geom_col() +
  geom_text(
    aes(label = Articles),
    vjust = -0.4,
    size = 4
  ) +
  scale_x_continuous(
    breaks = annual_data$PY
  ) +
  labs(
    title = "Annual Scientific Production",
    subtitle = "Research on ML and DL for Diabetic Foot Ulcer Image Segmentation",
    x = "Publication Year",
    y = "Number of Publications"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )



install.packages("tidyr")
library(tidyr)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(scales)
author_data <- bibliometric_export %>%
  select(AU) %>%
  filter(!is.na(AU), AU != "") %>%
  separate_rows(AU, sep = ";\\s*") %>%
  mutate(AU = str_squish(AU)) %>%
  count(AU, name = "Articles", sort = TRUE) %>%
  slice_max(Articles, n = 10, with_ties = TRUE) %>%
  arrange(Articles)

View(author_data)

author_data <- author_data %>%
  arrange(desc(Articles), AU)

View(author_data)


top10_authors <- author_data %>%
  slice_max(Articles, n = 10, with_ties = FALSE)

ggplot(
  top10_authors,
  aes(x = reorder(AU, Articles), y = Articles)
) +
  geom_col() +
  geom_text(
    aes(label = Articles),
    hjust = -0.3,
    size = 4
  ) +
  coord_flip() +
  scale_y_continuous(
    breaks = 0:4,
    limits = c(0, 4),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    title = "Top 10 Most Productive Authors",
    subtitle = "ML and DL research in diabetic foot ulcer image segmentation",
    x = "Author",
    y = "Number of Publications"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold")
  )


source_data <- bibliometric_export %>%
  filter(!is.na(SO), SO != "") %>%
  mutate(
    SO = str_squish(SO)
  ) %>%
  count(SO, name = "Articles", sort = TRUE) %>%
  slice_max(Articles, n = 10, with_ties = FALSE) %>%
  arrange(Articles)

View(source_data)

ggplot(
  source_data,
  aes(x = reorder(SO, Articles), y = Articles)
) +
  geom_col() +
  geom_text(
    aes(label = Articles),
    hjust = -0.3,
    size = 3.5
  ) +
  coord_flip() +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Top 10 Most Relevant Publication Sources",
    subtitle = "Research on DFU image segmentation using ML and DL",
    x = "Journal / Publication Source",
    y = "Number of Publications"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold")
  )

source_data_clean <- bibliometric_export %>%
  filter(!is.na(SO), SO != "") %>%
  mutate(
    SO = str_squish(SO),
    SO = case_when(
      str_to_lower(SO) == "frontiers in endocrinology" ~
        "Frontiers in Endocrinology",
      TRUE ~ SO
    )
  ) %>%
  count(SO, name = "Articles", sort = TRUE)

source_data_clean %>%
  arrange(desc(Articles)) %>%
  View()

top_sources <- source_data_clean %>%
  arrange(desc(Articles), SO) %>%
  slice_head(n = 10)

View(top_sources)
nrow(top_sources)

ggplot(
  top_sources,
  aes(x = reorder(SO, Articles), y = Articles)
) +
  geom_col() +
  geom_text(
    aes(label = Articles),
    hjust = -0.3,
    size = 3.5
  ) +
  coord_flip() +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Top 10 Most Relevant Publication Sources",
    subtitle = "Research on DFU image segmentation using ML and DL",
    x = "Publication Source",
    y = "Number of Publications"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.y = element_text(size = 9)
  )

library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)

keyword_data <- bibliometric_export %>%
  select(DE) %>%
  filter(!is.na(DE), DE != "") %>%
  separate_rows(DE, sep = ";") %>%
  mutate(
    DE = str_trim(str_to_lower(DE))
  ) %>%
  filter(DE != "") %>%
  count(DE, sort = TRUE)

head(keyword_data, 20)

top20_keywords <- keyword_data %>%
  slice_max(order_by = n, n = 20) %>%
  mutate(DE = reorder(DE, n))

ggplot(top20_keywords, aes(x = DE, y = n)) +
  geom_col(fill = "steelblue") +
  geom_text(aes(label = n), hjust = -0.2, size = 3.5) +
  coord_flip() +
  labs(
    title = "Top 20 Most Frequent Author Keywords",
    subtitle = "ML and DL Research in Diabetic Foot Ulcer Image Segmentation",
    x = "Author Keywords",
    y = "Keyword Frequency"
  ) +
  theme_minimal() +
  expand_limits(y = max(top20_keywords$n) + 5)


library(dplyr)
library(tidyr)
library(stringr)

keyword_cooccurrence_data <- bibliometric_export %>%
  select(record_id, DE) %>%
  filter(!is.na(DE), DE != "") %>%
  separate_rows(DE, sep = ";") %>%
  mutate(DE = str_trim(str_to_lower(DE))) %>%
  filter(DE != "") %>%
  distinct(record_id, DE)

dim(keyword_cooccurrence_data)


keyword_pairs <- keyword_cooccurrence_data %>%
  inner_join(
    keyword_cooccurrence_data,
    by = "record_id",
    suffix = c("_1", "_2")
  ) %>%
  filter(DE_1 < DE_2) %>%
  count(DE_1, DE_2, sort = TRUE, name = "co_occurrence")

head(keyword_pairs, 20)

install.packages("igraph")
install.packages("ggraph")

library(igraph)
library(ggraph)
library(ggplot2)
library(dplyr)

keyword_network <- keyword_pairs %>%
  filter(co_occurrence >= 3)

network_graph <- graph_from_data_frame(
  keyword_network,
  directed = FALSE
)

set.seed(123)

ggraph(network_graph, layout = "fr") +
  geom_edge_link(
    aes(width = co_occurrence),
    colour = "grey60",
    alpha = 0.6
  ) +
  geom_node_point(
    size = 5,
    colour = "steelblue"
  ) +
  geom_node_text(
    aes(label = name),
    repel = TRUE,
    size = 3
  ) +
  scale_edge_width(range = c(0.5, 2.5)) +
  labs(
    title = "Keyword Co-occurrence Network",
    subtitle = "ML and DL Research in DFU Image Segmentation",
    edge_width = "Co-occurrence"
  ) +
  theme_void()


library(dplyr)
library(tidyr)
library(stringr)

author_collaboration_data <- bibliometric_export %>%
  select(record_id, AU) %>%
  filter(!is.na(AU), AU != "") %>%
  separate_rows(AU, sep = ";") %>%
  mutate(AU = str_trim(AU)) %>%
  filter(AU != "") %>%
  distinct(record_id, AU)

dim(author_collaboration_data)

author_pairs <- author_collaboration_data %>%
  inner_join(
    author_collaboration_data,
    by = "record_id",
    suffix = c("_1", "_2")
  ) %>%
  filter(AU_1 < AU_2) %>%
  count(AU_1, AU_2, sort = TRUE, name = "collaborations")

head(author_pairs, 20)


library(igraph)
library(ggraph)
library(ggplot2)
library(dplyr)

author_network_data <- author_pairs %>%
  filter(collaborations >= 2)

author_graph <- graph_from_data_frame(
  author_network_data,
  directed = FALSE
)

set.seed(123)

ggraph(author_graph, layout = "fr") +
  geom_edge_link(
    aes(width = collaborations),
    colour = "grey60",
    alpha = 0.7
  ) +
  geom_node_point(
    size = 5,
    colour = "steelblue"
  ) +
  geom_node_text(
    aes(label = name),
    repel = TRUE,
    size = 3
  ) +
  scale_edge_width(range = c(0.5, 2.5)) +
  labs(
    title = "Author Collaboration Network",
    subtitle = "Research on DFU Image Segmentation",
    edge_width = "Shared Publications"
  ) +
  theme_void()


sum(!is.na(bibliometric_export$C1) &
      bibliometric_export$C1 != "")

head(bibliometric_export$C1, 5)

# Check affiliation data in the original dataset
sum(!is.na(combined_records$affiliation) &
      trimws(combined_records$affiliation) != "")

# Check author affiliation data
sum(!is.na(combined_records$c1) &
      trimws(combined_records$c1) != "")

# Check author affiliation field
sum(!is.na(combined_records$C1) &
      trimws(combined_records$C1) != "")

# View five non-empty affiliation records
combined_records %>%
  filter(!is.na(c1), trimws(c1) != "") %>%
  select(title, c1) %>%
  head(5) %>%
  View()

names(bibliometric_data)
names(combined_records)
sum(bibliometric_data$doi_clean %in% combined_records$doi_clean)


unmatched_records <- bibliometric_data %>%
  filter(!doi_clean %in% combined_records$doi_clean) %>%
  select(record_id, title, doi_clean)

View(unmatched_records)

affiliation_check <- bibliometric_data %>%
  select(record_id, doi_clean) %>%
  left_join(
    combined_records %>%
      select(doi_clean, c1),
    by = "doi_clean"
  ) %>%
  summarise(
    total_records = n(),
    matched_records = sum(!is.na(c1)),
    available_affiliations = sum(
      !is.na(c1) & trimws(c1) != ""
    ),
    missing_affiliations = sum(
      is.na(c1) | trimws(c1) == ""
    )
  )

View(affiliation_check)


affiliation_data <- bibliometric_data %>%
  select(record_id, title, doi_clean) %>%
  left_join(
    combined_records %>%
      select(doi_clean, c1),
    by = "doi_clean"
  ) %>%
  filter(!is.na(c1), trimws(c1) != "")

head(affiliation_data$c1, 10)

dim(affiliation_data)

names(affiliation_data)

head(affiliation_data[, c("record_id", "c1")], 3)

affiliation_check <- affiliation_data %>%
  mutate(
    c1 = trimws(c1),
    affiliation_available = !is.na(c1) & c1 != ""
  )

affiliation_check %>%
  summarise(
    total_records = n(),
    available_affiliations = sum(affiliation_available),
    missing_affiliations = sum(!affiliation_available)
  )

library(dplyr)
library(tidyr)
library(stringr)

country_data <- affiliation_check %>%
  filter(affiliation_available) %>%
  select(record_id, c1) %>%
  separate_rows(c1, sep = "\\s+and\\s+") %>%
  mutate(
    c1 = str_squish(c1),
    country = str_extract(
      c1,
      "(?i)(United Kingdom|United States|USA|UK|Australia|Germany|Japan|China|Taiwan|Poland|France|India|Canada|Italy|Spain|Netherlands|Sweden|Denmark|Norway|Finland|Brazil|Peru|Indonesia|Saudi Arabia|South Korea|Republic of Korea|Lithuania|Switzerland|Austria|Belgium|Singapore|Malaysia|Thailand|New Zealand)"
    )
  ) %>%
  filter(!is.na(country)) %>%
  mutate(
    country = case_when(
      str_to_lower(country) %in% c("uk", "united kingdom") ~ "United Kingdom",
      str_to_lower(country) %in% c("usa", "united states") ~ "United States",
      str_to_lower(country) %in% c("south korea", "republic of korea") ~ "South Korea",
      TRUE ~ country
    )
  ) %>%
  distinct(record_id, country)

country_data %>%
  count(country, sort = TRUE)

affiliation_units <- affiliation_check %>%
  filter(affiliation_available) %>%
  select(record_id, c1) %>%
  separate_rows(c1, sep = "\\s+and\\s+") %>%
  mutate(c1 = str_squish(c1))

unmatched_affiliations <- affiliation_units %>%
  mutate(
    country = str_extract(
      c1,
      "(?i)(United Kingdom|United States|USA|UK|Australia|Germany|Japan|China|Taiwan|Poland|France|India|Canada|Italy|Spain|Netherlands|Sweden|Denmark|Norway|Finland|Brazil|Peru|Indonesia|Saudi Arabia|South Korea|Republic of Korea|Lithuania|Switzerland|Austria|Belgium|Singapore|Malaysia|Thailand|New Zealand)"
    )
  ) %>%
  filter(is.na(country))

nrow(unmatched_affiliations)

View(unmatched_affiliations)

unmatched_affiliations %>%
  select(record_id, c1) %>%
  head(30) %>%
  View()

library(dplyr)
library(stringr)
library(tidyr)

country_pattern <- paste0(
  "(?i)\\b(",
  "United Kingdom|United States of America|United States|",
  "South Korea|Republic of Korea|Saudi Arabia|New Zealand|",
  "United Arab Emirates|Czech Republic|",
  "Australia|Germany|Japan|China|Taiwan|Poland|France|",
  "India|Canada|Italy|Spain|Netherlands|Sweden|Denmark|",
  "Norway|Finland|Brazil|Peru|Indonesia|Lithuania|",
  "Switzerland|Austria|Belgium|Singapore|Malaysia|",
  "Thailand|Portugal|Ireland|Greece|Turkey|Israel|",
  "Mexico|Argentina|Egypt|Pakistan|Bangladesh|",
  "UK|U\\.K\\.|USA|U\\.S\\.A\\.|U\\.S\\.",
  ")\\b"
)

country_data_new <- affiliation_check %>%
  filter(affiliation_available) %>%
  select(record_id, c1) %>%
  mutate(country = str_extract_all(c1, country_pattern)) %>%
  unnest(country) %>%
  mutate(
    country = case_when(
      str_to_lower(country) %in% c(
        "uk", "u.k.", "united kingdom"
      ) ~ "United Kingdom",
      str_to_lower(country) %in% c(
        "usa", "u.s.a.", "u.s.",
        "united states", "united states of america"
      ) ~ "United States",
      str_to_lower(country) %in% c(
        "south korea", "republic of korea"
      ) ~ "South Korea",
      TRUE ~ country
    )
  ) %>%
  distinct(record_id, country)

country_summary_new <- country_data_new %>%
  count(country, name = "publications") %>%
  arrange(desc(publications))

print(country_summary_new)

# Display all 23 country counts
print(country_summary_new, n = Inf)

# Check affiliations containing UK abbreviations
affiliation_check %>%
  filter(str_detect(c1, regex("U\\.K\\.|UK|United Kingdom", ignore_case = TRUE))) %>%
  select(record_id, c1) %>%
  View()

View(uk_check)

affiliation_check %>%
  filter(record_id == 56) %>%
  select(record_id, c1) %>%
  View()

affiliation_check %>%
  filter(record_id == 56) %>%
  pull(c1) %>%
  cat()

View(country_summary_new)

country_data_new %>%
  summarise(
    total_country_publication_links = n(),
    unique_publications = n_distinct(record_id),
    unique_countries = n_distinct(country)
  )

library(ggplot2)
library(dplyr)
library(forcats)

top10_countries <- country_summary_new %>%
  slice_max(order_by = publications, n = 10, with_ties = FALSE) %>%
  mutate(country = fct_reorder(country, publications))

ggplot(top10_countries,
       aes(x = country, y = publications)) +
  geom_col() +
  geom_text(aes(label = publications),
            hjust = -0.2, size = 4) +
  coord_flip() +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Top 10 Countries by Publication Output",
    x = "Country",
    y = "Number of Publications"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(
      face = "bold", size = 14
    ),
    axis.text = element_text(size = 10)
  )

ggsave(
  "Top_10_Countries_Publication_Output.png",
  width = 10,
  height = 6,
  dpi = 300
)


library(dplyr)
library(tidyr)

country_pairs <- country_data_new %>%
  distinct(record_id, country) %>%
  group_by(record_id) %>%
  filter(n_distinct(country) >= 2) %>%
  summarise(
    country_pair = list(
      combn(sort(unique(country)), 2, simplify = FALSE)
    ),
    .groups = "drop"
  ) %>%
  unnest(country_pair) %>%
  unnest_wider(country_pair, names_sep = "_") %>%
  rename(
    country_1 = country_pair_1,
    country_2 = country_pair_2
  ) %>%
  count(
    country_1,
    country_2,
    name = "collaboration_count"
  ) %>%
  arrange(desc(collaboration_count))

View(country_pairs)


library(igraph)
library(ggraph)
library(ggplot2)

country_network <- graph_from_data_frame(
  country_pairs,
  directed = FALSE
)

ggraph(country_network, layout = "kk") +
  geom_edge_link(
    aes(width = collaboration_count),
    colour = "grey65",
    alpha = 0.6
  ) +
  geom_node_point(
    size = 4,
    colour = "steelblue"
  ) +
  geom_node_text(
    aes(label = name),
    repel = TRUE,
    size = 3.5,
    max.overlaps = Inf
  ) +
  scale_edge_width(range = c(0.5, 2.5)) +
  labs(
    title = "International Country Collaboration Network",
    subtitle = "DFU Image Segmentation Publications",
    edge_width = "Shared publications"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11),
    legend.position = "right"
  )
ggsave(
  "Country_Collaboration_Network_Final.png",
  width = 14,
  height = 10,
  dpi = 300
)


institution_data <- affiliation_check %>%
  filter(affiliation_available) %>%
  select(record_id, c1)

View(institution_data)


institution_data %>%
  summarise(
    total_records = n(),
    unique_publications = n_distinct(record_id),
    missing_affiliations = sum(is.na(c1) | trimws(c1) == "")
  )

institution_data %>%
  slice_head(n = 5) %>%
  pull(c1) %>%
  cat(sep = "\n\n--------------------\n\n")


institution_names <- institution_data %>%
  mutate(
    institution = str_extract_all(
      c1,
      regex(
        paste(
          "Manchester Metropolitan University",
          "Lancashire Teaching Hospitals NHS Trust",
          "Polish Academy of Sciences",
          "RIKEN Center for Brain Science",
          "National Tsing Hua University",
          "Sichuan University",
          "Universitat Pompeu Fabra",
          "University of Adelaide",
          "National Yang Ming Chiao Tung University",
          "University of Applied Sciences and Arts Dortmund",
          "University Hospital Essen",
          "Pontificia Universidad Catolica del Peru",
          "Universite d'Orleans",
          "University of Salford",
          "Staffordshire University",
          "University of Michigan",
          "Kaunas University of Technology",
          "University of Exeter",
          sep = "|"
        ),
        ignore_case = TRUE
      )
    )
  ) %>%
  select(record_id, institution) %>%
  unnest(institution) %>%
  mutate(institution = str_squish(institution)) %>%
  distinct(record_id, institution)

View(institution_names)

institution_summary <- institution_names %>%
  count(institution, name = "publications") %>%
  arrange(desc(publications))

View(institution_summary)

nrow(institution_names)
n_distinct(institution_names$institution)
n_distinct(institution_names$record_id)


institution_data %>%
  filter(!record_id %in% institution_names$record_id) %>%
  select(record_id, c1) %>%
  View()

"countrycode" %in% rownames(installed.packages())
install.packages("countrycode")
library(countrycode)

packageVersion("countrycode")

institution_candidates <- institution_data %>%
  mutate(
    candidates = str_extract_all(
      c1,
      regex(
        "(?:[A-Z][\\p{L}&.'’-]+(?:\\s+[A-Z][\\p{L}&.'’-]+){0,6}\\s+)?(?:University|Universities|Hospital|Institute|Centre|Center|Academy|College|Laboratory|Laboratories|Trust|Healthcare)",
        ignore_case = FALSE
      )
    )
  ) %>%
  select(record_id, candidates) %>%
  unnest(candidates) %>%
  mutate(candidates = str_squish(candidates)) %>%
  distinct(record_id, candidates)

View(institution_candidates)

institution_candidates_clean <- institution_candidates %>%
  filter(
    !str_to_lower(candidates) %in% c(
      "university",
      "universities",
      "institute",
      "college",
      "hospital",
      "centre",
      "center",
      "academy",
      "laboratory",
      "laboratories",
      "trust"
    )
  ) %>%
  arrange(record_id, candidates)

View(institution_candidates_clean)

institution_data %>%
  filter(record_id >= 6 & record_id <= 15) %>%
  select(record_id, c1) %>%
  arrange(record_id) %>%
  pull(c1) %>%
  cat(sep = "\n\n--------------------\n\n")


verified_institutions_6_15 <- data.frame(
  record_id = c(6, 7, 8, 8, 10, 10, 14, 14),
  institution = c(
    "Qassim University",
    "ROKIT Healthcare, Inc.",
    "University of North Dakota",
    "SafetySpect Inc.",
    "Brawijaya University",
    "Dr. Saiful Anwar General Hospital",
    "Kaunas University of Technology",
    "Lithuanian University of Health Sciences"
  ),
  country = c(
    "Saudi Arabia",
    NA,
    "United States",
    "United States",
    "Indonesia",
    "Indonesia",
    "Lithuania",
    "Lithuania"
  )
)

View(verified_institutions_6_15)

institution_data %>%
  filter(record_id >= 16 & record_id <= 25) %>%
  select(record_id, c1) %>%
  arrange(record_id) %>%
  pull(c1) %>%
  cat(sep = "\n\n--------------------\n\n")


verified_institutions_16_25 <- data.frame(
  record_id = c(
    16,16,16,16,17,
    18,18,18,18,18,
    19,20,20,20,20,20,
    21,21,21,22,23,23,
    24,24,24,24,24,24,24,24,
    25
  ),
  institution = c(
    "ETH Zurich",
    "Balgrist University Hospital",
    "University Hospital Zurich",
    "University of Zurich",
    "Universitas Harapan Bangsa",
    "Shenzhen People's Hospital",
    "Jinan University",
    "Southern University of Science and Technology",
    "Central South University",
    "Hunan First Normal University",
    "Hasanuddin University",
    "University of Geneva",
    "imito AG",
    "HES-SO Geneva University of Applied Sciences and Arts",
    "Geneva University Hospitals",
    "HEPIA",
    "CSIRO",
    "Hospital del Salvador",
    "Arturo Lopez Perez Foundation",
    "University of Havana",
    "Ningbo University",
    "Northeastern University",
    "Central South University",
    "Ministry of Education-China Mobile Joint Laboratory",
    "Guangdong Provincial People's Hospital",
    "Guangdong Medical Institute",
    "Guangdong Research Institute of Geriatric Medicine",
    "Huadong Hospital",
    "Fudan University",
    "University of Vic"
  ),
  country = c(
    "Switzerland","Switzerland","Switzerland","Switzerland",
    "Indonesia",
    "China","China","China","China","China",
    "Indonesia",
    "Switzerland","Switzerland","Switzerland","Switzerland","Switzerland",
    "Australia","Chile","Chile",
    "Cuba",
    "China","China",
    "China","China","China","China","China","China","China",
    "Spain"
  )
)

View(verified_institutions_16_25)


verified_institutions_16_25 <- data.frame(
  record_id = c(
    16,16,16,16,17,
    18,18,18,18,18,
    19,20,20,20,20,20,
    21,21,21,22,23,23,
    24,24,24,24,24,24,24,25
  ),
  
  institution = c(
    "ETH Zurich",
    "Balgrist University Hospital",
    "University Hospital Zurich",
    "University of Zurich",
    "Universitas Harapan Bangsa",
    "Shenzhen People's Hospital",
    "Jinan University",
    "Southern University of Science and Technology",
    "Central South University",
    "Hunan First Normal University",
    "Hasanuddin University",
    "University of Geneva",
    "imito AG",
    "HES-SO Geneva University of Applied Sciences and Arts",
    "Geneva University Hospitals",
    "HEPIA",
    "CSIRO",
    "Hospital del Salvador",
    "Arturo Lopez Perez Foundation",
    "University of Havana",
    "Ningbo University",
    "Northeastern University",
    "Central South University",
    "Ministry of Education-China Mobile Joint Laboratory",
    "Guangdong Provincial People's Hospital",
    "Guangdong Medical Institute",
    "Guangdong Research Institute of Geriatric Medicine",
    "Huadong Hospital",
    "Fudan University",
    "University of Vic"
  ),
  
  country = c(
    "Switzerland","Switzerland","Switzerland","Switzerland",
    "Indonesia",
    "China","China","China","China","China",
    "Indonesia",
    "Switzerland","Switzerland","Switzerland","Switzerland","Switzerland",
    "Australia","Chile","Chile",
    "Cuba",
    "China","China",
    "China","China","China","China","China","China","China",
    "Spain"
  )
)

# Verify the table dimensions
dim(verified_institutions_16_25)

View(verified_institutions_16_25)


institution_data %>%
  filter(record_id >= 26 & record_id <= 35) %>%
  select(record_id, c1) %>%
  arrange(record_id) %>%
  pull(c1) %>%
  cat(sep = "\n\n--------------------\n\n")


verified_institutions_26_35 <- data.frame(
  record_id = c(
    26,
    27,27,27,
    28,28,28,28,
    29,29,29,29,
    30,
    31,31,
    32,32,32,32,32,
    33,33,33
  ),
  institution = c(
    "Dongguan University of Technology",
    "Air Force Medical University",
    "Air Force Medical Center",
    "Chongqing Zhijian Life Technology Co., Ltd.",
    "University of Toronto",
    "St. Michael's Hospital / Unity Health Toronto",
    "Dalla Lana School of Public Health",
    "Leslie Dan Faculty of Pharmacy",
    "Wayne State University",
    "University of Michigan-Dearborn",
    "Bowling Green State University",
    "Alasala Colleges",
    "Brawijaya University",
    "Satya Wacana Christian University",
    "Bina Nusantara University",
    "University of Wisconsin-Milwaukee",
    "Danube Private University",
    "Medical University of Vienna",
    "Bournemouth University",
    "Advancing the Zenith of Healthcare (AZH) Wound and Vascular Center",
    "Manchester Metropolitan University",
    "Lancaster University",
    "Aire Innovate Ltd."
  ),
  country = c(
    "China",
    "China","China","China",
    "Canada","Canada","Canada","Canada",
    "United States","United States","United States","Saudi Arabia",
    "Indonesia",
    "Indonesia","Indonesia",
    "United States","Austria","Austria","United Kingdom",
    "United States",
    "United Kingdom","United Kingdom","United Kingdom"
  )
)

dim(verified_institutions_26_35)

View(verified_institutions_26_35)


institution_data %>%
  filter(record_id >= 36 & record_id <= 45) %>%
  select(record_id, c1) %>%
  arrange(record_id) %>%
  pull(c1) %>%
  cat(sep = "\n\n--------------------\n\n")


verified_institutions_36_45 <- data.frame(
  record_id = c(
    36,36,36,
    37,37,37,
    38,
    39,39,
    40,40,
    41,41,41
  ),
  
  institution = c(
    "Manchester Metropolitan University",
    "Lancaster University",
    "Lancashire Teaching Hospitals NHS Foundation Trust",
    "COMSATS University Islamabad",
    "Jeju National University",
    "Princess Nourah bint Abdulrahman University",
    "Bangladesh University of Business and Technology",
    "Xi'an People's Hospital (Xi'an Fourth Hospital)",
    "Xi'an Jiaotong University",
    "Gansu University of Chinese Medicine",
    "Chinese People's Liberation Army Unit 68302 Hospital",
    "Medical University of Vienna",
    "Loughborough University",
    "TissueGnostics GmbH"
  ),
  
  country = c(
    "United Kingdom","United Kingdom","United Kingdom",
    "Pakistan","South Korea","Saudi Arabia",
    "Bangladesh",
    "China","China",
    "China","China",
    "Austria","United Kingdom","Austria"
  )
)

dim(verified_institutions_36_45)

View(verified_institutions_36_45)


institution_data %>%
  filter(record_id >= 46 & record_id <= 55) %>%
  arrange(record_id) %>%
  mutate(display = paste0("RECORD ID: ", record_id, "\n", c1)) %>%
  pull(display) %>%
  cat(sep = "\n\n--------------------\n\n")


verified_institutions_46_55 <- data.frame(
  record_id = c(
    47, 47,
    52,
    53, 53,
    55, 55
  ),
  
  institution = c(
    "Tata Consultancy Services (TCS Research)",
    "Tata Consultancy Services (TCS Research)",
    "National United University",
    "Ibn Zohr University",
    "Orleans University",
    "Yonsei University",
    "Yonsei University College of Medicine"
  ),
  
  country = c(
    "India",
    "United States",
    "Taiwan",
    "Morocco",
    "France",
    "South Korea",
    "South Korea"
  )
)

dim(verified_institutions_46_55)

View(verified_institutions_46_55)


institution_data %>%
  filter(record_id >= 56 & record_id <= 65) %>%
  arrange(record_id) %>%
  mutate(display = paste0("RECORD ID: ", record_id, "\n", c1)) %>%
  pull(display) %>%
  cat(sep = "\n\n--------------------\n\n")


verified_institutions_56_65 <- data.frame(
  record_id = c(
    56,56,56,
    57,57,
    61,61,61,61,61,61,
    62,62,62,
    63,63,
    65,65
  ),
  
  institution = c(
    "Sardar Patel University",
    "Amity University",
    "NMIMS (Narsee Monjee Institute of Management Studies)",
    "University of Applied Sciences and Arts Dortmund",
    "University Hospital Essen",
    "Central South University",
    "Xiangya Hospital",
    "Hunan First Normal University",
    "Shenzhen People's Hospital",
    "Jinan University",
    "Southern University of Science and Technology",
    "Metropolitan University",
    "University of South Australia",
    "University of Colorado Boulder",
    "University of Wurzburg",
    "University Hospital of Wurzburg",
    "Carina Medical LLC",
    "University of Virginia"
  ),
  
  country = c(
    "India","India","India",
    "Germany","Germany",
    "China","China","China","China","China","China",
    "Bangladesh","Australia","United States",
    "Germany","Germany",
    "United States","United States"
  )
)

dim(verified_institutions_56_65)

View(verified_institutions_56_65)


institution_data %>%
  filter(record_id >= 66 & record_id <= 67) %>%
  arrange(record_id) %>%
  mutate(display = paste0("RECORD ID: ", record_id, "\n", c1)) %>%
  pull(display) %>%
  cat(sep = "\n\n--------------------\n\n")


verified_institutions_66_67 <- data.frame(
  record_id = c(66, 67, 67, 67),
  
  institution = c(
    "National Tsing Hua University",
    "Wayne State University",
    "University of Michigan-Dearborn",
    "Bowling Green State University"
  ),
  
  country = c(
    "Taiwan",
    "United States",
    "United States",
    "United States"
  )
)

dim(verified_institutions_66_67)

View(verified_institutions_66_67)


library(dplyr)

all_verified_institutions <- bind_rows(
  verified_institutions_6_15,
  verified_institutions_16_25,
  verified_institutions_26_35,
  verified_institutions_36_45,
  verified_institutions_46_55,
  verified_institutions_56_65,
  verified_institutions_66_67
)

# Check the combined dataset
dim(all_verified_institutions)

# Check missing values
colSums(is.na(all_verified_institutions))

# Check exact duplicate rows
sum(duplicated(all_verified_institutions))

# View the combined data
View(all_verified_institutions)

institution_duplicates <- all_verified_institutions %>%
  count(record_id, institution, name = "count") %>%
  filter(count > 1) %>%
  arrange(desc(count))

print(institution_duplicates)

dim(institution_duplicates)

institution_data_clean <- all_verified_institutions %>%
  distinct(record_id, institution, .keep_all = TRUE)

# Validation
dim(institution_data_clean)

sum(duplicated(
  institution_data_clean[c("record_id", "institution")]
))

View(institution_data_clean)


institution_publication_count <- institution_data_clean %>%
  group_by(institution, country) %>%
  summarise(
    publication_count = n_distinct(record_id),
    .groups = "drop"
  ) %>%
  arrange(desc(publication_count), institution)

print(institution_publication_count, n = Inf)

View(institution_publication_count)


library(ggplot2)
library(dplyr)

top_institutions <- institution_publication_count %>%
  arrange(desc(publication_count), institution) %>%
  slice_head(n = 15) %>%
  mutate(
    institution = factor(
      institution,
      levels = rev(institution)
    )
  )

institution_plot <- ggplot(
  top_institutions,
  aes(x = institution, y = publication_count)
) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Top 15 Institutions by Publication Output",
    x = "Institution",
    y = "Number of Publications"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

print(institution_plot)


institution_collaboration_data <- institution_data_clean %>%
  distinct(record_id, institution)

# Count institutions represented in each publication
institution_collaboration_data %>%
  count(record_id, name = "institution_count") %>%
  arrange(desc(institution_count)) %>%
  print(n = Inf)

options(na.print = "NA")

institution_collaboration_data <- institution_data_clean %>%
  distinct(record_id, institution)

institution_count_per_paper <- institution_collaboration_data %>%
  count(record_id, name = "institution_count") %>%
  arrange(desc(institution_count))

View(institution_count_per_paper)


library(dplyr)

pair_list <- lapply(
  split(
    institution_collaboration_data$institution,
    institution_collaboration_data$record_id
  ),
  function(x) {
    
    x <- sort(unique(x))
    
    if (length(x) < 2) {
      return(NULL)
    }
    
    pairs <- t(combn(x, 2))
    
    data.frame(
      institution_1 = pairs[, 1],
      institution_2 = pairs[, 2]
    )
  }
)

institution_pairs <- bind_rows(
  lapply(names(pair_list), function(id) {
    
    if (is.null(pair_list[[id]])) {
      return(NULL)
    }
    
    pair_list[[id]] %>%
      mutate(record_id = as.integer(id))
  })
)

# Check the results
dim(institution_pairs)

View(institution_pairs)


institution_collaboration_frequency <- institution_pairs %>%
  group_by(institution_1, institution_2) %>%
  summarise(
    collaboration_count = n_distinct(record_id),
    .groups = "drop"
  ) %>%
  arrange(desc(collaboration_count), institution_1)

dim(institution_collaboration_frequency)

View(institution_collaboration_frequency)

sum(institution_collaboration_frequency$collaboration_count > 1)



library(igraph)
library(ggraph)
library(ggplot2)
library(dplyr)

institution_network_data <- institution_collaboration_frequency %>%
  filter(collaboration_count >= 1) %>%
  select(
    from = institution_1,
    to = institution_2,
    weight = collaboration_count
  )

institution_network <- graph_from_data_frame(
  institution_network_data,
  directed = FALSE
)

# Network validation
vcount(institution_network)
ecount(institution_network)
is_simple(institution_network)


length(unique(c(
  institution_collaboration_frequency$institution_1,
  institution_collaboration_frequency$institution_2
)))

igraph::V(institution_network)$name


institution_network_plot <- ggraph(
  institution_network,
  layout = "fr"
) +
  geom_edge_link(
    aes(width = weight),
    alpha = 0.35,
    colour = "grey60"
  ) +
  geom_node_point(
    size = 3,
    colour = "steelblue"
  ) +
  geom_node_text(
    aes(label = name),
    repel = TRUE,
    size = 2.5,
    max.overlaps = 50
  ) +
  scale_edge_width(range = c(0.5, 2)) +
  labs(
    title = "Institutional Collaboration Network",
    subtitle = "Diabetic Foot Ulcer Image Segmentation Research",
    edge_width = "Collaborations"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(institution_network_plot)

ggsave(
  "Institutional_Collaboration_Network.png",
  plot = institution_network_plot,
  width = 18,
  height = 12,
  dpi = 600,
  bg = "white"
)

thematic_periods <- thematic_data %>%
  mutate(
    period = case_when(
      year >= 2019 & year <= 2021 ~ "2019–2021",
      year >= 2022 & year <= 2023 ~ "2022–2023",
      year >= 2024 & year <= 2026 ~ "2024–2026"
    )
  ) %>%
  filter(!is.na(period))

period_keyword_frequency <- thematic_periods %>%
  count(period, keywords, name = "frequency") %>%
  group_by(period) %>%
  arrange(desc(frequency), .by_group = TRUE) %>%
  slice_head(n = 15) %>%
  ungroup()

print(period_keyword_frequency, n = 45)


library(ggplot2)

ggplot(
  period_keyword_frequency,
  aes(
    x = period,
    y = frequency,
    group = keywords,
    colour = keywords
  )
) +
  geom_line(linewidth = 0.7, alpha = 0.7) +
  geom_point(size = 2) +
  labs(
    title = "Thematic Evolution of DFU Image Segmentation Research",
    x = "Publication Period",
    y = "Keyword Frequency",
    colour = "Research Keyword"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    legend.position = "right"
  )

top_10_keywords <- thematic_data %>%
  count(keywords, sort = TRUE) %>%
  slice_head(n = 10) %>%
  pull(keywords)

thematic_top10 <- thematic_data %>%
  filter(keywords %in% top_10_keywords) %>%
  count(year, keywords, name = "frequency") %>%
  complete(
    year = 2019:2026,
    keywords = top_10_keywords,
    fill = list(frequency = 0)
  )

ggplot(
  thematic_top10,
  aes(x = year, y = frequency, colour = keywords, group = keywords)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(breaks = 2019:2026) +
  labs(
    title = "Annual Evolution of the 10 Most Frequent Research Keywords",
    x = "Publication Year",
    y = "Keyword Frequency",
    colour = "Research Keyword"
  ) +
  theme_minimal()


names(fulltext_extraction)

fulltext_extraction$cross_dataset_validation <- NA_character_
names(fulltext_extraction)


gap_analysis <- fulltext_extraction %>%
  filter(final_decision == "Include") %>%
  select(
    record_id,
    title,
    cross_dataset_validation,
    external_validation,
    explainability,
    reproducibility
  ) %>%
  arrange(record_id)

nrow(gap_analysis)

table(fulltext_extraction$final_decision, useNA = "ifany")


gap_analysis <- fulltext_extraction %>%
  filter(final_decision == "Provisional Include") %>%
  select(
    record_id,
    title,
    cross_dataset_validation,
    external_validation,
    explainability,
    reproducibility
  ) %>%
  arrange(record_id)

nrow(gap_analysis)


print(gap_analysis, n = Inf, na.print = "NA")


gap_analysis$cross_dataset_validation[
  match(1:10, gap_analysis$record_id)
] <- c(
  "No", "Yes", "No", "Yes", "No",
  "No", "No", "No", "No", "Unclear"
)

gap_analysis$external_validation[
  match(1:10, gap_analysis$record_id)
] <- c(
  "No", "No", "No", "Yes*", "No",
  "No", "No", "No", "No", "No"
)

gap_analysis$explainability[
  match(1:10, gap_analysis$record_id)
] <- rep("No", 10)

gap_analysis$cross_dataset_validation[
  match(1:10, gap_analysis$record_id)
] <- c(
  "No", "Yes", "No", "Yes", "No",
  "No", "No", "No", "No", "Unclear"
)

gap_analysis[1:10, c("record_id", "cross_dataset_validation")]


gap_analysis$external_validation[
  match(1:10, gap_analysis$record_id)
] <- c(
  "No", "No", "No", "Yes*", "No",
  "No", "No", "No", "No", "No"
)


gap_analysis[1:10, c("record_id", "external_validation")]

gap_analysis$explainability[
  match(1:10, gap_analysis$record_id)
] <- rep("No", 10)

gap_analysis[1:10, c("record_id", "explainability")]


gap_analysis$reproducibility[
  match(1:10, gap_analysis$record_id)
] <- c(
  "Yes (partial)",
  "Unclear",
  "Unclear",
  "Yes",
  "Yes (partial)",
  "Yes",
  "Unclear",
  "Unclear",
  "Yes",
  "Yes (partial)"
)

gap_analysis[1:10, c("record_id", "reproducibility")]



gap_analysis %>%
  filter(!is.na(record_id)) %>%
  select(record_id, title) %>%
  filter(!record_id %in% c(
    1:10, 13, 14, 16:26, 28, 29, 31:36,
    38, 40:42, 45, 47:57, 61:63, 65:67
  ))


library(dplyr)
library(tidyr)

gap_summary <- gap_analysis %>%
  select(
    cross_dataset_validation,
    explainability,
    external_validation,
    reproducibility
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "indicator",
    values_to = "category"
  ) %>%
  mutate(
    indicator = recode(
      indicator,
      cross_dataset_validation = "Cross-dataset validation",
      explainability = "Explainability",
      external_validation = "External validation",
      reproducibility = "Reproducibility"
    ),
    category = ifelse(is.na(category), "Missing", category)
  ) %>%
  count(indicator, category, name = "count") %>%
  arrange(indicator, category)

print(as.data.frame(gap_summary), row.names = FALSE)
View(gap_summary)

# Save the indicator summary
write.csv(
  gap_summary,
  "DFU_Research_Gap_Summary.csv",
  row.names = FALSE
)


gap_analysis <- gap_analysis %>%
  mutate(
    cross_dataset_validation = ifelse(record_id == 86, "No", cross_dataset_validation),
    explainability = ifelse(record_id == 86, "No", explainability),
    external_validation = ifelse(record_id == 86, "No", external_validation),
    reproducibility = ifelse(record_id == 86, "Unclear", reproducibility)
  )

# Check Record 86
gap_analysis %>%
  filter(record_id == 86) %>%
  print()

# Check missing values
colSums(is.na(gap_analysis))


library(dplyr)
library(tidyr)

gap_summary <- gap_analysis %>%
  select(
    cross_dataset_validation,
    explainability,
    external_validation,
    reproducibility
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "indicator",
    values_to = "category"
  ) %>%
  mutate(
    indicator = recode(
      indicator,
      cross_dataset_validation = "Cross-dataset validation",
      explainability = "Explainability",
      external_validation = "External validation",
      reproducibility = "Reproducibility"
    )
  ) %>%
  count(indicator, category, name = "count") %>%
  arrange(indicator, category)

print(as.data.frame(gap_summary), row.names = FALSE)


gap_percentages <- gap_summary %>%
  group_by(indicator) %>%
  mutate(
    percentage = round(count / sum(count) * 100, 1)
  ) %>%
  ungroup()

print(as.data.frame(gap_percentages), row.names = FALSE)
View(gap_percentages)


library(ggplot2)

ggplot(gap_percentages,
       aes(x = category, y = percentage, fill = category)) +
  geom_col(width = 0.65) +
  facet_wrap(~ indicator, scales = "free_x") +
  geom_text(
    aes(label = paste0(percentage, "%")),
    vjust = -0.4,
    size = 3.5
  ) +
  labs(
    title = "Research Gap Assessment in DFU Image Segmentation",
    x = "Assessment",
    y = "Publications (%)"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 25, hjust = 1)
  )


library(dplyr)

integrated_results <- tibble(
  research_dimension = c(
    "Publication growth",
    "Author productivity",
    "Scientific collaboration",
    "Publication sources",
    "Country contribution",
    "Institutional contribution",
    "Keyword analysis",
    "Thematic evolution",
    "Cross-dataset validation",
    "Explainability",
    "External validation",
    "Reproducibility"
  ),
  
  key_finding = c(
    "67 publications from 2019 to 2026",
    "Six authors published three papers each",
    "Average 5.63 co-authors per document",
    "52 publication sources identified",
    "23 countries identified",
    "90 unique institutions identified",
    "568 publication-keyword relationships",
    "Increasing focus on specialised wound segmentation",
    "11 publications demonstrated validation",
    "Only one publication demonstrated explainability",
    "Seven publications demonstrated dataset-level validation",
    "Eight Yes and 17 Yes (partial) classifications"
  )
)

View(integrated_results)

write.csv(
  integrated_results,
  "Integrated_Bibliometric_Research_Gap_Results.csv",
  row.names = FALSE
)