#install.packages("devtools")
#devtools::install_url("https://github.com/immunomind/immunarch/raw/master/immunarch.tar.gz")
#library(immunarch)
install.packages("immunarch")
install.packages("ggpubr")
library(immunarch)
library(ggpubr)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(tidyr)
library(tibble)
library(ggrepel)

getwd()

##Exploratory data analysis
##immdata <- repLoad("C:/Users/sje054/Downloads/immunarch_input_Gills") # Loading data
immdata <- repLoad("C:/Users/sje054/OneDrive - UiT Office 365/BCR/6w_HK_PerC_All") # Loading data

#############NEW SHM
############################################################
## MiXCR V-region mismatch analysis from clones_IGH.tsv files
##
## Uses allVHitsWithScore and allVAlignments directly.
## MiXCR readCount is used for abundance-weighted summaries.
## These are read-weighted estimates, not B-cell counts.
############################################################

library(readr)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(stringr)

############################################################
## 1. Input files and settings
############################################################

input_dir <- "C:/Users/sje054/OneDrive - UiT Office 365/BCR/3w_HK_SP_Balanced"
# Minimum V-reference coverage for the sensitivity-filtered results
coverage_threshold <- 0.90

# Number of abundant V-gene families to display
n_top_families <- 15

group_levels <- c("HKC", "HKI", "SpC", "SpI")

group_colors <- c(
  HKC = "#F8766D",
  HKI = "#7CAE00",
  SpC = "#00BFC4",
  SpI = "#C77CFF"
)

files <- list.files(
  path = input_dir,
  pattern = "\\.clones_IGH\\.tsv$",
  full.names = TRUE
)

if (length(files) == 0) {
  stop("No files ending in .clones_IGH.tsv were found in input_dir.")
}

############################################################
## 2. Read files and derive sample metadata from filenames
############################################################

read_one_file <- function(file) {
  sample_name <- basename(file) |>
    sub("\\.clones_IGH\\.tsv$", "", x = _)
  
  group_name <- sub("_.*$", "", sample_name)
  
  if (!group_name %in% group_levels) {
    stop(
      "Could not identify a recognized group from filename: ",
      basename(file),
      "\nExpected sample prefixes such as HKC, HKI, SpC, or SpI."
    )
  }
  
  dat <- read_tsv(file, show_col_types = FALSE)
  
  required_columns <- c(
    "cloneId",
    "readCount",
    "allVHitsWithScore",
    "allVAlignments"
  )
  
  missing_columns <- setdiff(required_columns, names(dat))
  if (length(missing_columns) > 0) {
    stop(
      "Missing required columns in ", basename(file), ": ",
      paste(missing_columns, collapse = ", ")
    )
  }
  
  dat %>%
    mutate(
      Sample = sample_name,
      Group = group_name,
      Tissue = ifelse(grepl("^HK", group_name), "Head kidney", "Spleen"),
      Condition = ifelse(grepl("I$", group_name), "Infected", "Control"),
      readCount = as.numeric(readCount)
    )
}

clones <- map_dfr(files, read_one_file) %>%
  mutate(
    Group = factor(Group, levels = group_levels)
  )

cat("Files read:", length(files), "\n")
cat("Clonotype rows read:", nrow(clones), "\n")
cat("Samples:", n_distinct(clones$Sample), "\n")

############################################################
## 3. Helpers to parse MiXCR V hits and alignment records
############################################################

# Union length for zero-based, end-exclusive intervals
interval_union_length <- function(starts, ends) {
  keep <- is.finite(starts) & is.finite(ends) & ends > starts
  starts <- starts[keep]
  ends <- ends[keep]
  
  if (length(starts) == 0) {
    return(0L)
  }
  
  ord <- order(starts)
  starts <- starts[ord]
  ends <- ends[ord]
  
  total <- 0
  current_start <- starts[1]
  current_end <- ends[1]
  
  if (length(starts) > 1) {
    for (i in 2:length(starts)) {
      if (starts[i] <= current_end) {
        current_end <- max(current_end, ends[i])
      } else {
        total <- total + current_end - current_start
        current_start <- starts[i]
        current_end <- ends[i]
      }
    }
  }
  
  total + current_end - current_start
}

# Parse mutation codes such as SC287G, DG7, or I15G.
# S = substitution, D = deletion, I = insertion.
parse_mutation_codes <- function(x) {
  empty <- tibble(
    event_type = character(),
    position = integer(),
    from = character(),
    to = character(),
    mutation = character()
  )
  
  if (is.na(x) || !nzchar(x)) {
    return(empty)
  }
  
  pattern <- "S[ACGTN][0-9]+[ACGTN]|D[ACGTN][0-9]+|I[0-9]+[ACGTN]"
  tokens <- regmatches(x, gregexpr(pattern, x, perl = TRUE))[[1]]
  
  if (length(tokens) == 0 || identical(tokens, character(0))) {
    return(empty)
  }
  
  map_dfr(tokens, function(token) {
    type <- substr(token, 1, 1)
    position <- as.integer(str_extract(token, "[0-9]+"))
    
    if (type == "S") {
      from_base <- substr(token, 2, 2)
      to_base <- substr(token, nchar(token), nchar(token))
      mutation <- paste0(from_base, ">", to_base)
    } else if (type == "D") {
      from_base <- substr(token, 2, 2)
      to_base <- NA_character_
      mutation <- "deletion"
    } else {
      from_base <- NA_character_
      to_base <- substr(token, nchar(token), nchar(token))
      mutation <- "insertion"
    }
    
    tibble(
      event_type = type,
      position = position,
      from = from_base,
      to = to_base,
      mutation = mutation
    )
  })
}

# Parse one alignment entry:
# targetFrom|targetTo|targetLength|queryFrom|queryTo|mutations|alignmentScore
parse_alignment_entry <- function(x) {
  fields <- strsplit(x, "|", fixed = TRUE)[[1]]
  
  if (length(fields) != 7) {
    return(NULL)
  }
  
  tibble(
    target_from = suppressWarnings(as.numeric(fields[1])),
    target_to = suppressWarnings(as.numeric(fields[2])),
    target_length = suppressWarnings(as.numeric(fields[3])),
    query_from = suppressWarnings(as.numeric(fields[4])),
    query_to = suppressWarnings(as.numeric(fields[5])),
    mutations = fields[6],
    alignment_score = suppressWarnings(as.numeric(fields[7]))
  )
}

# Parse the best-scoring V allele and the matching alignment group.
parse_clone_v_alignment <- function(v_hits, v_alignments) {
  empty_metrics <- tibble(
    V_allele = NA_character_,
    V_family = NA_character_,
    target_length = NA_real_,
    covered_nt = NA_real_,
    alignment_coverage = NA_real_,
    n_substitutions = NA_integer_,
    n_insertions = NA_integer_,
    n_deletions = NA_integer_,
    alignment_status = "missing V hit/alignment"
  )
  
  empty_events <- tibble(
    event_type = character(),
    position = integer(),
    from = character(),
    to = character(),
    mutation = character()
  )
  
  if (is.na(v_hits) || is.na(v_alignments)) {
    return(list(metrics = empty_metrics, events = empty_events))
  }
  
  # V hits are comma-separated, with scores in parentheses.
  hits <- trimws(strsplit(v_hits, ",", fixed = TRUE)[[1]])
  if (length(hits) == 0 || !nzchar(hits[1])) {
    return(list(metrics = empty_metrics, events = empty_events))
  }
  
  hit_scores <- suppressWarnings(as.numeric(
    sub("^.*\\(([-+]?[0-9]*\\.?[0-9]+)\\)$", "\\1", hits)
  ))
  hit_scores[!is.finite(hit_scores)] <- -Inf
  best_hit_index <- if (all(hit_scores == -Inf)) 1L else which.max(hit_scores)
  
  best_allele <- sub("\\([^()]*\\)$", "", hits[best_hit_index])
  best_family <- sub("-.*$", "", best_allele)
  
  # Semicolons separate V-hit alignment groups. Commas within a group
  # can represent multiple aligned segments.
  alignment_groups <- strsplit(v_alignments, ";", fixed = TRUE)[[1]]
  
  if (length(alignment_groups) < best_hit_index) {
    metrics <- empty_metrics %>%
      mutate(
        V_allele = best_allele,
        V_family = best_family,
        alignment_status = "no alignment group for top V hit"
      )
    return(list(metrics = metrics, events = empty_events))
  }
  
  best_group <- alignment_groups[best_hit_index]
  segments <- trimws(strsplit(best_group, ",", fixed = TRUE)[[1]])
  
  parsed_segments <- map(segments, parse_alignment_entry) |>
    compact() |>
    bind_rows()
  
  if (nrow(parsed_segments) == 0) {
    metrics <- empty_metrics %>%
      mutate(
        V_allele = best_allele,
        V_family = best_family,
        alignment_status = "could not parse alignment"
      )
    return(list(metrics = metrics, events = empty_events))
  }
  
  parsed_segments <- parsed_segments %>%
    filter(
      is.finite(target_from),
      is.finite(target_to),
      target_to > target_from
    )
  
  if (nrow(parsed_segments) == 0) {
    metrics <- empty_metrics %>%
      mutate(
        V_allele = best_allele,
        V_family = best_family,
        alignment_status = "no valid aligned interval"
      )
    return(list(metrics = metrics, events = empty_events))
  }
  
  covered_nt <- interval_union_length(
    parsed_segments$target_from,
    parsed_segments$target_to
  )
  
  target_length <- max(parsed_segments$target_length, na.rm = TRUE)
  
  events <- map_dfr(
    parsed_segments$mutations,
    parse_mutation_codes
  ) %>%
    distinct(event_type, position, from, to, .keep_all = TRUE)
  
  metrics <- tibble(
    V_allele = best_allele,
    V_family = best_family,
    target_length = target_length,
    covered_nt = covered_nt,
    alignment_coverage = if (is.finite(target_length) && target_length > 0) {
      covered_nt / target_length
    } else {
      NA_real_
    },
    n_substitutions = sum(events$event_type == "S"),
    n_insertions = sum(events$event_type == "I"),
    n_deletions = sum(events$event_type == "D"),
    alignment_status = "ok"
  )
  
  list(metrics = metrics, events = events)
}

############################################################
## 4. Parse each clonotype's top V alignment
############################################################

parsed <- map(seq_len(nrow(clones)), function(i) {
  parse_clone_v_alignment(
    v_hits = clones$allVHitsWithScore[i],
    v_alignments = clones$allVAlignments[i]
  )
})

parsed_metrics <- map_dfr(parsed, "metrics")

shm_results <- bind_cols(clones, parsed_metrics) %>%
  mutate(
    mutation_frequency = ifelse(
      covered_nt > 0,
      n_substitutions / covered_nt,
      NA_real_
    )
  )

# Collect substitution events for the mutation spectrum.
mutation_events <- map_dfr(seq_along(parsed), function(i) {
  events <- parsed[[i]]$events
  
  if (nrow(events) == 0) {
    return(tibble())
  }
  
  events %>%
    mutate(
      Sample = clones$Sample[i],
      Group = clones$Group[i],
      readCount = clones$readCount[i],
      V_family = parsed_metrics$V_family[i]
    )
})

cat("Rows with a parsed top V alignment:",
    sum(shm_results$alignment_status == "ok"), "\n")
cat("Rows without a parsed top V alignment:",
    sum(shm_results$alignment_status != "ok"), "\n")

############################################################
## 5. QC summaries
############################################################

alignment_qc <- shm_results %>%
  group_by(Sample, Group) %>%
  summarise(
    clonotype_rows = n(),
    rows_with_alignment = sum(alignment_status == "ok"),
    rows_coverage_ge_threshold = sum(
      alignment_status == "ok" &
        alignment_coverage >= coverage_threshold,
      na.rm = TRUE
    ),
    total_read_count = sum(readCount, na.rm = TRUE),
    read_count_coverage_ge_threshold = sum(
      readCount[
        alignment_status == "ok" &
          alignment_coverage >= coverage_threshold
      ],
      na.rm = TRUE
    ),
    .groups = "drop"
  )

print(alignment_qc, n = Inf)

############################################################
## 6. Abundance-weighted and unweighted sample estimates
############################################################

summarise_shm_by_sample <- function(data, label) {
  data %>%
    filter(
      alignment_status == "ok",
      !is.na(mutation_frequency),
      covered_nt > 0
    ) %>%
    group_by(Sample, Group, Tissue, Condition) %>%
    summarise(
      total_substitutions_weighted = sum(
        n_substitutions * readCount,
        na.rm = TRUE
      ),
      total_aligned_nt_weighted = sum(
        covered_nt * readCount,
        na.rm = TRUE
      ),
      abundance_weighted_frequency = ifelse(
        total_aligned_nt_weighted > 0,
        total_substitutions_weighted / total_aligned_nt_weighted,
        NA_real_
      ),
      unweighted_mean_frequency = mean(
        mutation_frequency,
        na.rm = TRUE
      ),
      n_clonotypes = n(),
      .groups = "drop"
    ) %>%
    mutate(coverage_set = label)
}

sample_shm_all <- summarise_shm_by_sample(
  shm_results,
  "All parsed alignments"
)

sample_shm_cov90 <- summarise_shm_by_sample(
  shm_results %>%
    filter(alignment_coverage >= coverage_threshold),
  paste0("Coverage >= ", coverage_threshold * 100, "%")
)

sample_shm_sensitivity <- bind_rows(
  sample_shm_all,
  sample_shm_cov90
)

print(
  sample_shm_sensitivity %>%
    select(
      Sample, Group, coverage_set,
      abundance_weighted_frequency,
      unweighted_mean_frequency,
      n_clonotypes
    ),
  n = Inf
)

############################################################
## 7. Overall SHM/mismatch frequency plot by group
############################################################

kw_all <- kruskal.test(
  abundance_weighted_frequency ~ Group,
  data = sample_shm_all
)
kw_cov90 <- kruskal.test(
  abundance_weighted_frequency ~ Group,
  data = sample_shm_cov90
)

cat("\nKruskal-Wallis, all parsed alignments: p =",
    signif(kw_all$p.value, 4), "\n")
cat("Kruskal-Wallis, coverage-filtered: p =",
    signif(kw_cov90$p.value, 4), "\n")

p_shm_all <- ggplot(
  sample_shm_all,
  aes(x = Group, y = abundance_weighted_frequency, fill = Group)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.12, size = 2.8, colour = "black") +
  scale_fill_manual(values = group_colors) +
  theme_bw(base_size = 13) +
  labs(
    title = "IGH V-region substitution frequency",
    subtitle = paste0(
      "All parsed alignments; Kruskal-Wallis p = ",
      signif(kw_all$p.value, 3)
    ),
    x = "Group",
    y = "Abundance-weighted substitution frequency"
  ) +
  theme(legend.position = "none")

p_shm_cov90 <- ggplot(
  sample_shm_cov90,
  aes(x = Group, y = abundance_weighted_frequency, fill = Group)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.12, size = 2.8, colour = "black") +
  scale_fill_manual(values = group_colors) +
  theme_bw(base_size = 13) +
  labs(
    title = "IGH V-region substitution frequency",
    subtitle = paste0(
      "Coverage >= ", coverage_threshold * 100,
      "%; Kruskal-Wallis p = ",
      signif(kw_cov90$p.value, 3)
    ),
    x = "Group",
    y = "Abundance-weighted substitution frequency"
  ) +
  theme(legend.position = "none")

print(p_shm_all)
print(p_shm_cov90)

############################################################
## 8. SHM frequency by abundant V-gene family and group
############################################################

family_abundance <- shm_results %>%
  filter(
    alignment_status == "ok",
    !is.na(V_family),
    !is.na(mutation_frequency),
    alignment_coverage >= coverage_threshold
  ) %>%
  group_by(V_family) %>%
  summarise(
    total_read_count = sum(readCount, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  slice_max(total_read_count, n = n_top_families, with_ties = FALSE)

top_families <- family_abundance$V_family

sample_family_shm <- shm_results %>%
  filter(
    alignment_status == "ok",
    V_family %in% top_families,
    !is.na(mutation_frequency),
    alignment_coverage >= coverage_threshold
  ) %>%
  group_by(Sample, Group, V_family) %>%
  summarise(
    total_substitutions_weighted = sum(
      n_substitutions * readCount,
      na.rm = TRUE
    ),
    total_aligned_nt_weighted = sum(
      covered_nt * readCount,
      na.rm = TRUE
    ),
    mutation_frequency = ifelse(
      total_aligned_nt_weighted > 0,
      total_substitutions_weighted / total_aligned_nt_weighted,
      NA_real_
    ),
    .groups = "drop"
  )

p_v_family <- ggplot(
  sample_family_shm,
  aes(x = Group, y = mutation_frequency, fill = Group)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.12, size = 1.8, colour = "black") +
  facet_wrap(~V_family, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = group_colors) +
  theme_bw(base_size = 11) +
  labs(
    title = "V-region substitution frequency by abundant V-gene family",
    subtitle = paste0(
      "Top ", length(top_families),
      " families by read count; V-alignment coverage >= ",
      coverage_threshold * 100, "%"
    ),
    x = "Group",
    y = "Abundance-weighted substitution frequency"
  ) +
  theme(legend.position = "none")

print(p_v_family)

############################################################
## 9. Mutation substitution spectrum
############################################################

mutation_classes <- c(
  "A>C", "A>G", "A>T",
  "C>A", "C>G", "C>T",
  "G>A", "G>C", "G>T",
  "T>A", "T>C", "T>G"
)

mutation_spectrum <- mutation_events %>%
  filter(event_type == "S", mutation %in% mutation_classes) %>%
  group_by(Group, mutation) %>%
  summarise(
    weighted_substitutions = sum(readCount, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  complete(
    Group = factor(group_levels, levels = group_levels),
    mutation = mutation_classes,
    fill = list(weighted_substitutions = 0)
  ) %>%
  group_by(Group) %>%
  mutate(
    percentage = ifelse(
      sum(weighted_substitutions) > 0,
      100 * weighted_substitutions / sum(weighted_substitutions),
      0
    ),
    mutation = factor(mutation, levels = mutation_classes)
  ) %>%
  ungroup()

p_mutation_spectrum <- ggplot(
  mutation_spectrum,
  aes(x = mutation, y = percentage, fill = Group)
) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  scale_fill_manual(values = group_colors) +
  theme_bw(base_size = 12) +
  labs(
    title = "Comparison of V-region substitution spectra",
    x = "Mutation type",
    y = "Relative frequency (%)",
    fill = "Group"
  )

print(p_mutation_spectrum)




