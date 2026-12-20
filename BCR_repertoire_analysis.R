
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
library(scales)
library(purrr)

##Exploratory data analysis
immdata <- repLoad("C:/Users/sje054/OneDrive - UiT Office 365/BCR/3w_HK_Sp_Balanced") # Loading data


#number of clones/seq-depth
Res = repExplore(immdata$data, "clones")   
vis(Res)

#################################New
##script to modify the title of the above figure
clone_plot <- immdata$data %>%
  repExplore("clones") %>%
  vis()

clone_plot +
  labs(
    title = "Productive IGH clones per sample",
    subtitle = NULL,
    x = "Sample",
    y = "Number of clones"
  )
############# New script to change sample names
clone_plot <- immdata$data %>%
  repExplore("clones") %>%
  vis()

clone_plot +
  scale_x_discrete(
    labels = function(x) sub(
      "^([A-Za-z]{3})_([0-9]+).*$",
      "\\1_\\2",
      x
    )
  ) +
  labs(
    title = "Productive IGH clones per sample",
    subtitle = NULL,
    x = "Sample",
    y = "Number of clones"
  )
#############################End

####No. of clonotypes
repExplore(immdata$data, "volume") %>% vis() 

##############################################New
##Script to change the figure title
clonotype_plot <- immdata$data %>%
  repExplore("volume") %>%
  vis() +
  labs(
    title = "Unique productive IGH clonotypes per sample",
    subtitle = NULL,
    x = "Sample",
    y = "Number of clonotypes"
  )

clonotype_plot

###################New script to change the name of the samples
clonotype_plot <- immdata$data %>%
  repExplore("volume") %>%
  vis() +
  scale_x_discrete(
    labels = function(x) sub(
      "^([A-Za-z]{3})_([0-9]+).*$",
      "\\1_\\2",
      x
    )
  ) +
  labs(
    title = "Unique productive IGH clonotypes per sample",
    subtitle = NULL,
    x = "Sample",
    y = "Number of clonotypes"
  )

clonotype_plot

###################################End

repExplore(immdata$data, "len") %>% vis()  #CDR3 length nucleotide
#repExplore(immdata_filtered$data, "len", .col = "aa") %>% vis() ## CDR3 Length in aa

exp_len <- repExplore(immdata$data, .method = "len", .col = "aa")
exp_cnt <- repExplore(immdata$data, .method = "count")
exp_vol <- repExplore(immdata$data, .method = "volume")

##########New to change sample names
exp_cnt <- repExplore(immdata$data, .method = "count")

count_plot <- vis(exp_cnt) +
  scale_color_discrete(
    name = "Sample",
    labels = function(x) {
      sub("^([A-Za-z]{3})_([0-9]+).*$", "\\1_\\2", x)
    }
  ) +
  labs(
    title = "A",
    x = "Abundance",
    y = "Number of clonotypes"
  )

count_plot
###########

#####CDR3 distribution for all samples
# 1. Run the immunarch sequence length exploration
exp_len <- repExplore(immdata$data, .method = "len", .col = "aa")

# 2. Filter data and clean up the sample names
filtered_len <- exp_len %>%
  filter(Length >= 6 & Length <= 22) %>%
  mutate(Sample = gsub("\\.clones_IGH", "", Sample)) # Removes the suffix from names

# 3. Create the distribution plot
p <- ggplot(filtered_len, aes(x = Length, y = Count, fill = Sample)) +
  geom_bar(stat = "identity", position = "dodge", alpha = 0.8) +
  # Set the axis limits from 6 to 22, breaking at intervals of 4
  scale_x_continuous(
    limits = c(6, 24),
    breaks = seq(6, 24, by = 2)
  ) +
  theme_minimal() +
  labs(
    title = "CDR3 Length Distribution",
    x = "CDR3 Length (Amino Acids)",
    y = "Count / Abundance",
    fill = "Samples" 
  ) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "right" 
  )

print(p)

############ CDR3 distribution with tisses merged
# 1. Run the immunarch sequence length exploration
exp_len <- repExplore(immdata$data, .method = "len", .col = "aa")

# 2. Filter, clean names, group by prefix, and calculate Mean and SD per group/length
# 2. Filter, clean names, group by sample category, and calculate Mean and SD per group/length
filtered_len <- exp_len %>%
  # Filter length range
  filter(Length >= 6 & Length <= 22) %>%
  
  # Remove file suffix
  mutate(Sample = gsub("\\.clones_IGH", "", Sample)) %>%
  
  # Extract group name (HKC, HKI, SpC, SpI)
  mutate(Group = sub("^((HKC|HKI|SpC|SpI)).*", "\\1", Sample)) %>%
  
  # Assign "Other" if sample name doesn't match expected groups
  mutate(Group = ifelse(Group %in% c("HKC", "HKI", "SpC", "SpI"),
                        Group, "Private")) %>%
  
  # Calculate mean and SD across samples within each group
  group_by(Group, Length) %>%
  summarize(
    Avg_Count = mean(Count, na.rm = TRUE),
    SD_Count  = sd(Count, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  
  # Replace NA SD values (when only one sample contributes)
  mutate(SD_Count = ifelse(is.na(SD_Count), 0, SD_Count))

# 3. Create the aggregated distribution plot with upper error bars
p <- ggplot(filtered_len, aes(x = Length, y = Avg_Count, fill = Group)) +
  # Using position_dodge2 adds clean spacing for error bars automatically
  geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.8) +
  geom_errorbar(
    aes(ymin = Avg_Count, ymax = Avg_Count + SD_Count),
    position = position_dodge(width = 0.9),
    width = 0.2,
    color = "black", 
    linewidth = 0.5
  ) +
  # Configure axis parameters
  scale_x_continuous(
    limits = c(6, 24),
    breaks = seq(6, 24, by = 2)
  ) +
  theme_minimal() +
  labs(
    title = "E",
    x = "CDR3 Length (Amino Acids)",
    y = "Average Count / Abundance",
    fill = "Tissue Groups"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "right",
    legend.box.spacing = unit(0.1, "cm"),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  )

print(p)

############CDR3 length per sample

# 1. Calculate the mean and SD of CDR3 amino acid length per sample
stats_list <- lapply(immdata$data, function(sample_df) {
  lengths <- nchar(sample_df$CDR3.aa)
  data.frame(
    Avg_Length = mean(lengths, na.rm = TRUE),
    SD_Length  = sd(lengths, na.rm = TRUE)
  )
})

# 2. Combine data, clean suffix, and group by sample category
avg_df <- bind_rows(stats_list, .id = "Sample") %>%
  mutate(
    Sample = gsub("\\.clones_IGH", "", Sample),
    Group = sub("_.*", "", Sample)   # Extract HKC, HKI, SpC, or SpI
  ) %>%
  mutate(
    Group = ifelse(Group %in% c("HKC", "HKI", "SpC", "SpI"),
                   Group, "Private")
  )

####new sample name
# 2. Combine data, simplify sample names, and assign groups
sample_order <- c(
  "HKC_3", "HKC_4", "HKC_5",
  "HKI_1", "HKI_4", "HKI_5",
  "SpC_1", "SpC_3", "SpC_5",
  "SpI_1", "SpI_2", "SpI_5"
)

avg_df <- bind_rows(stats_list, .id = "Sample") %>%
  mutate(
    Sample = sub("\\.clones_IGH$", "", Sample),
    Group = sub("_.*", "", Sample),
    Sample = sub("^((HKC|HKI|SpC|SpI)_[0-9]+).*$", "\\1", Sample),
    Group = ifelse(Group %in% c("HKC", "HKI", "SpC", "SpI"),
                   Group, "Private"),
    Sample = factor(Sample, levels = sample_order)
  )

# 3. Create the bar plot
p <- ggplot(avg_df, aes(x = Sample, y = Avg_Length, fill = Group)) +
  geom_bar(stat = "identity", alpha = 0.8) +
  geom_errorbar(
    aes(ymin = Avg_Length, ymax = Avg_Length + SD_Length),
    width = 0.2,
    color = "black",
    linewidth = 0.7
  ) +
  scale_y_continuous(
    limits = c(0, NA),
    breaks = seq(
      0,
      ceiling(max(avg_df$Avg_Length + avg_df$SD_Length, na.rm = TRUE) / 5) * 5,
      by = 5
    ),
    expand = expansion(mult = c(0, 0.05))
  ) +
  theme_minimal() +
  labs(
    title = "Average CDR3 Length per Sample",
    y = "Average Length (aa)",
    x = "Sample"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

print(p)


####################Top clones by sample
imm_top <- repClonality(immdata$data, .method = "top", .head = c(10, 100, 1000, 3000, 10000))
imm_top
vis(imm_top)

##########################################New
##script to modify theabove figure title
clonal_proportion_plot <- repClonality(
  immdata$data,
  "top",
  .head = c(10, 100, 1000, 3000, 10000)
) %>%
  vis() +
  labs(
    title = "Clonal abundance distribution across IGH repertoires",
    subtitle = NULL,
    x = "Sample",
    y = "Proportion of repertoire"
  )

clonal_proportion_plot

################New script to change the sample name for the above script
# Copy the data and shorten sample names for plotting
immdata_plot <- immdata$data
names(immdata_plot) <- sub(
  "^([A-Za-z]{3})_([0-9]+).*$",
  "\\1_\\2",
  names(immdata_plot)
)

clonal_proportion_plot <- repClonality(
  immdata_plot,
  "top",
  .head = c(10, 100, 1000, 3000, 10000)
) %>%
  vis() +
  labs(
    title = "B",
    subtitle = NULL,
    x = "Sample",
    y = "Proportion of repertoire"
  )

clonal_proportion_plot
########################################################end

####After down sampling
#########################################################
#repExplore(immdata$data, "count") %>% vis() #distribution of abundances or structure of clones 

#########Immunarch downsample command with 
##set.seed to ensure reproducibility 
set.seed(123)
imm_ds <- repSample(
  immdata$data,
  "downsample"
)

##scrips to check imm_ds content>>Start
imm_ds_summary <- imap_dfr(imm_ds, function(df, sample_name) {
  tibble(
    Sample = sample_name,
    n_clonotypes = nrow(df),
    total_clones = sum(df$Clones, na.rm = TRUE),
    unique_CDR3_aa = n_distinct(df$CDR3.aa),
    mean_clones_per_clonotype = mean(df$Clones, na.rm = TRUE),
    max_clones_per_clonotype = max(df$Clones, na.rm = TRUE)
  )
})

#View(imm_ds_summary)
###END

##Downsampling without reproducibility
##imm_ds <- repSample(immdata$data, "downsample")

repSample(immdata$data, "downsample") %>% repExplore("clones") %>% vis()
repSample(immdata$data, "downsample") %>% 
  repExplore("clones") %>% 
  vis() +
  labs(title = "Number of Clones per Downsampled Sample")

##NEW to determin the downsampling n
###########################################################################
############################################################
## Downsample repertoires and report the downsampling depth
############################################################

## Original repertoire sizes
original_sizes <- tibble(
  Sample = names(immdata$data),
  Original_clonotypes = sapply(
    immdata$data,
    nrow
  ),
  Original_clone_count = sapply(
    immdata$data,
    function(x) sum(x$Clones, na.rm = TRUE)
  )
)

print(original_sizes)

## The smallest total clone count determines the automatic
## downsampling depth used by repSample(..., "downsample")
target_depth <- min(original_sizes$Original_clone_count, na.rm = TRUE)

cat(
  "\nAutomatic downsampling depth:",
  target_depth,
  "clones per sample\n\n"
)

## Sizes after downsampling
downsampled_sizes <- tibble(
  Sample = names(imm_ds),
  Downsampled_clonotypes = sapply(
    imm_ds,
    nrow
  ),
  Downsampled_clone_count = sapply(
    imm_ds,
    function(x) sum(x$Clones, na.rm = TRUE)
  )
)

## Combine original and downsampled summaries
downsampling_summary <- original_sizes %>%
  left_join(
    downsampled_sizes,
    by = "Sample"
  ) %>%
  mutate(
    Target_depth = target_depth,
    Percent_clones_retained =
      100 * Downsampled_clone_count / Original_clone_count,
    Percent_clonotypes_retained =
      100 * Downsampled_clonotypes / Original_clonotypes
  )

print(downsampling_summary)
######################################################################end of the above script

############################################################
## CLEAN DIVERSITY / CLONALITY FIGURE SCRIPT
## Samples: HKC, HKI, SpC, SpI
## Input objects required:
##   imm_ds
##   div_res

library(ggpubr)
library(patchwork)

group_levels <- c("HKC", "HKI", "SpC", "SpI")

get_group <- function(x) {
  x <- gsub("\\.clones_IGH", "", x)
  sub("_.*", "", x)
}

############################################################
## 1. Chao1
############################################################

div_res <- repDiversity(
  imm_ds,
  .method = "chao1"
)

div_df <- data.frame(
  Sample = rownames(div_res),
  Chao1 = div_res[, "Estimator"]
) %>%
  mutate(
    Sample = gsub("\\.clones_IGH", "", Sample),
    Tissue = factor(get_group(Sample), levels = group_levels)
  ) %>%
  filter(!is.na(Tissue))

table(div_df$Tissue)

############################################################
## 2. Hill q = 5
############################################################

div5_df <- repDiversity(
  imm_ds,
  .method = "div",
  .q = 5,
  .do.norm = NA,
  .laplace = 0
) %>%
  mutate(
    Sample = gsub("\\.clones_IGH", "", Sample),
    Tissue = factor(get_group(Sample), levels = group_levels)
  ) %>%
  filter(!is.na(Tissue))

############################################################
## 3. Hill q = 2
############################################################

div2_df <- repDiversity(
  imm_ds,
  .method = "div",
  .q = 2,
  .do.norm = NA,
  .laplace = 0
) %>%
  mutate(
    Sample = gsub("\\.clones_IGH", "", Sample),
    Tissue = factor(get_group(Sample), levels = group_levels)
  ) %>%
  filter(!is.na(Tissue))

############################################################
## 4. Gini
############################################################

gini <- repDiversity(
  imm_ds,
  .method = "gini"
)

gini_df <- data.frame(
  Sample = rownames(gini),
  Gini = gini[, 1]
) %>%
  mutate(
    Sample = gsub("\\.clones_IGH", "", Sample),
    Tissue = factor(get_group(Sample), levels = group_levels)
  ) %>%
  filter(!is.na(Tissue))

############################################################
## 5. Check all sample numbers
############################################################

table(div_df$Tissue)
table(div5_df$Tissue)
table(div2_df$Tissue)
table(gini_df$Tissue)

############################################################
## 6. Statistics
############################################################

kruskal.test(Chao1 ~ Tissue, data = div_df)
kruskal.test(Value ~ Tissue, data = div5_df)
kruskal.test(Value ~ Tissue, data = div2_df)
kruskal.test(Gini ~ Tissue, data = gini_df)

pairwise.wilcox.test(div_df$Chao1, div_df$Tissue, p.adjust.method = "BH")
pairwise.wilcox.test(div5_df$Value, div5_df$Tissue, p.adjust.method = "BH")
pairwise.wilcox.test(div2_df$Value, div2_df$Tissue, p.adjust.method = "BH")
pairwise.wilcox.test(gini_df$Gini, gini_df$Tissue, p.adjust.method = "BH")

############################################################
## 7. Plot theme
############################################################

theme_journal <- theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid = element_blank()
  )

############################################################
## 8. Four-panel figure
############################################################
pA <- ggplot(div_df, aes(Tissue, Chao1, fill = Tissue)) +
  geom_boxplot(width = 0.6, alpha = 0.85, outlier.shape = NA) +
  geom_jitter(width = 0.1, size = 2.8) +
  stat_compare_means(method = "kruskal.test",
                     label.y = 6200,
                     size = 3.5
  ) +
  expand_limits(y = 6700) +
  labs(
    title = "A",
    x = "",
    y = "Chao1"
  ) +
  theme_journal +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(hjust = 0)
  )

pC <- ggplot(div5_df, aes(Tissue, Value, fill = Tissue)) +
  geom_boxplot(width = 0.6, alpha = 0.85, outlier.shape = NA) +
  geom_jitter(width = 0.1, size = 2.8) +
  #stat_compare_means(method = "kruskal.test") +
  labs(
    title = "C",
    x = "",
    y = "Hill q = 5"
  ) +
  theme_journal +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(hjust = 0)
  )

pB <- ggplot(div2_df, aes(Tissue, Value, fill = Tissue)) +
  geom_boxplot(width = 0.6, alpha = 0.85, outlier.shape = NA) +
  geom_jitter(width = 0.1, size = 2.8) +
  #stat_compare_means(method = "kruskal.test") +
  labs(
    title = "B",
    x = "",
    y = "Hill q = 2"
  ) +
  theme_journal +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(hjust = 0)
  )

pD <- ggplot(gini_df, aes(Tissue, Gini, fill = Tissue)) +
  geom_boxplot(width = 0.6, alpha = 0.85, outlier.shape = NA) +
  geom_jitter(width = 0.1, size = 2.8) +
  #stat_compare_means(method = "kruskal.test") +
  labs(
    title = "D",
    x = "",
    y = "Gini index"
  ) +
  theme_journal +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(hjust = 0)
  )

fig1 <- (pA | pB) / (pC | pD)

fig1


######################################################
#Analysis based on genes
##########################################################

###Collapse V genes to family level>>removes quality score and allel level info
## Collapse V-gene names to family labels
clean_v_family <- function(x) {
  x <- sub("\\(.*\\)", "", x)       # remove parenthetical quality score
  x <- sub("\\*.*$", "", x)         # remove allele designation
  x <- sub("-.*$", "", x)           # remove gene-level suffix after hyphen
  x <- sub("_?S[0-9]+$", "", x)     # remove terminal S plus digits
  x
}

##Build V-family abundance table
v_df <- lapply(names(imm_ds), function(samp) {
  
  df <- imm_ds[[samp]]
  
  df$V.clean <- clean_v_family(df$V.name)
  
  df %>%
    group_by(V.clean) %>%
    summarise(
      Proportion = sum(Proportion, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Sample = sub("\\.clones_IGH$", "", samp)
    )
  
}) %>%
  bind_rows()

###########the above script but script to remove the training 'S_'
clean_v_family <- function(x) {
  x <- as.character(x)
  
  # Remove annotations in parentheses and allele information
  x <- sub("\\(.*\\)", "", x)
  x <- sub("\\*.*$", "", x)
  
  # Remove a trailing S-number suffix: IGHV1DS3 -> IGHV1D
  x <- sub("S_?[0-9]+$", "", x, ignore.case = TRUE)
  
  # Collapse gene-level names to family level: IGHV1-100 -> IGHV1
  x <- sub("-.*$", "", x)
  
  x
}

# Build the V-family abundance table
v_df <- lapply(names(imm_ds), function(samp) {
  df <- imm_ds[[samp]]
  
  df$V.clean <- clean_v_family(df$V.name)
  
  df %>%
    group_by(V.clean) %>%
    summarise(
      Proportion = sum(Proportion, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Sample = sub("\\.clones_IGH$", "", samp)
    )
}) %>%
  bind_rows()
#############end of trailing 'S' script

##Select top V genes overall
top_v <- v_df %>%
  group_by(V.clean) %>%
  summarise(Total = sum(Proportion)) %>%
  arrange(desc(Total)) %>%
  slice(1:20) %>%
  pull(V.clean)

##Create heatmap matrix
v_mat <- v_df %>%
  filter(V.clean %in% top_v) %>%
  select(Sample, V.clean, Proportion) %>%
  pivot_wider(
    names_from = Sample,
    values_from = Proportion,
    values_fill = 0
  )

mat <- as.matrix(v_mat[, -1])
rownames(mat) <- v_mat$V.clean

##Z-score normalize rows
mat_z <- t(scale(t(mat)))


########the above script (from 701-737) but with the appropriate CDR3 QCs
##Productive
##C/N-terminus anchors

# The 12 balanced samples used in the paper
balanced_samples <- c(
  "HKC_3C3w", "HKC_4C3w", "HKC_5C3w",
  "HKI_1I3w", "HKI_4I3w", "HKI_5I3w",
  "SpC_1C3w", "SpC_3C3w", "SpC_5C3w",
  "SpI_1I3w", "SpI_2I3w", "SpI_5I3w"
)

# Check that the required samples are present
available_samples <- sub("\\.clones_IGH$", "", names(imm_ds))
missing_samples <- setdiff(balanced_samples, available_samples)

if (length(missing_samples) > 0) {
  stop(
    "These required samples are missing from imm_ds: ",
    paste(missing_samples, collapse = ", ")
  )
}

# Extract CDR3 amino-acid sequences and MiXCR clone counts
all_clones <- lapply(names(imm_ds), function(samp) {
  df <- imm_ds[[samp]]
  
  required_columns <- c("CDR3.aa", "Clones")
  missing_columns <- setdiff(required_columns, names(df))
  
  if (length(missing_columns) > 0) {
    stop(
      "Sample ", samp, " is missing: ",
      paste(missing_columns, collapse = ", ")
    )
  }
  
  data.frame(
    Sample = samp,
    CDR3.aa = as.character(df$CDR3.aa),
    Clones = suppressWarnings(as.numeric(as.character(df$Clones)))
  )
}) %>%
  bind_rows() %>%
  mutate(
    Sample_clean = sub("\\.clones_IGH$", "", Sample),
    Group = sub("_.*$", "", Sample_clean)
  ) %>%
  filter(Sample_clean %in% balanced_samples)

# QC: retain standard amino acids, both CDR3 anchors,
# and positive, finite MiXCR clone counts
all_clones <- all_clones %>%
  filter(
    !is.na(CDR3.aa),
    grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", CDR3.aa),
    grepl("^C.*[WF]$", CDR3.aa),
    !is.na(Clones),
    is.finite(Clones),
    Clones > 0
  )

# Check that valid clonotypes remain for all 12 samples
retained_samples <- unique(all_clones$Sample_clean)
samples_without_valid_clonotypes <- setdiff(
  balanced_samples,
  retained_samples
)

if (length(samples_without_valid_clonotypes) > 0) {
  stop(
    "No clonotypes passed the QC filters for: ",
    paste(samples_without_valid_clonotypes, collapse = ", ")
  )
}

# Identify public CDR3 amino-acid sequences within each group:
# present in at least 2 of the 3 samples in that group
public_table <- all_clones %>%
  group_by(Group, CDR3.aa) %>%
  summarise(
    n_samples = n_distinct(Sample_clean),
    total_abundance = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(n_samples >= 2) %>%
  arrange(Group, desc(n_samples), desc(total_abundance))

# Build a heatmap of public CDR3s across all 12 samples
public_cdr3s <- unique(public_table$CDR3.aa)

public_mat <- all_clones %>%
  filter(CDR3.aa %in% public_cdr3s) %>%
  group_by(CDR3.aa, Sample_clean) %>%
  summarise(
    Clones = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  complete(
    CDR3.aa,
    Sample_clean = balanced_samples,
    fill = list(Clones = 0)
  ) %>%
  pivot_wider(
    names_from = Sample_clean,
    values_from = Clones,
    values_fill = 0
  )

# Convert to a matrix and shorten sample labels
mat <- as.matrix(public_mat[, balanced_samples, drop = FALSE])
rownames(mat) <- public_mat$CDR3.aa

colnames(mat) <- sub(
  "^([A-Za-z]{3})_([0-9]+).*$",
  "\\1_\\2",
  colnames(mat)
)

# Draw the heatmap
pheatmap(
  mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = FALSE,
  angle_col = 45
)
###############################End of the above script
##
########Identify tissue-specific vs public clones
##Add tissue annotation
meta <- data.frame(
  Sample = names(imm_ds),
  Tissue = c(
    rep("HKC", 3),
    rep("HKI", 3),
    rep("SpC", 3),
    rep("SpI", 3)
  )
)

meta
#View(meta)
str(meta)
##Merge with public clones
public_annot <- public_table %>%
  left_join(all_clones, by = "CDR3.aa") %>%
  left_join(meta, by = "Sample")

#View(public_annot)

##Public clone enrichment by tissue
tissue_public <- public_annot %>%
  group_by(Tissue, CDR3.aa) %>%
  summarise(total = sum(Clones), .groups = "drop")
#view(tissue_public)

####
tissue_public %>%
  arrange(desc(total)) %>%
  head(100) %>%
  print(n = 100)

###
#table(tissue_public$Tissue)

###################New script that replaces 870-903 so that it
##it accommodates the above update
# Add tissue and condition annotations, joining public clonotypes
# to sample-level counts within the same group
public_annot <- public_table %>%
  inner_join(
    all_clones,
    by = c("Group", "CDR3.aa")
  ) %>%
  mutate(
    Tissue = if_else(grepl("^HK", Group), "HK", "Spleen"),
    Condition = if_else(grepl("I$", Group), "Infected", "Control")
  )

# Summarize abundance of public clonotypes in each
# tissue-condition group
tissue_public <- public_annot %>%
  group_by(Tissue, Condition, CDR3.aa) %>%
  summarise(
    total = sum(Clones, na.rm = TRUE),
    n_samples = n_distinct(Sample_clean),
    .groups = "drop"
  ) %>%
  arrange(Tissue, Condition, desc(total))

# Display the 100 most abundant group-public clonotypes
tissue_public %>%
  group_by(Tissue, Condition) %>%
  slice_max(total, n = 100, with_ties = FALSE) %>%
  ungroup() %>%
  print(n = 100)

# Classify each CDR3 according to the tissues in which it
# met the public-clonotype criterion
public_tissue_status <- public_table %>%
  mutate(
    Tissue = if_else(grepl("^HK", Group), "HK", "Spleen"),
    Condition = if_else(grepl("I$", Group), "Infected", "Control")
  ) %>%
  group_by(CDR3.aa) %>%
  summarise(
    public_groups = paste(
      sort(unique(as.character(Group))),
      collapse = "; "
    ),
    public_tissues = paste(
      sort(unique(Tissue)),
      collapse = "; "
    ),
    public_conditions = paste(
      sort(unique(Condition)),
      collapse = "; "
    ),
    public_status = case_when(
      any(Tissue == "HK") & any(Tissue == "Spleen") ~
        "Public in both tissues",
      any(Tissue == "HK") ~
        "Public in HK",
      any(Tissue == "Spleen") ~
        "Public in spleen"
    ),
    .groups = "drop"
  )

print(public_tissue_status)
##################end of the above script
##
############################################################
## Public/private clone analysis for IGH repertoire
## Samples: HKC, HKI, SpC, SpI
## Clone definition: identical CDR3.aa
## Relaxed public clone: CDR3.aa present in >= 2 samples within a group
############################################################
############################################################
## 1. Build metadata
############################################################

meta <- data.frame(
  Sample = names(imm_ds)
) %>%
  mutate(
    Sample_clean = gsub("\\.clones_IGH", "", Sample),
    Group = sub("_.*", "", Sample_clean),
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI"))
  )

meta
table(meta$Group)

############################################################
## 2. Rebuild all_clones with V/J-gene information
############################################################

all_clones <- bind_rows(
  lapply(names(imm_ds), function(s) {
    imm_ds[[s]] %>%
      select(
        CDR3.aa,
        CDR3.nt,
        Clones,
        Proportion,
        V.name,
        D.name,
        J.name
      ) %>%
      mutate(Sample = s)
  })
)

all_clones_clean <- all_clones %>%
  mutate(
    Sample_clean = gsub("\\.clones_IGH", "", Sample),
    Group = sub("_.*", "", Sample_clean),
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI")),
    CDR3_length = nchar(CDR3.aa)
  )

#View(all_clones_clean)

############################################################
## 3. Public clones per group: relaxed definition
## Public = same CDR3.aa present in at least 2 samples
############################################################

get_public_clones_relaxed <- function(group_name, min_samples = 2) {
  
  all_clones_clean %>%
    filter(Group == group_name) %>%
    group_by(CDR3.aa) %>%
    summarise(
      n_samples = n_distinct(Sample),
      total_clones = sum(Clones, na.rm = TRUE),
      mean_clones = mean(Clones, na.rm = TRUE),
      total_proportion = sum(Proportion, na.rm = TRUE),
      mean_proportion = mean(Proportion, na.rm = TRUE),
      CDR3_length = first(CDR3_length),
      .groups = "drop"
    ) %>%
    filter(n_samples >= min_samples) %>%
    mutate(Group = group_name)
}

HKC_public <- get_public_clones_relaxed("HKC", min_samples = 2)
HKI_public <- get_public_clones_relaxed("HKI", min_samples = 2)
SpC_public <- get_public_clones_relaxed("SpC", min_samples = 2)
SpI_public <- get_public_clones_relaxed("SpI", min_samples = 2)

public_by_group <- bind_rows(
  HKC_public,
  HKI_public,
  SpC_public,
  SpI_public
)

#View(public_by_group)

############################################################
## 4. Count public clones per group
############################################################

public_counts <- public_by_group %>%
  group_by(Group) %>%
  summarise(
    n_public_clones = n_distinct(CDR3.aa),
    .groups = "drop"
  )

public_counts

ggplot(public_counts, aes(x = Group, y = n_public_clones, fill = Group)) +
  geom_col(width = 0.7) +
  theme_bw(base_size = 14) +
  labs(
    title = "Relaxed Public Clones per Group",
    subtitle = "Public = CDR3.aa shared by at least 2 samples within group",
    x = "Group",
    y = "Number of public clones"
  )



############################################################
## 6. Annotate public clones with V/J genes
############################################################

public_annot <- public_by_group %>%
  left_join(
    all_clones_clean,
    by = c("CDR3.aa", "Group")
  )

#View(public_annot)

############################################################
## 7. V-gene usage among public clones
############################################################

public_v_usage <- public_annot %>%
  group_by(Group, V.name) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    total_proportion = sum(Proportion, na.rm = TRUE),
    n_public_CDR3 = n_distinct(CDR3.aa),
    n_samples = n_distinct(Sample),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

#View(public_v_usage)

top_public_v_usage <- public_v_usage %>%
  group_by(Group) %>%
  slice_max(total_clones, n = 15, with_ties = FALSE) %>%
  ungroup()

ggplot(top_public_v_usage,
       aes(x = reorder(V.name, total_clones),
           y = total_clones,
           fill = Group)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(
    title = "Top V-Gene Usage Among Public Clones",
    x = "V gene",
    y = "Total clone count"
  )

############################################################
## 8. J-gene usage among public clones
############################################################

public_j_usage <- public_annot %>%
  group_by(Group, J.name) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    total_proportion = sum(Proportion, na.rm = TRUE),
    n_public_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

#View(public_j_usage)

top_public_j_usage <- public_j_usage %>%
  group_by(Group) %>%
  slice_max(total_clones, n = 15, with_ties = FALSE) %>%
  ungroup()

ggplot(top_public_j_usage,
       aes(x = reorder(J.name, total_clones),
           y = total_clones,
           fill = Group)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(
    title = "Top J-Gene Usage Among Public Clones",
    x = "J gene",
    y = "Total clone count"
  )

############################################################
## 9. CDR3 length distribution of public clones
############################################################

public_lengths <- public_by_group %>%
  mutate(CDR3_length = nchar(CDR3.aa))

ggplot(public_lengths,
       aes(x = CDR3_length, fill = Group)) +
  geom_histogram(binwidth = 1, position = "dodge") +
  theme_bw(base_size = 14) +
  labs(
    title = "CDR3 Length Distribution of Public Clones",
    x = "CDR3 amino acid length",
    y = "Number of public clones"
  )

ggplot(public_lengths,
       aes(x = Group, y = CDR3_length, fill = Group)) +
  geom_boxplot(width = 0.6, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 2) +
  theme_bw(base_size = 14) +
  labs(
    title = "CDR3 Length of Public Clones",
    x = "Group",
    y = "CDR3 amino acid length"
  )


############################################################
## 11. Private clones
## Private = CDR3.aa present in only one sample overall
############################################################

clone_occurrence_all <- all_clones_clean %>%
  group_by(CDR3.aa) %>%
  summarise(
    n_samples_total = n_distinct(Sample),
    total_clones = sum(Clones, na.rm = TRUE),
    mean_clones = mean(Clones, na.rm = TRUE),
    .groups = "drop"
  )

private_clones <- clone_occurrence_all %>%
  filter(n_samples_total == 1)

public_overall_clones <- clone_occurrence_all %>%
  filter(n_samples_total >= 2)

nrow(private_clones)
nrow(public_overall_clones)

############################################################
## 12. Private clone counts per group
############################################################

private_annot <- all_clones_clean %>%
  semi_join(private_clones, by = "CDR3.aa")

private_counts <- private_annot %>%
  group_by(Group, Sample) %>%
  summarise(
    n_private_clones = n_distinct(CDR3.aa),
    total_private_abundance = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  )

#View(private_counts)

ggplot(private_counts,
       aes(x = Group, y = n_private_clones, fill = Group)) +
  geom_boxplot(width = 0.6, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 2) +
  theme_bw(base_size = 14) +
  labs(
    title = "Private Clone Counts per Group",
    x = "Group",
    y = "Number of private clones"
  )

####

############################################################
## 13. Public/private proportion per sample
############################################################

sample_public_private <- all_clones_clean %>%
  mutate(
    Clone_type = ifelse(CDR3.aa %in% private_clones$CDR3.aa,
                        "Private", "Shared/Public")
  ) %>%
  group_by(Group, Sample, Clone_type) %>%
  summarise(
    n_clones = n_distinct(CDR3.aa),
    total_abundance = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  )

#View(sample_public_private)

ggplot(sample_public_private,
       aes(x = Sample, y = n_clones, fill = Clone_type)) +
  geom_col() +
  facet_wrap(~ Group, scales = "free_x") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) +
  labs(
    title = "Private vs Shared/Public Clones per Sample",
    x = "Sample",
    y = "Number of clones"
  )

####
############################################################
## Percentage of private and public clonotypes per sample
############################################################

sample_public_private_pct <- all_clones_clean %>%
  filter(!is.na(CDR3.aa)) %>%
  mutate(
    Clone_type = ifelse(
      CDR3.aa %in% private_clones$CDR3.aa,
      "Private",
      "Shared/Public"
    )
  ) %>%
  group_by(Group, Sample, Clone_type) %>%
  summarise(
    n_clonotypes = n_distinct(CDR3.aa),
    .groups = "drop"
  ) %>%
  group_by(Group, Sample) %>%
  mutate(
    total_clonotypes = sum(n_clonotypes),
    percentage = 100 * n_clonotypes / total_clonotypes
  ) %>%
  ungroup()

# View the percentage table
print(sample_public_private_pct, n = Inf)

# Plot percentages for each sample
ggplot(
  sample_public_private_pct,
  aes(x = Sample, y = percentage, fill = Clone_type)
) +
  geom_col(color = "black", linewidth = 0.2) +
  facet_wrap(~Group, scales = "free_x") +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20),
    labels = function(x) paste0(x, "%"),
    expand = c(0, 0)
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  ) +
  labs(
    title = "Private and shared/public clonotypes per sample",
    x = "Sample",
    y = "Percentage of clonotypes",
    fill = "Clonotype category"
  )

##the above script with new sampe name and one row
###############################################################
sample_public_private_pct <- all_clones_clean %>%
  filter(!is.na(CDR3.aa)) %>%
  mutate(
    Sample_plot = sub(
      "^([A-Za-z]{3}_[0-9]+).*$",
      "\\1",
      as.character(Sample)
    ),
    Clone_type = ifelse(
      CDR3.aa %in% private_clones$CDR3.aa,
      "Private",
      "Shared/Public"
    )
  ) %>%
  group_by(Group, Sample, Sample_plot, Clone_type) %>%
  summarise(
    n_clonotypes = n_distinct(CDR3.aa),
    .groups = "drop"
  ) %>%
  group_by(Group, Sample, Sample_plot) %>%
  mutate(
    total_clonotypes = sum(n_clonotypes),
    percentage = 100 * n_clonotypes / total_clonotypes
  ) %>%
  ungroup()

print(sample_public_private_pct, n = Inf, width = Inf)

ggplot(
  sample_public_private_pct,
  aes(x = Sample_plot, y = percentage, fill = Clone_type)
) +
  geom_col(color = "black", linewidth = 0.2) +
  facet_wrap(~Group, scales = "free_x", nrow = 1) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20),
    labels = function(x) paste0(x, "%"),
    expand = c(0, 0)
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  ) +
  labs(
    #title = "Private and shared/public clonotypes per sample",
    title = "B",
    x = "Sample",
    y = "Percentage of clonotypes",
    fill = "Clonotype category"
  )


############################################################
## 16. Clones shared by infected groups but absent from controls
############################################################

infected_public <- union(HKI_public$CDR3.aa, SpI_public$CDR3.aa)
control_public  <- union(HKC_public$CDR3.aa, SpC_public$CDR3.aa)

infected_specific_public <- setdiff(infected_public, control_public)
control_specific_public  <- setdiff(control_public, infected_public)

length(infected_specific_public)
length(control_specific_public)

infected_specific_table <- public_annot %>%
  filter(CDR3.aa %in% infected_specific_public)

#View(infected_specific_table)

############################################################
## Figure: infected-specific vs control-specific public clones
############################################################
## 1. Define clone categories
infected_public <- union(HKI_public$CDR3.aa, SpI_public$CDR3.aa)
control_public  <- union(HKC_public$CDR3.aa, SpC_public$CDR3.aa)

infected_specific_public <- setdiff(infected_public, control_public)
control_specific_public  <- setdiff(control_public, infected_public)
shared_public            <- intersect(infected_public, control_public)

## 2. Summary table
public_specific_summary <- data.frame(
  Category = c(
    "Infected-specific public",
    "Control-specific public",
    "Shared public"
  ),
  N_clones = c(
    length(infected_specific_public),
    length(control_specific_public),
    length(shared_public)
  )
)

public_specific_summary

## 3. Bar plot
p_public_specific <- ggplot(
  public_specific_summary,
  aes(x = Category, y = N_clones, fill = Category)
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = N_clones),
    vjust = -0.4,
    size = 5
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1),
    legend.position = "none"
  ) +
  labs(
    title = "Condition-Specific Public Clones",
    #subtitle = "Public clones shared by ???2 samples within infected or control groups",
    x = "",
    y = "Number of public CDR3.aa clones"
  )

p_public_specific


############################################################
## 17. V-gene usage of infected-specific public clones
############################################################

infected_specific_v_usage <- infected_specific_table %>%
  group_by(Group, V.name) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))




############################################################
###########New script to replace from 972-1580 and compatible with 
##the updated rules
############################################################
## 1. Define the balanced sample set
############################################################

balanced_samples <- c(
  "HKC_3C3w", "HKC_4C3w", "HKC_5C3w",
  "HKI_1I3w", "HKI_4I3w", "HKI_5I3w",
  "SpC_1C3w", "SpC_3C3w", "SpC_5C3w",
  "SpI_1I3w", "SpI_2I3w", "SpI_5I3w"
)

sample_metadata <- data.frame(
  Sample = names(imm_ds),
  stringsAsFactors = FALSE
) %>%
  mutate(
    Sample_clean = sub("\\.clones_IGH$", "", Sample),
    Group = sub("_.*$", "", Sample_clean)
  ) %>%
  filter(Sample_clean %in% balanced_samples)

missing_samples <- setdiff(
  balanced_samples,
  sample_metadata$Sample_clean
)

if (length(missing_samples) > 0) {
  stop(
    "Missing required samples in imm_ds: ",
    paste(missing_samples, collapse = ", ")
  )
}

sample_check <- sample_metadata %>%
  distinct(Sample_clean, Group) %>%
  count(Group, name = "n_samples")

if (
  n_distinct(sample_metadata$Sample_clean) != 12 ||
  any(sample_check$n_samples != 3)
) {
  stop("Expected 12 balanced samples, with 3 samples in each group.")
}

############################################################
## 2. Define V- and J-family cleaning functions
############################################################

clean_v_family <- function(x) {
  x <- as.character(x)
  x <- sub("\\(.*\\)", "", x)                 # Remove parentheses/annotations
  x <- sub("\\*.*$", "", x)                   # Remove allele information
  x <- sub("S_?[0-9]+$", "", x, ignore.case = TRUE)
  x <- sub("-.*$", "", x)                     # Collapse gene to family
  x
}

clean_j_family <- function(x) {
  x <- as.character(x)
  x <- sub("\\(.*\\)", "", x)                 # Remove parentheses/annotations
  x <- sub("\\*.*$", "", x)                   # Remove allele information
  x <- sub("T_?[0-9]+(?=D?$)", "", x, perl = TRUE)
  x <- sub("-.*$", "", x)                     # Collapse gene to family
  x
}

# Examples:
# IGHV1DS3 -> IGHV1D
# IGHV1S1  -> IGHV1
# IGHJ1T2D -> IGHJ1D
# IGHJ2T5  -> IGHJ2

############################################################
## 3. Build one QC-filtered clonotype table
############################################################
## Assumes imm_ds contains productive MiXCR clonotypes.
## CDR3.aa must include the N-terminal C and terminal W/F anchors.

sample_names_to_use <- sample_metadata$Sample

all_clones_clean <- bind_rows(lapply(sample_names_to_use, function(samp) {
  df <- imm_ds[[samp]]
  
  required_columns <- c(
    "CDR3.aa", "CDR3.nt", "Clones", "Proportion",
    "V.name", "J.name"
  )
  
  missing_columns <- setdiff(required_columns, names(df))
  
  if (length(missing_columns) > 0) {
    stop(
      "Sample ", samp, " is missing columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }
  
  # Preserve D.name if available; it is not required for these analyses.
  if (!"D.name" %in% names(df)) {
    df$D.name <- NA_character_
  }
  
  df %>%
    select(
      CDR3.aa, CDR3.nt, Clones, Proportion,
      V.name, D.name, J.name
    ) %>%
    mutate(Sample = samp)
})) %>%
  mutate(
    Sample_clean = sub("\\.clones_IGH$", "", Sample),
    Group = sub("_.*$", "", Sample_clean),
    Tissue = if_else(grepl("^HK", Group), "HK", "Spleen"),
    Condition = if_else(grepl("I$", Group), "Infected", "Control"),
    
    CDR3.aa = as.character(CDR3.aa),
    Clones = suppressWarnings(as.numeric(as.character(Clones))),
    Proportion = suppressWarnings(as.numeric(as.character(Proportion))),
    CDR3_length = nchar(CDR3.aa),
    
    # Preserve raw V.name and J.name; add cleaned family-level columns.
    V_family = clean_v_family(V.name),
    J_family = clean_j_family(J.name)
  ) %>%
  filter(
    Sample_clean %in% balanced_samples,
    !is.na(CDR3.aa),
    grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", CDR3.aa),
    grepl("^C.*[WF]$", CDR3.aa),
    !is.na(Clones),
    is.finite(Clones),
    Clones > 0
  ) %>%
  mutate(
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI")),
    Tissue = factor(Tissue, levels = c("HK", "Spleen")),
    Condition = factor(Condition, levels = c("Control", "Infected"))
  )

# Confirm that QC retained clonotypes from all 12 samples.
retained_samples <- unique(all_clones_clean$Sample_clean)
samples_without_valid_clonotypes <- setdiff(
  balanced_samples,
  retained_samples
)

if (length(samples_without_valid_clonotypes) > 0) {
  stop(
    "No clonotypes passed QC for: ",
    paste(samples_without_valid_clonotypes, collapse = ", ")
  )
}

# Check the cleaned family names.
family_check <- all_clones_clean %>%
  distinct(V.name, V_family, J.name, J_family)

print(family_check, n = 20)

############################################################
## 4. Identify public CDR3 clonotypes within each group
############################################################
## Public = same CDR3.aa detected in at least 2 of 3 samples
## within the same group.

public_by_group <- all_clones_clean %>%
  group_by(Group, CDR3.aa) %>%
  summarise(
    n_samples = n_distinct(Sample_clean),
    total_clones = sum(Clones, na.rm = TRUE),
    mean_clones = mean(Clones, na.rm = TRUE),
    total_proportion = sum(Proportion, na.rm = TRUE),
    mean_proportion = mean(Proportion, na.rm = TRUE),
    CDR3_length = dplyr::first(CDR3_length),
    .groups = "drop"
  ) %>%
  filter(n_samples >= 2) %>%
  arrange(Group, desc(total_clones))

# Count public CDR3 clonotypes in each group.
public_counts <- public_by_group %>%
  group_by(Group) %>%
  summarise(
    n_public_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  )

print(public_counts)

ggplot(public_counts, aes(x = Group, y = n_public_CDR3, fill = Group)) +
  geom_col(width = 0.7) +
  theme_bw(base_size = 14) +
  labs(
    title = "Public CDR3 clonotypes per group",
    subtitle = "Public = detected in at least 2 of 3 samples within a group",
    x = "Group",
    y = "Number of public CDR3 clonotypes"
  )

############################################################
## 5. Annotate group-public clonotypes with sample-level data
############################################################
## Join by both Group and CDR3.aa to avoid matching a sequence
## to records from unrelated groups.

public_annot <- public_by_group %>%
  inner_join(
    all_clones_clean,
    by = c("Group", "CDR3.aa")
  )

############################################################
## 6. Top public CDR3 clonotypes by abundance
############################################################

top_public_clones <- public_by_group %>%
  group_by(Group) %>%
  slice_max(
    order_by = total_clones,
    n = 20,
    with_ties = FALSE
  ) %>%
  ungroup()

ggplot(
  top_public_clones,
  aes(
    x = reorder(CDR3.aa, total_clones),
    y = total_clones,
    fill = Group
  )
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~Group, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(
    title = "C",
    x = "CDR3 amino-acid sequence",
    y = "Total clone count"
  )

############################################################
## 7. V-family and J-family usage among public clonotypes
############################################################

public_v_family_usage <- public_annot %>%
  filter(!is.na(V_family), V_family != "") %>%
  group_by(Group, V_family) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    total_proportion = sum(Proportion, na.rm = TRUE),
    n_public_CDR3 = n_distinct(CDR3.aa),
    n_samples = n_distinct(Sample_clean),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

public_j_family_usage <- public_annot %>%
  filter(!is.na(J_family), J_family != "") %>%
  group_by(Group, J_family) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    total_proportion = sum(Proportion, na.rm = TRUE),
    n_public_CDR3 = n_distinct(CDR3.aa),
    n_samples = n_distinct(Sample_clean),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

top_public_v_families <- public_v_family_usage %>%
  group_by(Group) %>%
  slice_max(total_clones, n = 20, with_ties = FALSE) %>%
  ungroup()

ggplot(
  top_public_v_families,
  aes(x = reorder(V_family, total_clones), y = total_clones, fill = Group)
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~Group, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(
    #title = "Top 20 V Families Among Public Clonotypes A",
    title = "A",
    x = "V family",
    y = "Total clone count"
  )

top_public_j_families <- public_j_family_usage %>%
  group_by(Group) %>%
  slice_max(total_clones, n = 20, with_ties = FALSE) %>%
  ungroup()

ggplot(
  top_public_j_families,
  aes(x = reorder(J_family, total_clones), y = total_clones, fill = Group)
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~Group, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(
    #title = "J-families among Public Clonotypes",
    title = "B",
    x = "J family",
    y = "Total clone count"
  )

############################################################
## 8. Retain gene-level usage tables for possible future analyses
############################################################
## These use the original gene calls, including their original
## suffixes and allele-level naming.

public_v_gene_usage <- public_annot %>%
  filter(!is.na(V.name), V.name != "") %>%
  group_by(Group, V.name) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_public_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

public_j_gene_usage <- public_annot %>%
  filter(!is.na(J.name), J.name != "") %>%
  group_by(Group, J.name) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_public_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

############################################################
## 9. CDR3 length distribution of public clonotypes
############################################################
## Apply the 6-22 aa interval specifically to this length
## analysis; it is not used to filter the other analyses.

public_lengths <- public_by_group %>%
  filter(CDR3_length >= 6, CDR3_length <= 22)

ggplot(public_lengths, aes(x = CDR3_length, fill = Group)) +
  geom_histogram(binwidth = 1, position = "dodge") +
  theme_bw(base_size = 14) +
  labs(
    title = "CDR3 length distribution of public clonotypes",
    x = "CDR3 amino-acid length",
    y = "Number of public clonotypes"
  )

ggplot(public_lengths, aes(x = Group, y = CDR3_length, fill = Group)) +
  geom_boxplot(width = 0.6, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 2) +
  theme_bw(base_size = 14) +
  labs(
    title = "CDR3 length of public clonotypes",
    x = "Group",
    y = "CDR3 amino-acid length"
  )

############################################################
## 10. Public clonotype representation by tissue
############################################################

public_tissue_status <- public_by_group %>%
  mutate(
    Tissue = if_else(grepl("^HK", Group), "HK", "Spleen"),
    Condition = if_else(grepl("I$", Group), "Infected", "Control")
  ) %>%
  group_by(CDR3.aa) %>%
  summarise(
    public_in_HK = any(Tissue == "HK"),
    public_in_spleen = any(Tissue == "Spleen"),
    public_groups = paste(
      sort(unique(as.character(Group))),
      collapse = "; "
    ),
    tissue_status = case_when(
      public_in_HK & public_in_spleen ~ "Public in both tissues",
      public_in_HK ~ "Public in HK group(s) only",
      public_in_spleen ~ "Public in spleen group(s) only"
    ),
    .groups = "drop"
  )

print(public_tissue_status)

# Sample-level abundance of group-public clonotypes,
# summarized by tissue, condition, and CDR3.
tissue_public <- public_annot %>%
  mutate(
    Tissue = if_else(grepl("^HK", Group), "HK", "Spleen"),
    Condition = if_else(grepl("I$", Group), "Infected", "Control")
  ) %>%
  group_by(Tissue, Condition, CDR3.aa) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_samples = n_distinct(Sample_clean),
    .groups = "drop"
  ) %>%
  arrange(Tissue, Condition, desc(total_clones))

############################################################
## 11. Classify public clonotypes by condition
############################################################
## A condition-specific public CDR3 must be public in that
## condition and absent from all samples in the opposite condition.

control_public <- public_by_group %>%
  filter(Group %in% c("HKC", "SpC")) %>%
  pull(CDR3.aa) %>%
  unique()

infected_public <- public_by_group %>%
  filter(Group %in% c("HKI", "SpI")) %>%
  pull(CDR3.aa) %>%
  unique()

all_control_cdr3 <- all_clones_clean %>%
  filter(Condition == "Control") %>%
  pull(CDR3.aa) %>%
  unique()

all_infected_cdr3 <- all_clones_clean %>%
  filter(Condition == "Infected") %>%
  pull(CDR3.aa) %>%
  unique()

infected_specific_public <- setdiff(infected_public, all_control_cdr3)
control_specific_public <- setdiff(control_public, all_infected_cdr3)
shared_public <- intersect(control_public, infected_public)

# Public in one condition but detected, without meeting the public
# criterion, in the other condition.
infected_public_also_detected_in_control <- setdiff(
  setdiff(infected_public, shared_public),
  infected_specific_public
)

control_public_also_detected_in_infected <- setdiff(
  setdiff(control_public, shared_public),
  control_specific_public
)

public_category_summary <- data.frame(
  Category = c(
    "Infection-specific public; absent from controls",
    "Control-specific public; absent from infected fish",
    "Public in both conditions",
    "Infection-public; also detected in controls",
    "Control-public; also detected in infected fish"
  ),
  N_CDR3 = c(
    length(infected_specific_public),
    length(control_specific_public),
    length(shared_public),
    length(infected_public_also_detected_in_control),
    length(control_public_also_detected_in_infected)
  )
)

print(public_category_summary)

ggplot(
  public_category_summary,
  aes(x = reorder(Category, N_CDR3), y = N_CDR3, fill = Category)
) +
  geom_col(width = 0.7) +
  geom_text(aes(label = N_CDR3), hjust = -0.15) +
  coord_flip() +
  theme_bw(base_size = 13) +
  theme(legend.position = "none") +
  labs(
    title = "Public CDR3 clonotypes by condition",
    x = NULL,
    y = "Number of CDR3 clonotypes"
  )

####New
############################################################
## 11. Public CDR3 clonotypes by condition and tissue
## Inputs: public_by_group and all_clones_clean
############################################################

# public_by_group should contain CDR3s detected in at least
# two biological samples within each tissue-condition group.
public_keys <- public_by_group %>%
  filter(
    Group %in% c("HKC", "HKI", "SpC", "SpI"),
    !is.na(CDR3.aa),
    nzchar(CDR3.aa)
  ) %>%
  distinct(Group, CDR3.aa)

# Use all eligible repertoire observations to assess absence
# from the opposite condition, including single detections.
detected_by_condition <- all_clones_clean %>%
  filter(
    Condition %in% c("Control", "Infected"),
    !is.na(CDR3.aa),
    nzchar(CDR3.aa)
  ) %>%
  group_by(CDR3.aa) %>%
  summarise(
    detected_control = any(Condition == "Control"),
    detected_infected = any(Condition == "Infected"),
    .groups = "drop"
  )

category_levels <- c(
  "Infection-specific public",
  "Public in infected groups only;\nalso detected in controls",
  "Control-specific public",
  "Public in control groups only;\nalso detected in infected fish",
  "Shared-public within tissue",
  "Public in both conditions\nacross tissues only"
)

tissue_levels <- c("Head kidney only", "Spleen only", "Both tissues")

public_classified <- public_keys %>%
  group_by(CDR3.aa) %>%
  summarise(
    public_HKC = any(Group == "HKC"),
    public_HKI = any(Group == "HKI"),
    public_SpC = any(Group == "SpC"),
    public_SpI = any(Group == "SpI"),
    .groups = "drop"
  ) %>%
  left_join(detected_by_condition, by = "CDR3.aa") %>%
  mutate(
    public_control = public_HKC | public_SpC,
    public_infected = public_HKI | public_SpI,
    public_HK = public_HKC | public_HKI,
    public_spleen = public_SpC | public_SpI,
    shared_within_tissue =
      (public_HKC & public_HKI) | (public_SpC & public_SpI),
    
    Category = case_when(
      shared_within_tissue ~ category_levels[5],
      public_control & public_infected ~ category_levels[6],
      public_infected & !detected_control ~ category_levels[1],
      public_infected & detected_control ~ category_levels[2],
      public_control & !detected_infected ~ category_levels[3],
      public_control & detected_infected ~ category_levels[4]
    ),
    
    Tissue_share = case_when(
      public_HK & public_spleen ~ tissue_levels[3],
      public_HK ~ tissue_levels[1],
      public_spleen ~ tissue_levels[2]
    )
  )

# Each unique CDR3 contributes to exactly one segment.
# Missing assignments indicate inconsistent upstream tables.
stopifnot(
  !anyNA(public_classified$Category),
  !anyNA(public_classified$Tissue_share),
  !anyDuplicated(public_classified$CDR3.aa)
)

public_category_summary <- public_classified %>%
  count(Category, Tissue_share, name = "N_CDR3") %>%
  complete(
    Category = category_levels,
    Tissue_share = tissue_levels,
    fill = list(N_CDR3 = 0L)
  ) %>%
  group_by(Category) %>%
  mutate(
    Total_CDR3 = sum(N_CDR3),
    Within_category_pct = if_else(
      Total_CDR3 > 0,
      100 * N_CDR3 / Total_CDR3,
      NA_real_
    )
  ) %>%
  ungroup() %>%
  mutate(
    Category = factor(Category, levels = rev(category_levels)),
    Tissue_share = factor(Tissue_share, levels = tissue_levels)
  )

category_totals <- public_category_summary %>%
  distinct(Category, Total_CDR3)

stopifnot(sum(category_totals$Total_CDR3) == nrow(public_classified))

print(public_category_summary, n = Inf)

public_category_plot <- ggplot(
  public_category_summary,
  aes(x = N_CDR3, y = Category, fill = Tissue_share)
) +
  geom_col(width = 0.70, position = position_stack(reverse = TRUE)) +
  geom_text(
    data = category_totals,
    aes(x = Total_CDR3, y = Category, label = Total_CDR3),
    inherit.aes = FALSE,
    hjust = -0.25,
    size = 3.5
  ) +
  scale_fill_manual(
    values = c(
      "Head kidney only" = "#0072B2",
      "Spleen only" = "#E69F00",
      "Both tissues" = "#009E73"
    ),
    drop = FALSE
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "bottom",
    axis.title.y = element_blank()
  ) +
  labs(
    #title = "Distribution of public CDR3 clonotypes by infection status and tissue",
    title = "A",
    x = "Number of distinct CDR3 clonotypes",
    fill = "Tissue with public status"
  )

print(public_category_plot)

write.csv(
  public_category_summary,
  "Public_CDR3_by_condition_and_tissue.csv",
  row.names = FALSE
)

ggsave(
  "Public_CDR3_by_condition_and_tissue.tiff",
  plot = public_category_plot,
  width = 8.5,
  height = 4.6,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


############################################################
## 12. Private and shared clonotypes
############################################################
## Private = detected in exactly one sample across the balanced
## dataset. This is distinct from the public-within-group rule.

clone_occurrence_all <- all_clones_clean %>%
  group_by(CDR3.aa) %>%
  summarise(
    n_samples_total = n_distinct(Sample_clean),
    total_clones = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  )

private_clones <- clone_occurrence_all %>%
  filter(n_samples_total == 1)

# Identify public CDR3s within each group at the Group-CDR3 level.
group_public_keys <- public_by_group %>%
  select(Group, CDR3.aa) %>%
  distinct()

sample_clone_status <- all_clones_clean %>%
  left_join(clone_occurrence_all, by = "CDR3.aa") %>%
  left_join(
    group_public_keys %>% mutate(is_public_in_group = TRUE),
    by = c("Group", "CDR3.aa")
  ) %>%
  mutate(
    is_public_in_group = coalesce(is_public_in_group, FALSE),
    Clone_type = case_when(
      is_public_in_group ~ "Public within group",
      n_samples_total == 1 ~ "Private to one sample",
      TRUE ~ "Shared across samples; not public within group"
    )
  )

sample_public_private <- sample_clone_status %>%
  group_by(Group, Sample_clean, Clone_type) %>%
  summarise(
    n_CDR3 = n_distinct(CDR3.aa),
    total_abundance = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Sample_plot = sub(
      "^([A-Za-z]{3})_([0-9]+).*$",
      "\\1_\\2",
      Sample_clean
    )
  )

ggplot(
  sample_public_private,
  aes(x = Sample_plot, y = n_CDR3, fill = Clone_type)
) +
  geom_col() +
  facet_wrap(~Group, scales = "free_x") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Public, shared, and private CDR3 clonotypes per sample",
    x = "Sample",
    y = "Number of CDR3 clonotypes",
    fill = "Clonotype category"
  )

### the above figure but in percentage and in one row
############################################################
## Public, shared, and private CDR3 percentages per sample
############################################################

# Identify public CDR3 sequences within each group
group_public_keys <- public_by_group %>%
  select(Group, CDR3.aa) %>%
  distinct()

# Classify each CDR3 sequence in each sample
sample_clone_status <- all_clones_clean %>%
  left_join(clone_occurrence_all, by = "CDR3.aa") %>%
  left_join(
    group_public_keys %>% mutate(is_public_in_group = TRUE),
    by = c("Group", "CDR3.aa")
  ) %>%
  mutate(
    is_public_in_group = coalesce(is_public_in_group, FALSE),
    Clone_type = case_when(
      is_public_in_group ~ "Public within group",
      n_samples_total == 1 ~ "Private to one sample",
      TRUE ~ "Shared across samples; not public within group"
    )
  ) %>%
  # Keep one record per CDR3 sequence per sample
  distinct(Group, Sample_clean, CDR3.aa, .keep_all = TRUE)

# Count CDR3 sequences in each category and calculate sample-level percentages
sample_public_private_pct <- sample_clone_status %>%
  group_by(Group, Sample_clean, Clone_type) %>%
  summarise(
    n_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  ) %>%
  group_by(Group, Sample_clean) %>%
  mutate(
    total_CDR3 = sum(n_CDR3),
    percentage = 100 * n_CDR3 / total_CDR3
  ) %>%
  ungroup() %>%
  mutate(
    Sample_plot = sub(
      "^([A-Za-z]{3})_([0-9]+).*$",
      "\\1_\\2",
      Sample_clean
    ),
    Clone_type = factor(
      Clone_type,
      levels = c(
        "Public within group",
        "Shared across samples; not public within group",
        "Private to one sample"
      )
    )
  )

# Print the complete table
print(sample_public_private_pct, n = Inf)

# Plot percentages, with all group panels in one row
ggplot(
  sample_public_private_pct,
  aes(x = Sample_plot, y = percentage, fill = Clone_type)
) +
  geom_col() +
  facet_wrap(~Group, scales = "free_x", nrow = 1) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20),
    labels = function(x) paste0(x, "%"),
    expand = c(0, 0)
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  ) +
  labs(
    #title = "Public, shared, and private CDR3 clonotypes per sample",
    title = "B",
    x = "Sample",
    y = "Percentage of CDR3 clonotypes",
    fill = "Clonotype category"
  )

####
############################################################
## 13. Clonotype category percentages by tissue???condition group
## Run after Section 12
############################################################
group_levels <- c("HKC", "HKI", "SpC", "SpI")

category_levels <- c(
  "Public within group",
  "Shared across samples; not public within group",
  "Private to one sample"
)

sample_cdr3 <- sample_clone_status %>%
  ungroup() %>%
  select(Group, Sample_clean, CDR3.aa, Clone_type) %>%
  filter(
    Group %in% group_levels,
    !is.na(Sample_clean), nzchar(Sample_clean),
    !is.na(CDR3.aa), nzchar(CDR3.aa)
  ) %>%
  distinct()

# 1. Count distinct CDR3s per sample, then average percentages
#    across biological replicates within each group.
sample_category_pct <- sample_cdr3 %>%
  count(Group, Sample_clean, Clone_type, name = "n_CDR3") %>%
  complete(
    nesting(Group, Sample_clean),
    Clone_type = category_levels,
    fill = list(n_CDR3 = 0L)
  ) %>%
  group_by(Group, Sample_clean) %>%
  mutate(
    sample_total_CDR3 = sum(n_CDR3),
    sample_pct = 100 * n_CDR3 / sample_total_CDR3
  ) %>%
  ungroup()

group_sample_summary <- sample_category_pct %>%
  group_by(Group, Clone_type) %>%
  summarise(
    n_samples = n(),
    mean_sample_pct = mean(sample_pct),
    sd_sample_pct = sd(sample_pct),
    .groups = "drop"
  )

# 2. Pool the samples within each group and count each CDR3 once.
group_pooled_summary <- sample_cdr3 %>%
  distinct(Group, CDR3.aa, Clone_type) %>%
  count(Group, Clone_type, name = "pooled_n_CDR3") %>%
  complete(
    Group,
    Clone_type = category_levels,
    fill = list(pooled_n_CDR3 = 0L)
  ) %>%
  group_by(Group) %>%
  mutate(
    pooled_total_CDR3 = sum(pooled_n_CDR3),
    pooled_pct = 100 * pooled_n_CDR3 / pooled_total_CDR3
  ) %>%
  ungroup()

# 3. Combine the two summaries in one table.
group_category_summary <- group_sample_summary %>%
  left_join(group_pooled_summary, by = c("Group", "Clone_type")) %>%
  mutate(
    Group = factor(Group, levels = group_levels),
    Clone_type = factor(Clone_type, levels = category_levels)
  ) %>%
  arrange(Group, Clone_type)

print(group_category_summary, n = Inf)

write.csv(
  group_category_summary,
  "CDR3_category_percentages_by_group.csv",
  row.names = FALSE
)

# 4. Plot the mean per-sample percentages.
group_category_plot <- ggplot(
  group_category_summary,
  aes(x = Group, y = mean_sample_pct, fill = Clone_type)
) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +
  scale_y_continuous(
    breaks = seq(0, 100, by = 20),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_fill_discrete(
    labels = c(
      "Public within group",
      "Shared across samples, below group-public threshold",
      "Private to one sample"
    ),
    drop = FALSE
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom") +
  labs(
    title = "CDR3 clonotype composition by tissue and infection status",
    x = "Tissue???condition group",
    y = "Mean percentage of distinct CDR3 clonotypes per sample",
    fill = NULL
  )

print(group_category_plot)

ggsave(
  "CDR3_category_percentages_by_group.tiff",
  plot = group_category_plot,
  width = 7.2,
  height = 4.6,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

###########save the table
percentage_table <- group_category_summary %>%
  transmute(
    Group,
    n_samples,
    Category = recode(
      as.character(Clone_type),
      "Public within group" = "Public_pct",
      "Shared across samples; not public within group" = "Shared_pct",
      "Private to one sample" = "Private_pct"
    ),
    Percentage = round(mean_sample_pct, 2)
  ) %>%
  pivot_wider(
    names_from = Category,
    values_from = Percentage
  ) %>%
  select(Group, n_samples, Public_pct, Shared_pct, Private_pct) %>%
  arrange(Group)

write.csv(
  percentage_table,
  file = "CDR3_mean_percentages_by_group.csv",
  row.names = FALSE
)

print(percentage_table)

################New
sample_percentage_table <- sample_clone_status %>%
  ungroup() %>%
  filter(!is.na(CDR3.aa), nzchar(CDR3.aa)) %>%
  distinct(Group, Sample_clean, CDR3.aa, Clone_type) %>%
  mutate(
    Category = recode(
      as.character(Clone_type),
      "Public within group" = "Public_pct",
      "Shared across samples; not public within group" = "Shared_pct",
      "Private to one sample" = "Private_pct"
    )
  ) %>%
  count(Group, Sample_clean, Category, name = "n_CDR3") %>%
  complete(
    nesting(Group, Sample_clean),
    Category = c("Public_pct", "Shared_pct", "Private_pct"),
    fill = list(n_CDR3 = 0L)
  ) %>%
  group_by(Group, Sample_clean) %>%
  mutate(
    Total_CDR3 = sum(n_CDR3),
    Percentage = round(100 * n_CDR3 / Total_CDR3, 2)
  ) %>%
  ungroup() %>%
  select(Group, Sample_clean, Total_CDR3, Category, Percentage) %>%
  pivot_wider(names_from = Category, values_from = Percentage) %>%
  select(Group, Sample_clean, Total_CDR3, Public_pct, Shared_pct, Private_pct) %>%
  arrange(match(Group, c("HKC", "HKI", "SpC", "SpI")), Sample_clean)

print(sample_percentage_table, n = Inf)

write.csv(
  sample_percentage_table,
  "CDR3_category_percentages_per_sample.csv",
  row.names = FALSE
)




############################################################
## 13. Family usage among infection-specific public clonotypes
############################################################

infected_specific_table <- all_clones_clean %>%
  filter(
    Condition == "Infected",
    CDR3.aa %in% infected_specific_public
  )

infected_specific_v_family_usage <- infected_specific_table %>%
  filter(!is.na(V_family), V_family != "") %>%
  group_by(Group, V_family) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

ggplot(
  infected_specific_v_family_usage,
  aes(x = reorder(V_family, total_clones), y = total_clones, fill = Group)
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~Group, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(
    title = "V Family Usage of Infected-Specific Public Clones",
    title = "C",
    x = "V family",
    y = "Total clone count"
  )

infected_specific_j_family_usage <- infected_specific_table %>%
  filter(!is.na(J_family), J_family != "") %>%
  group_by(Group, J_family) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

ggplot(
  infected_specific_j_family_usage,
  aes(x = reorder(J_family, total_clones), y = total_clones, fill = Group)
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~Group, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(
    title = "D",
    x = "J family",
    y = "Total clone count"
  )

#############################################
## END of the above script
############################################################

#####################New Script after collapse to family names
############################################################
## IGH PUBLIC/PRIVATE CLONE + V/J FAMILY USAGE ANALYSIS
## Clone definition: unique CDR3.aa
## Relaxed public clone: CDR3.aa shared by >=2 samples in group
############################################################


############################################################
## 1. Metadata
############################################################

meta <- data.frame(Sample = names(imm_ds)) %>%
  mutate(
    Sample_clean = gsub("\\.clones_IGH", "", Sample),
    Group = sub("_.*", "", Sample_clean),
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI"))
  )

table(meta$Group)

############################################################
## 2. Build clone table with V/J information
############################################################

all_clones <- bind_rows(
  lapply(names(imm_ds), function(s) {
    imm_ds[[s]] %>%
      select(
        CDR3.aa,
        CDR3.nt,
        Clones,
        Proportion,
        V.name,
        D.name,
        J.name
      ) %>%
      mutate(Sample = s)
  })
)

############################################################
## 3. Clean names and remove allele-level information
############################################################
all_clones_clean <- all_clones %>%
  mutate(
    Sample_clean = gsub("\\.clones_IGH$", "", Sample),
    Group = sub("_.*", "", Sample_clean),
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI")),
    CDR3_length = nchar(CDR3.aa),
    
    # Remove allele designations
    V_gene_no_allele = sub("\\*.*$", "", V.name),
    J_gene_no_allele = sub("\\*.*$", "", J.name),
    
    # Collapse V genes to families, preserving D
    V_family = sub(
      "_?S_?[0-9]+$",
      "",
      sub("-.*$", "", V_gene_no_allele)
    ),
    
    # Collapse J genes to families, preserving a final D
    J_family = sub(
      "-.*$",
      "",
      sub("_?T_?[0-9]+(?=D?$)", "", J_gene_no_allele, perl = TRUE)
    )
  )

#View(all_clones_clean)

############################################################
## 4. Relaxed public clones per group
############################################################

get_public_clones_relaxed <- function(group_name, min_samples = 2) {
  
  all_clones_clean %>%
    filter(Group == group_name) %>%
    group_by(CDR3.aa) %>%
    summarise(
      n_samples = n_distinct(Sample),
      total_clones = sum(Clones, na.rm = TRUE),
      mean_clones = mean(Clones, na.rm = TRUE),
      total_proportion = sum(Proportion, na.rm = TRUE),
      mean_proportion = mean(Proportion, na.rm = TRUE),
      CDR3_length = first(CDR3_length),
      .groups = "drop"
    ) %>%
    filter(n_samples >= min_samples) %>%
    mutate(Group = group_name)
}

HKC_public <- get_public_clones_relaxed("HKC")
HKI_public <- get_public_clones_relaxed("HKI")
SpC_public <- get_public_clones_relaxed("SpC")
SpI_public <- get_public_clones_relaxed("SpI")

public_by_group <- bind_rows(
  HKC_public,
  HKI_public,
  SpC_public,
  SpI_public
)

#View(public_by_group)

############################################################
## 5. Public clone count per group
############################################################

public_counts <- public_by_group %>%
  group_by(Group) %>%
  summarise(
    n_public_clones = n_distinct(CDR3.aa),
    .groups = "drop"
  )

ggplot(public_counts, aes(Group, n_public_clones, fill = Group)) +
  geom_col(width = 0.7) +
  theme_bw(base_size = 14) +
  labs(
    title = "Relaxed Public Clones per Group",
    subtitle = "Public = CDR3.aa shared by at least 2 samples",
    x = "Group",
    y = "Number of public clones"
  )

############################################################
## 6. Annotate public clones with gene/family information
############################################################

public_annot <- public_by_group %>%
  left_join(
    all_clones_clean,
    by = c("CDR3.aa", "Group")
  )

#View(public_annot)

############################################################
## 7. V-family usage among public clones
############################################################

public_v_family <- public_annot %>%
  group_by(Group, V_family) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    total_proportion = sum(Proportion, na.rm = TRUE),
    n_public_CDR3 = n_distinct(CDR3.aa),
    n_samples = n_distinct(Sample),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

top15_public_v_family <- public_v_family %>%
  group_by(Group) %>%
  slice_max(total_clones, n = 20, with_ties = FALSE) %>%
  ungroup()

ggplot(top15_public_v_family,
       aes(x = reorder(V_family, total_clones),
           y = total_clones,
           fill = Group)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  theme_bw(base_size = 10) +
  labs(
    title = "Top 20 V Families Among Public Clones",
    x = "V family",
    y = "Total clone count"
  )

############################################################
## 8. J-family usage among public clones
############################################################

public_j_family <- public_annot %>%
  group_by(Group, J_family) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    total_proportion = sum(Proportion, na.rm = TRUE),
    n_public_CDR3 = n_distinct(CDR3.aa),
    n_samples = n_distinct(Sample),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

top15_public_j_family <- public_j_family %>%
  group_by(Group) %>%
  slice_max(total_clones, n = 20, with_ties = FALSE) %>%
  ungroup()

ggplot(top15_public_j_family,
       aes(x = reorder(J_family, total_clones),
           y = total_clones,
           fill = Group)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  theme_bw(base_size = 12) +
  labs(
    title = "J Families Among Public Clones",
    x = "J family",
    y = "Total clone count"
  )

############################################################
## 9. Overall V-family usage across all clones
############################################################

overall_v_family <- all_clones_clean %>%
  group_by(Group, V_family) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    total_proportion = sum(Proportion, na.rm = TRUE),
    n_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  )

top15_overall_v_family <- overall_v_family %>%
  group_by(Group) %>%
  slice_max(total_clones, n = 20, with_ties = FALSE) %>%
  ungroup()

ggplot(top15_overall_v_family,
       aes(x = reorder(V_family, total_clones),
           y = total_clones,
           fill = Group)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  theme_bw(base_size = 10) +
  labs(
    #title = "Top 20 V Families Among All Clones",
    title = "C",
    x = "V family",
    y = "Total clone count"
  )

############################################################
## 10. Overall J-family usage across all clones
############################################################

overall_j_family <- all_clones_clean %>%
  group_by(Group, J_family) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    total_proportion = sum(Proportion, na.rm = TRUE),
    n_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  )

top15_overall_j_family <- overall_j_family %>%
  group_by(Group) %>%
  slice_max(total_clones, n = 20, with_ties = FALSE) %>%
  ungroup()

ggplot(top15_overall_j_family,
       aes(x = reorder(J_family, total_clones),
           y = total_clones,
           fill = Group)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  theme_bw(base_size = 12) +
  labs(
    title = "D",
    #title = "J Families Among All Clones",
    x = "J family",
    y = "Total clone count"
  )

############################################################
## 11. V-family heatmap for public clones
############################################################

v_family_heatmap_df <- public_v_family %>%
  select(Group, V_family, total_clones) %>%
  pivot_wider(
    names_from = Group,
    values_from = total_clones,
    values_fill = 0
  )

v_family_mat <- v_family_heatmap_df %>%
  column_to_rownames("V_family") %>%
  as.matrix()

pheatmap(
  log10(v_family_mat + 1),
  main = "A",
  #main = "Public Clone V-Family Usage",
  fontsize_row = 8,
  fontsize_col = 10
)

############################################################
## 12. J-family heatmap for public clones
############################################################

j_family_heatmap_df <- public_j_family %>%
  select(Group, J_family, total_clones) %>%
  pivot_wider(
    names_from = Group,
    values_from = total_clones,
    values_fill = 0
  )

j_family_mat <- j_family_heatmap_df %>%
  column_to_rownames("J_family") %>%
  as.matrix()

pheatmap(
  log10(j_family_mat + 1),
  #main = "Public Clone J-Family Usage",
  main = "B",
  fontsize_row = 8,
  fontsize_col = 10
)

############################################################
## 13. Public clone CDR3 length
############################################################

public_lengths <- public_by_group %>%
  mutate(CDR3_length = nchar(CDR3.aa))

ggplot(public_lengths,
       aes(x = CDR3_length, fill = Group)) +
  geom_histogram(binwidth = 1, position = "dodge") +
  theme_bw(base_size = 14) +
  labs(
    title = "CDR3 Length Distribution of Public Clones",
    x = "CDR3 amino acid length",
    y = "Number of public clones"
  )

ggplot(public_lengths,
       aes(x = Group, y = CDR3_length, fill = Group)) +
  geom_boxplot(width = 0.6, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 2) +
  theme_bw(base_size = 14) +
  labs(
    title = "CDR3 Length of Public Clones",
    x = "Group",
    y = "CDR3 amino acid length"
  )

############################################################
## 14. Shared and group-specific public clones
############################################################

HK_shared_public <- intersect(HKC_public$CDR3.aa, HKI_public$CDR3.aa)
Sp_shared_public <- intersect(SpC_public$CDR3.aa, SpI_public$CDR3.aa)

HKC_specific_public <- setdiff(HKC_public$CDR3.aa, HKI_public$CDR3.aa)
HKI_specific_public <- setdiff(HKI_public$CDR3.aa, HKC_public$CDR3.aa)

SpC_specific_public <- setdiff(SpC_public$CDR3.aa, SpI_public$CDR3.aa)
SpI_specific_public <- setdiff(SpI_public$CDR3.aa, SpC_public$CDR3.aa)

infected_public <- union(HKI_public$CDR3.aa, SpI_public$CDR3.aa)
control_public  <- union(HKC_public$CDR3.aa, SpC_public$CDR3.aa)

infected_specific_public <- setdiff(infected_public, control_public)
control_specific_public  <- setdiff(control_public, infected_public)

public_category_summary <- data.frame(
  Category = c(
    "HKC public",
    "HKI public",
    "SpC public",
    "SpI public",
    "HKC-HKI shared",
    "SpC-SpI shared",
    "HKC-specific",
    "HKI-specific",
    "SpC-specific",
    "SpI-specific",
    "Infected-specific public",
    "Control-specific public"
  ),
  N_clones = c(
    n_distinct(HKC_public$CDR3.aa),
    n_distinct(HKI_public$CDR3.aa),
    n_distinct(SpC_public$CDR3.aa),
    n_distinct(SpI_public$CDR3.aa),
    length(HK_shared_public),
    length(Sp_shared_public),
    length(HKC_specific_public),
    length(HKI_specific_public),
    length(SpC_specific_public),
    length(SpI_specific_public),
    length(infected_specific_public),
    length(control_specific_public)
  )
)

##Color new
############################################################
## Plot public clonotype categories with a complete border
############################################################
public_category_summary <- public_category_summary %>%
  mutate(
    Category = as.character(Category),
    
    ## Classify categories for consistent colouring
    Type = case_when(
      Category %in% c(
        "HKC public",
        "SpC public"
      ) ~ "Control",
      
      Category %in% c(
        "HKI public",
        "SpI public"
      ) ~ "Infected",
      
      Category %in% c(
        "HKC-specific",
        "SpC-specific",
        "Control-specific public"
      ) ~ "Control-specific",
      
      Category %in% c(
        "HKI-specific",
        "SpI-specific",
        "Infected-specific public"
      ) ~ "Infected-specific",
      
      Category %in% c(
        "HKC-HKI shared",
        "SpC-SpI shared"
      ) ~ "Shared",
      
      TRUE ~ "Unclassified"
    ),
    
    ## Factor levels are displayed from bottom to top
    ## after coord_flip()
    Category = factor(
      Category,
      levels = rev(c(
        "Infected-specific public",
        "Control-specific public",
        "SpI public",
        "SpI-specific",
        "SpC public",
        "SpC-specific",
        "HKI public",
        "HKI-specific",
        "HKC public",
        "HKC-specific",
        "SpC-SpI shared",
        "HKC-HKI shared"
      ))
    ),
    
    Type = factor(
      Type,
      levels = c(
        "Control",
        "Control-specific",
        "Infected",
        "Infected-specific",
        "Shared",
        "Unclassified"
      )
    )
  )

## Check category names, counts, and classifications
print(
  public_category_summary %>%
    dplyr::select(Category, N_clones, Type)
)

## Stop if a category name did not match the defined factor levels
if (any(is.na(public_category_summary$Category))) {
  stop(
    "One or more Category names do not match the specified factor levels. ",
    "Check unique(public_category_summary$Category) before factor conversion."
  )
}

############################################################
## Generate figure
############################################################

public_category_plot <- ggplot(
  public_category_summary,
  aes(
    x = Category,
    y = N_clones,
    fill = Type
  )
) +
  geom_col(
    width = 0.85,
    colour = NA
  ) +
  
  ## Add exact values beside bars
  geom_text(
    aes(label = N_clones),
    hjust = -0.15,
    size = 3.8,
    colour = "black"
  ) +
  
  coord_flip(clip = "off") +
  
  scale_fill_manual(
    values = c(
      "Control"           = "#2C6DB2", # dark blue
      "Control-specific"  = "#85B8E3", # light blue
      "Infected"          = "#C43C39", # dark red
      "Infected-specific" = "#F28E85", # light red
      "Shared"            = "#8064A2" # purple
      
    ),
    drop = FALSE
  ) +
  
  ## Leave room for values at the ends of bars
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.14))
  ) +
  
  labs(
    #title = "Shared and Group-Specific Public Clonotypes",
    title = "A",
    x = NULL,
    y = "Number of public clonotypes",
    fill = "Clonotype Category"
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    plot.title = element_text(
      size = 12,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 8)
    ),
    
    axis.text.y = element_text(
      colour = "black",
      size = 11
    ),
    
    axis.text.x = element_text(
      colour = "black",
      size = 11
    ),
    
    axis.title.x = element_text(
      face = "bold",
      margin = margin(t = 8)
    ),
    
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    
    ## Box around the plotting panel
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    ),
    
    plot.margin = margin(
      t = 12,
      r = 12,
      b = 12,
      l = 12
    )
  )

public_category_plot

#end of color


############################################################
## 15. V/J family usage in infected-specific public clones
############################################################

infected_specific_table <- public_annot %>%
  filter(CDR3.aa %in% infected_specific_public)

infected_specific_v_family <- infected_specific_table %>%
  group_by(Group, V_family) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

infected_specific_j_family <- infected_specific_table %>%
  group_by(Group, J_family) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

ggplot(infected_specific_v_family,
       aes(x = reorder(V_family, total_clones),
           y = total_clones,
           fill = Group)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  theme_bw(base_size = 12) +
  labs(
    #title = "V-Family Usage of Infected-Specific Public Clones",
    title = "C",
    x = "V family",
    y = "Total clone count"
  )

ggplot(infected_specific_j_family,
       aes(x = reorder(J_family, total_clones),
           y = total_clones,
           fill = Group)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  theme_bw(base_size = 12) +
  labs(
    #title = "J-Family Usage of Infected-specific Public Clones",
    title = "D",
    x = "J family",
    y = "Total clone count"
  )

############################################################
## 16. Private clones
## Private = CDR3.aa present in only one sample overall
############################################################

clone_occurrence_all <- all_clones_clean %>%
  group_by(CDR3.aa) %>%
  summarise(
    n_samples_total = n_distinct(Sample),
    total_clones = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  )

private_clones <- clone_occurrence_all %>%
  filter(n_samples_total == 1)

private_annot <- all_clones_clean %>%
  semi_join(private_clones, by = "CDR3.aa")

private_counts <- private_annot %>%
  group_by(Group, Sample) %>%
  summarise(
    n_private_clones = n_distinct(CDR3.aa),
    total_private_abundance = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(private_counts,
       aes(x = Group, y = n_private_clones, fill = Group)) +
  geom_boxplot(width = 0.6, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 2) +
  theme_bw(base_size = 14) +
  labs(
    title = "Private Clone Counts per Group",
    x = "Group",
    y = "Number of private clones"
  )

############################################################
## 17. Public/private summary per sample
############################################################

sample_public_private <- all_clones_clean %>%
  mutate(
    Clone_type = ifelse(
      CDR3.aa %in% private_clones$CDR3.aa,
      "Private",
      "Shared/Public"
    )
  ) %>%
  group_by(Group, Sample, Clone_type) %>%
  summarise(
    n_clones = n_distinct(CDR3.aa),
    total_abundance = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(sample_public_private,
       aes(x = Sample, y = n_clones, fill = Clone_type)) +
  geom_col() +
  facet_wrap(~ Group, scales = "free_x") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) +
  labs(
    title = "Private vs Shared/Public Clones per Sample",
    x = "Sample",
    y = "Number of clones"
  )

################New script replacing 2193-3917 and compatible with the
##new rules and updates

expected_groups <- c("HKC", "HKI", "SpC", "SpI")

# Confirm that the QC-filtered objects from the previous script exist
required_objects <- c("all_clones_clean", "public_by_group", "public_annot")

missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]

if (length(missing_objects) > 0) {
  stop(
    "Run the previous QC script first. Missing objects: ",
    paste(missing_objects, collapse = ", ")
  )
}

required_columns <- c(
  "Sample_clean", "Group", "Clones", "Proportion",
  "V.name", "J.name", "V_family", "J_family"
)

missing_columns <- setdiff(required_columns, names(all_clones_clean))

if (length(missing_columns) > 0) {
  stop(
    "`all_clones_clean` is missing columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# Confirm that the suffixes have been removed from the family columns
unremoved_v_suffix <- grepl(
  "S_?[0-9]+$",
  all_clones_clean$V_family,
  ignore.case = TRUE
)

unremoved_j_suffix <- grepl(
  "T_?[0-9]+D?$",
  all_clones_clean$J_family,
  ignore.case = TRUE
)

if (any(unremoved_v_suffix, na.rm = TRUE)) {
  stop("A V_family still contains a trailing S-number suffix.")
}

if (any(unremoved_j_suffix, na.rm = TRUE)) {
  stop("A J_family still contains a trailing T-number suffix.")
}

# One row per biological sample and group
sample_groups <- all_clones_clean %>%
  distinct(Sample_clean, Group) %>%
  mutate(Group = as.character(Group))

# Ensure every family summary includes zeroes for families not observed
# in a particular sample. This permits fair group-level averages.
summarise_family_per_sample <- function(data, family_column, sample_groups) {
  
  valid_data <- data %>%
    filter(
      !is.na(.data[[family_column]]),
      .data[[family_column]] != "",
      !is.na(Clones),
      is.finite(Clones),
      !is.na(Proportion)
    ) %>%
    transmute(
      Sample_clean,
      Group = as.character(Group),
      Family = .data[[family_column]],
      Clones,
      Proportion
    )
  
  observed <- valid_data %>%
    group_by(Sample_clean, Group, Family) %>%
    summarise(
      total_clones = sum(Clones, na.rm = TRUE),
      repertoire_proportion = sum(Proportion, na.rm = TRUE),
      .groups = "drop"
    )
  
  family_universe <- sort(unique(valid_data$Family))
  
  if (length(family_universe) == 0) {
    stop("No valid family names were found in `", family_column, "`.")
  }
  
  tidyr::crossing(
    sample_groups,
    Family = family_universe
  ) %>%
    left_join(
      observed,
      by = c("Sample_clean", "Group", "Family")
    ) %>%
    mutate(
      total_clones = replace_na(total_clones, 0),
      repertoire_proportion = replace_na(repertoire_proportion, 0)
    )
}

# Summarise the three biological samples within each group
summarise_family_by_group <- function(sample_data) {
  sample_data %>%
    group_by(Group, Family) %>%
    summarise(
      mean_sample_clones = mean(total_clones),
      mean_sample_proportion = mean(repertoire_proportion),
      prevalence = mean(total_clones > 0),
      .groups = "drop"
    )
}

############################################################
## A. Overall V- and J-family usage across all QC-passing clonotypes
############################################################

overall_v_sample <- summarise_family_per_sample(
  all_clones_clean,
  "V_family",
  sample_groups
)

overall_j_sample <- summarise_family_per_sample(
  all_clones_clean,
  "J_family",
  sample_groups
)

overall_v_family <- summarise_family_by_group(overall_v_sample)
overall_j_family <- summarise_family_by_group(overall_j_sample)

# Select the 20 most abundant V families per group by mean sample proportion
top20_overall_v <- overall_v_family %>%
  group_by(Group) %>%
  slice_max(
    order_by = mean_sample_proportion,
    n = 20,
    with_ties = FALSE
  ) %>%
  ungroup()

ggplot(
  top20_overall_v,
  aes(
    x = reorder(Family, mean_sample_proportion),
    y = 100 * mean_sample_proportion,
    fill = Group
  )
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~Group, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(
    #title = "Top V-family usage across all clonotypes",
    title = "C",
    x = "V family",
    y = "Mean proportion across samples (%)"
  )

########################################################
####The above figure in heat map
# Select the top 20 V families within each group
top20_overall_v <- overall_v_family %>%
  group_by(Group) %>%
  slice_max(
    order_by = mean_sample_proportion,
    n = 20,
    with_ties = FALSE
  ) %>%
  ungroup()

# Keep the union of selected families, then retain their values in every group
selected_v_families <- unique(top20_overall_v$Family)

v_heatmap_df <- overall_v_family %>%
  filter(Family %in% selected_v_families) %>%
  complete(
    Family,
    Group,
    fill = list(mean_sample_proportion = 0)
  ) %>%
  mutate(
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI")),
    Family = reorder(Family, mean_sample_proportion, FUN = mean)
  )

# Plot mean repertoire proportion as a percentage
ggplot(
  v_heatmap_df,
  aes(x = Group, y = Family, fill = 100 * mean_sample_proportion)
) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradientn(
    colours = c("#4575B4", "#91BFDB", "#D1E9F2", "#FFFFBF",
                "#FEE090", "#FC8D59", "#D73027"),
    name = "Mean usage (%)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank()
  ) +
  #labs(title = "Top V-family usage across all clonotypes")
  labs(title = "C")

# Select the 20 most abundant J families per group by mean sample proportion
top20_overall_j <- overall_j_family %>%
  group_by(Group) %>%
  slice_max(
    order_by = mean_sample_proportion,
    n = 20,
    with_ties = FALSE
  ) %>%
  ungroup()

ggplot(
  top20_overall_j,
  aes(
    x = reorder(Family, mean_sample_proportion),
    y = 100 * mean_sample_proportion,
    fill = Group
  )
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~Group, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(
    #title = "Top J-family usage across all clonotypes",
    title = "D",
    x = "J family",
    y = "Mean proportion across samples (%)"
  )

#########################################
###heat map of the above figure
# Select the top 20 J families within each group
top20_overall_j <- overall_j_family %>%
  group_by(Group) %>%
  slice_max(
    order_by = mean_sample_proportion,
    n = 20,
    with_ties = FALSE
  ) %>%
  ungroup()

# Keep all selected families and show their values in every group
selected_j_families <- unique(top20_overall_j$Family)

j_heatmap_df <- overall_j_family %>%
  filter(Family %in% selected_j_families) %>%
  complete(
    Family,
    Group,
    fill = list(mean_sample_proportion = 0)
  ) %>%
  mutate(
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI")),
    Family = reorder(Family, mean_sample_proportion, FUN = mean)
  )

# Plot mean J-family proportion as a percentage
ggplot(
  j_heatmap_df,
  aes(x = Group, y = Family, fill = 100 * mean_sample_proportion)
) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradientn(
    colours = c(
      "#4575B4", "#91BFDB", "#D1E9F2", "#FFFFBF",
      "#FEE090", "#FC8D59", "#D73027"
    ),
    name = "Mean usage (%)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank()
  ) +
  labs(title = "D")


############################################################
## B. V- and J-family usage among public clonotypes
############################################################

public_v_sample <- summarise_family_per_sample(
  public_annot,
  "V_family",
  sample_groups
)

public_j_sample <- summarise_family_per_sample(
  public_annot,
  "J_family",
  sample_groups
)

public_v_family <- summarise_family_by_group(public_v_sample)
public_j_family <- summarise_family_by_group(public_j_sample)

top20_public_v <- public_v_family %>%
  group_by(Group) %>%
  slice_max(
    order_by = mean_sample_proportion,
    n = 20,
    with_ties = FALSE
  ) %>%
  ungroup()

ggplot(
  top20_public_v,
  aes(
    x = reorder(Family, mean_sample_proportion),
    y = 100 * mean_sample_proportion,
    fill = Group
  )
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~Group, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(
    title = "A",
    x = "V family",
    #y = "Mean repertoire proportion across samples (%)"
    y = "Mean proportion of public-clonotype abundance (%)"
  )

top20_public_j <- public_j_family %>%
  group_by(Group) %>%
  slice_max(
    order_by = mean_sample_proportion,
    n = 20,
    with_ties = FALSE
  ) %>%
  ungroup()

ggplot(
  top20_public_j,
  aes(
    x = reorder(Family, mean_sample_proportion),
    y = 100 * mean_sample_proportion,
    fill = Group
  )
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~Group, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(
    title = "B",
    x = "J family",
    #y = "Mean repertoire proportion across samples (%)"
    y = "Mean proportion of public-clonotype abundance (%)"
  )

############################################################
## C. Family-usage heatmaps
############################################################

plot_family_heatmap <- function(summary_data, plot_title) {
  
  wide_data <- summary_data %>%
    mutate(Group = as.character(Group)) %>%
    select(Family, Group, mean_sample_proportion) %>%
    pivot_wider(
      names_from = Group,
      values_from = mean_sample_proportion,
      values_fill = 0
    )
  
  # Add a zero column if a group is absent from the data
  missing_groups <- setdiff(expected_groups, names(wide_data))
  
  for (group_name in missing_groups) {
    wide_data[[group_name]] <- 0
  }
  
  wide_data <- wide_data %>%
    select(Family, all_of(expected_groups))
  
  heatmap_matrix <- as.matrix(
    wide_data[, expected_groups, drop = FALSE]
  )
  storage.mode(heatmap_matrix) <- "numeric"
  rownames(heatmap_matrix) <- wide_data$Family
  
  pheatmap(
    log10(100 * heatmap_matrix + 1),
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    fontsize_row = 8,
    fontsize_col = 10,
    main = plot_title
  )
}

plot_family_heatmap(
  public_v_family,
  #"Public-clonotype V-family usage"
  "A"
)

plot_family_heatmap(
  public_j_family,
  #"Public-clonotype J-family usage"
  "B"
)

plot_family_heatmap(
  overall_v_family,
  #"Overall V-family usage"
  "C"
)

plot_family_heatmap(
  overall_j_family,
  #"Overall J-family usage"
  "D"
)

############################################################
## D. Preserve raw gene-level usage tables for future analyses
############################################################

public_v_gene_usage <- public_annot %>%
  filter(!is.na(V.name), V.name != "") %>%
  group_by(Group, V.name) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_public_CDR3 = n_distinct(CDR3.aa),
    n_samples = n_distinct(Sample_clean),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

public_j_gene_usage <- public_annot %>%
  filter(!is.na(J.name), J.name != "") %>%
  group_by(Group, J.name) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_public_CDR3 = n_distinct(CDR3.aa),
    n_samples = n_distinct(Sample_clean),
    .groups = "drop"
  ) %>%
  arrange(Group, desc(total_clones))

#####################################end of the script

#############################New analysis V-J pairing
############################################################
## 1. Define and validate the 12 samples
############################################################
shm_dir <- "C:/Users/sje054/OneDrive - UiT Office 365/BCR/SHM_mutation_spectrum_HK_Sp_3w"

region_rs_file <- file.path(shm_dir, "region_rs_SAV_3wpi.rds")
sample_region_rs_file <- file.path(shm_dir, "sample_region_rs_SAV_3wpi.csv")
sample_region_class_rs_file <- file.path(
  shm_dir,
  "sample_region_class_rs_SAV_3wpi.csv"
)

required_files <- c(
  region_rs_file,
  sample_region_rs_file,
  sample_region_class_rs_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "These files were not found:\n",
    paste(missing_files, collapse = "\n")
  )
}

region_rs <- readRDS(region_rs_file)

sample_region_rs <- read.csv(
  sample_region_rs_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

sample_region_class_rs <- read.csv(
  sample_region_class_rs_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Check that the loaded data contain the expected groups and regions.
print(table(region_rs$Group, useNA = "ifany"))
print(table(region_rs$Region, useNA = "ifany"))

expected_samples <- c(
  "HKC_3C3w", "HKC_4C3w", "HKC_5C3w",
  "HKI_1I3w", "HKI_4I3w", "HKI_5I3w",
  "SpC_1C3w", "SpC_3C3w", "SpC_5C3w",
  "SpI_1I3w", "SpI_2I3w", "SpI_5I3w"
)

expected_groups <- c("HKC", "HKI", "SpC", "SpI")

if (!exists("region_rs")) {
  stop("The object `region_rs` is not present in the R environment.")
}

required_columns <- c("Sample", "CDR3.aa", "Clones")
missing_columns <- setdiff(required_columns, names(region_rs))

if (length(missing_columns) > 0) {
  stop(
    "region_rs is missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

if (!("V.name" %in% names(region_rs) || "V_family" %in% names(region_rs))) {
  stop("region_rs must contain either `V.name` or `V_family`.")
}

if (!("J.name" %in% names(region_rs) || "J_family" %in% names(region_rs))) {
  stop("region_rs must contain either `J.name` or `J_family`.")
}

sample_metadata <- tibble(Sample_clean = expected_samples) %>%
  mutate(
    Group = sub("_.*$", "", Sample_clean),
    Tissue = if_else(startsWith(Group, "HK"), "HK", "Spleen"),
    Condition = if_else(endsWith(Group, "I"), "Infected", "Control"),
    Group = factor(Group, levels = expected_groups),
    Tissue = factor(Tissue, levels = c("HK", "Spleen")),
    Condition = factor(Condition, levels = c("Control", "Infected")),
    Sample = paste0(Sample_clean, ".clones_IGH")
  )

print(sample_metadata, n = Inf)

if (any(table(sample_metadata$Group) != 3L)) {
  stop("Expected exactly three samples in each group.")
}

############################################################
## 2. Clean V- and J-family names
############################################################

clean_v_family <- function(x) {
  x <- as.character(x)
  x <- sub("\\(.*\\)$", "", x)          # Remove trailing annotation
  x <- sub("\\*.*$", "", x)             # Remove allele
  x <- sub("-.*$", "", x)               # Collapse gene-level suffix
  x <- sub("S_?[0-9]+$", "", x)          # Remove terminal S and number
  trimws(x)
}

clean_j_family <- function(x) {
  x <- as.character(x)
  x <- sub("\\(.*\\)$", "", x)          # Remove trailing annotation
  x <- sub("\\*.*$", "", x)             # Remove allele
  x <- sub("T_?[0-9]+(?=D?$)", "", x, perl = TRUE)  # Remove T and number; keep D
  x <- sub("-.*$", "", x)               # Collapse gene-level suffix
  trimws(x)
}

############################################################
## 3. Standardize sample names and apply clonotype QC
############################################################
vj_input <- region_rs %>%
  mutate(
    Sample_original = as.character(Sample),
    Sample_clean = sub("\\.clones_IGH$", "", Sample_original)
  )

# Report samples present in region_rs but excluded from the balanced analysis.
excluded_samples <- setdiff(
  unique(vj_input$Sample_clean),
  sample_metadata$Sample_clean
)

message(
  "Samples excluded from this balanced analysis: ",
  if (length(excluded_samples) == 0) "none"
  else paste(excluded_samples, collapse = ", ")
)

# Retain only the 12 samples defined in sample_metadata.
vj_input <- vj_input %>%
  filter(Sample_clean %in% sample_metadata$Sample_clean)

# Confirm that all selected samples are present.
missing_samples <- setdiff(
  sample_metadata$Sample_clean,
  unique(vj_input$Sample_clean)
)

if (length(missing_samples) > 0) {
  stop(
    "Selected samples missing from region_rs: ",
    paste(missing_samples, collapse = ", ")
  )
}

# Prefer raw gene names when available; otherwise clean the existing family names.
v_source <- if ("V.name" %in% names(vj_input)) {
  vj_input$V.name
} else {
  vj_input$V_family
}

j_source <- if ("J.name" %in% names(vj_input)) {
  vj_input$J.name
} else {
  vj_input$J_family
}

vj_input$V_family <- clean_v_family(v_source)
vj_input$J_family <- clean_j_family(j_source)

# Replace any existing metadata with metadata derived from the validated sample IDs.
vj_input <- vj_input %>%
  select(-any_of(c("Group", "Tissue", "Condition", "Sample"))) %>%
  left_join(sample_metadata, by = "Sample_clean")

# Convert counts and CDR3 amino-acid sequences to standard formats.
vj_input <- vj_input %>%
  mutate(
    CDR3.aa = toupper(as.character(CDR3.aa)),
    Clones = suppressWarnings(as.numeric(as.character(Clones)))
  )

rows_before_qc <- nrow(vj_input)

# Retain standard amino-acid CDR3 sequences with the productive C and W/F anchors,
# assigned V/J families, and valid positive MiXCR counts.
vj_clonotypes <- vj_input %>%
  filter(
    !is.na(CDR3.aa),
    grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", CDR3.aa),
    grepl("^C[ACDEFGHIKLMNPQRSTVWY]*[WF]$", CDR3.aa),
    !is.na(V_family), V_family != "",
    !is.na(J_family), J_family != "",
    !is.na(Clones), is.finite(Clones), Clones > 0
  )

# Remove repeated rows arising from regional annotations.
# Keep CDR3.nt in the key when it is available.
dedup_columns <- c(
  "Sample_clean", "Group", "Tissue", "Condition",
  "CDR3.aa", intersect("CDR3.nt", names(vj_clonotypes)),
  "V_family", "J_family", "Clones"
)

vj_clonotypes <- vj_clonotypes %>%
  distinct(across(all_of(dedup_columns))) %>%
  mutate(
    VJ_pair = paste(V_family, J_family, sep = "__")
  )

qc_summary <- tibble(
  rows_before_qc = rows_before_qc,
  rows_after_qc_and_deduplication = nrow(vj_clonotypes),
  distinct_samples_retained = n_distinct(vj_clonotypes$Sample_clean),
  distinct_vj_pairs = n_distinct(vj_clonotypes$VJ_pair)
)

print(qc_summary)

if (n_distinct(vj_clonotypes$Sample_clean) != 12) {
  stop("QC did not retain clonotypes from all 12 samples.")
}

# Check that the family names do not retain the suffixes discussed previously.
if (any(grepl("S_?[0-9]+$", vj_clonotypes$V_family))) {
  stop("Some V-family names still end in S followed by a number.")
}

if (any(grepl("T_?[0-9]+(?=D?$)", vj_clonotypes$J_family, perl = TRUE))) {
  stop("Some J-family names still contain T followed by a number.")
}

############################################################
## 4. Calculate sample-level V-J pair proportions
############################################################

# Each row is a sample-level clonotype assignment to a V-J family pair.
# If CDR3.nt is available, distinct nucleotide clonotypes are retained.
vj_observed <- vj_clonotypes %>%
  group_by(
    Sample_clean, Group, Tissue, Condition,
    V_family, J_family, VJ_pair
  ) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  )

vj_pair_universe <- vj_observed %>%
  distinct(V_family, J_family, VJ_pair)

# Complete the sample-by-pair grid so that absent pairs are represented by zero.
vj_sample <- crossing(
  sample_metadata,
  vj_pair_universe
) %>%
  left_join(
    vj_observed %>%
      select(
        Sample_clean, V_family, J_family, VJ_pair, total_clones
      ),
    by = c("Sample_clean", "V_family", "J_family", "VJ_pair")
  ) %>%
  mutate(total_clones = replace_na(total_clones, 0)) %>%
  group_by(Sample_clean) %>%
  mutate(
    sample_total_assigned_clones = sum(total_clones, na.rm = TRUE),
    VJ_fraction = if_else(
      sample_total_assigned_clones > 0,
      total_clones / sample_total_assigned_clones,
      NA_real_
    )
  ) %>%
  ungroup()

# Confirm that pair proportions sum to 1 within each sample.
sample_fraction_check <- vj_sample %>%
  group_by(Sample_clean, Group) %>%
  summarise(
    total_assigned_clones = first(sample_total_assigned_clones),
    sum_VJ_fraction = sum(VJ_fraction, na.rm = TRUE),
    .groups = "drop"
  )

print(sample_fraction_check, n = Inf)

############################################################
## 5. Summarize V-J pair use by group
############################################################

vj_group <- vj_sample %>%
  group_by(Group, Tissue, Condition, V_family, J_family, VJ_pair) %>%
  summarise(
    mean_fraction = mean(VJ_fraction, na.rm = TRUE),
    sd_fraction = sd(VJ_fraction, na.rm = TRUE),
    median_fraction = median(VJ_fraction, na.rm = TRUE),
    n_samples_present = sum(total_clones > 0),
    n_samples = n_distinct(Sample_clean),
    .groups = "drop"
  )

print(vj_group, n = 30)

# Display the 20 most represented pairs in each group.
top20_vj_by_group <- vj_group %>%
  group_by(Group) %>%
  slice_max(mean_fraction, n = 25, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(Group, desc(mean_fraction))%>%
  mutate(
    VJ_pair = gsub("__", "-", as.character(VJ_pair), fixed = TRUE)
  )

print(top20_vj_by_group, n = Inf)

############################################################
## 6. Plot the most represented pairs
############################################################

ggplot(
  top20_vj_by_group,
  aes(
    x = reorder(VJ_pair, mean_fraction),
    y = 100 * mean_fraction,
    fill = Group
  )
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~Group, scales = "free_y") +
  theme_bw(base_size = 9) +
  labs(
    #title = "Most represented V-J family pairs",
    title = "A",
    x = "V-J family pair",
    y = "Mean sample proportion of assigned clones (%)"
  )

############################################################
## 7. Display a heatmap for each group
############################################################
library(grid)

draw_vj_heatmap <- function(group_name) {
  heatmap_data <- vj_group %>%
    filter(Group == group_name) %>%
    select(VJ_pair, J_family, mean_fraction) %>%
    pivot_wider(
      names_from = J_family,
      values_from = mean_fraction,
      values_fill = 0
    )
  
  mat <- as.matrix(heatmap_data[, -1, drop = FALSE])
  rownames(mat) <- heatmap_data$VJ_pair
  
  hm <- pheatmap(
    mat,
    cluster_rows = nrow(mat) > 1,
    cluster_cols = ncol(mat) > 1,
    main = paste("V-J family usage:", group_name),
    angle_col = 45,
    silent = TRUE
  )
  
  grid.newpage()
  grid.draw(hm$gtable)
}

for (g in expected_groups) {
  draw_vj_heatmap(g)
}


############################################################
## 8. Combined heatmap of the most represented V-J pairs
############################################################
top_pairs <- vj_group %>%
  group_by(VJ_pair) %>%
  summarise(overall_mean_fraction = mean(mean_fraction), .groups = "drop") %>%
  slice_max(overall_mean_fraction, n = 400, with_ties = FALSE) %>%
  pull(VJ_pair)

combined_heatmap_data <- vj_group %>%
  filter(VJ_pair %in% top_pairs) %>%
  select(VJ_pair, Group, mean_fraction) %>%
  pivot_wider(
    names_from = Group,
    values_from = mean_fraction,
    values_fill = 0
  ) %>%
  select(VJ_pair, all_of(expected_groups))

combined_mat <- as.matrix(combined_heatmap_data[, -1, drop = FALSE])
rownames(combined_mat) <- combined_heatmap_data$VJ_pair

# Row scaling highlights relative group patterns for each pair.
combined_mat_scaled <- t(scale(t(combined_mat)))
combined_mat_scaled[!is.finite(combined_mat_scaled)] <- 0

combined_hm <- pheatmap(
  combined_mat_scaled,
  cluster_rows = nrow(combined_mat_scaled) > 1,
  cluster_cols = FALSE,
  main = "Relative V-J family-pair representation across groups",
  silent = TRUE
)

grid.newpage()
grid.draw(combined_hm$gtable)

###################################
############################the above figure without grid and VJ names

n_pairs <- 150

top_pairs <- vj_group %>%
  group_by(VJ_pair) %>%
  summarise(overall_mean_fraction = mean(mean_fraction, na.rm = TRUE),
            .groups = "drop") %>%
  slice_max(overall_mean_fraction, n = n_pairs, with_ties = FALSE) %>%
  pull(VJ_pair)

combined_heatmap_data <- vj_group %>%
  filter(VJ_pair %in% top_pairs) %>%
  select(VJ_pair, Group, mean_fraction) %>%
  pivot_wider(
    names_from = Group,
    values_from = mean_fraction,
    values_fill = 0
  ) %>%
  select(VJ_pair, all_of(expected_groups))

combined_mat <- as.matrix(combined_heatmap_data[, -1, drop = FALSE])
rownames(combined_mat) <- combined_heatmap_data$VJ_pair

# Scale each V???J pair across groups to show its relative pattern
combined_mat_scaled <- t(scale(t(combined_mat)))
combined_mat_scaled[!is.finite(combined_mat_scaled)] <- 0

combined_hm <- pheatmap(
  combined_mat_scaled,
  cluster_rows = nrow(combined_mat_scaled) > 1,
  cluster_cols = FALSE,
  show_rownames = FALSE,
  border_color = NA,
  color = colorRampPalette(
    c("#4575B4", "#D1E9F2", "#FFFFBF", "#FC8D59", "#D73027")
  )(100),
  #main = "Relative V???J family-pair representation across groups",
  main = "B",
  silent = TRUE
)

grid.newpage()
grid.draw(combined_hm$gtable)


############################################################
## 9. Exploratory infected-versus-control comparisons
############################################################

safe_wilcox_p <- function(control_values, infected_values) {
  tryCatch(
    wilcox.test(
      control_values,
      infected_values,
      exact = FALSE
    )$p.value,
    error = function(e) NA_real_
  )
}

vj_infection_tests <- vj_sample %>%
  group_by(Tissue, V_family, J_family, VJ_pair) %>%
  summarise(
    pair_total_clones = sum(total_clones, na.rm = TRUE),
    
    n_control_present = sum(
      total_clones[Condition == "Control"] > 0,
      na.rm = TRUE
    ),
    
    n_infected_present = sum(
      total_clones[Condition == "Infected"] > 0,
      na.rm = TRUE
    ),
    
    mean_control_fraction = mean(
      VJ_fraction[Condition == "Control"],
      na.rm = TRUE
    ),
    
    mean_infected_fraction = mean(
      VJ_fraction[Condition == "Infected"],
      na.rm = TRUE
    ),
    
    p_value = if (sum(total_clones, na.rm = TRUE) > 0) {
      safe_wilcox_p(
        VJ_fraction[Condition == "Control"],
        VJ_fraction[Condition == "Infected"]
      )
    } else {
      NA_real_
    },
    
    .groups = "drop"
  ) %>%
  group_by(Tissue) %>%
  mutate(
    p_adj_BH = p.adjust(p_value, method = "BH"),
    log2_fold_change = log2(
      (mean_infected_fraction + 1e-6) /
        (mean_control_fraction + 1e-6)
    )
  ) %>%
  ungroup() %>%
  arrange(p_adj_BH)

print(vj_infection_tests, n = Inf)

###
# Number of pairs tested and significant in each tissue
vj_infection_tests %>%
  group_by(Tissue) %>%
  summarise(
    pairs_in_table = n(),
    pairs_tested = sum(!is.na(p_value)),
    pairs_significant_BH = sum(p_adj_BH < 0.05, na.rm = TRUE),
    smallest_adjusted_p = if (all(is.na(p_adj_BH))) {
      NA_real_
    } else {
      min(p_adj_BH, na.rm = TRUE)
    },
    .groups = "drop"
  ) %>%
  print(n = Inf)

# Display the test results and adjusted p-values for every pair
vj_infection_tests %>%
  select(
    Tissue, VJ_pair,
    n_control_present, n_infected_present,
    mean_control_fraction, mean_infected_fraction,
    p_value, p_adj_BH
  ) %>%
  arrange(Tissue, p_adj_BH) %>%
  print(n = Inf, width = Inf)

# Display pairs significant after adjustment, if any
vj_infection_tests %>%
  filter(!is.na(p_adj_BH), p_adj_BH < 0.05) %>%
  select(
    Tissue, VJ_pair,
    mean_control_fraction, mean_infected_fraction,
    p_value, p_adj_BH
  ) %>%
  print(n = Inf, width = Inf)



# Descriptive candidates: present in at least 2 infected samples and
# with a higher mean fraction in infected than control fish.
# This is a prioritization rule, not evidence of antigen specificity.
infection_enriched_candidates <- vj_infection_tests %>%
  filter(
    n_infected_present >= 2,
    mean_infected_fraction > mean_control_fraction
  ) %>%
  arrange(desc(log2_fold_change))

print(infection_enriched_candidates, n = Inf)

#### figure
library(dplyr)
library(ggplot2)
library(ggrepel)
library(scales)

# Define descriptive candidates and labels.
# This rule does not imply statistical significance.
vj_plot_data <- vj_infection_tests %>%
  filter(
    !is.na(mean_control_fraction),
    !is.na(mean_infected_fraction),
    !is.na(log2_fold_change)
  ) %>%
  mutate(
    Candidate = (
      n_infected_present >= 2 &
        mean_infected_fraction > mean_control_fraction
    ),
    Pair_label = paste(V_family, J_family, sep = "_")
  )

# Label the 12 candidates with the highest mean infected proportion
# separately within each tissue.
vj_labels <- vj_plot_data %>%
  filter(Candidate) %>%
  group_by(Tissue) %>%
  slice_max(
    order_by = mean_infected_fraction,
    n = 12,
    with_ties = FALSE
  ) %>%
  ungroup()

# Plot
p_vj_candidates <- ggplot(
  vj_plot_data,
  aes(
    x = log2_fold_change,
    y = mean_infected_fraction,
    color = Candidate
  )
) +
  geom_hline(yintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.6
  ) +
  geom_point(size = 2.2, alpha = 0.8) +
  geom_text_repel(
    data = vj_labels,
    aes(label = Pair_label),
    size = 3,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.2,
    show.legend = FALSE,
    seed = 1
  ) +
  facet_wrap(~Tissue, nrow = 1, scales = "free_y") +
  scale_color_manual(
    values = c(
      "FALSE" = "grey70",
      "TRUE" = "#E66A13"
    ),
    breaks = c(FALSE, TRUE),
    labels = c("Other V-J pair", "Exploratory candidate"),
    name = NULL
  ) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 0.01),
    expand = expansion(mult = c(0.02, 0.10))
  ) +
  labs(
    #title = "Exploratory V-J pairing patterns",
    title = "D",
    #subtitle = paste(
      #"Labels show the 12 candidates with the highest mean infected-sample",
      #"proportion in each tissue; no pair was significant after BH correction"
   # ),
    x = expression(log[2]~"fold change (infected/control)"),
    y = "Mean frequency in infected samples"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey88"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_line(color = "grey93", linewidth = 0.3),
    plot.title = element_text(face = "bold")
  )

print(p_vj_candidates)

###############Infection associated pairings
library(dplyr)
library(ggplot2)

# Reapply the agreed family-name cleaning rules to ensure labels are clean.
clean_v_family <- function(x) {
  x <- as.character(x)
  x <- sub("\\*.*$", "", x)                  # Remove allele
  x <- sub("-.*$", "", x)                    # Collapse gene suffix
  x <- sub("S_?[0-9]+$", "", x)              # Remove terminal S and number
  trimws(x)
}

clean_j_family <- function(x) {
  x <- as.character(x)
  x <- sub("\\*.*$", "", x)                  # Remove allele
  x <- sub("T_?[0-9]+(?=D?$)", "", x, perl = TRUE) # Remove T + number; retain D
  x <- sub("-.*$", "", x)                    # Collapse gene suffix
  trimws(x)
}

# Select descriptive infection-enriched candidates.
vj_candidates_plot <- vj_infection_tests %>%
  mutate(
    V_family = clean_v_family(V_family),
    J_family = clean_j_family(J_family),
    VJ_label = paste(V_family, J_family, sep = "_")
  ) %>%
  filter(
    n_infected_present >= 2,
    mean_infected_fraction > mean_control_fraction,
    !is.na(log2_fold_change)
  ) %>%
  group_by(Tissue) %>%
  slice_max(
    order_by = log2_fold_change,
    n = 15,
    with_ties = FALSE
  ) %>%
  arrange(log2_fold_change, .by_group = TRUE) %>%
  ungroup() %>%
  mutate(
    # Make pair labels unique across facets while retaining their order.
    plot_label = paste(Tissue, VJ_label, sep = "___"),
    plot_label = factor(plot_label, levels = unique(plot_label))
  )

# Display the pairs used in the plot.
vj_candidates_plot %>%
  select(
    Tissue, VJ_label, n_infected_present,
    mean_control_fraction, mean_infected_fraction, log2_fold_change
  ) %>%
  print(n = Inf, width = Inf)

# Plot
p_vj_candidates_bar <- ggplot(
  vj_candidates_plot,
  aes(x = log2_fold_change, y = plot_label, fill = Tissue)
) +
  geom_col(width = 0.82) +
  facet_wrap(~Tissue, scales = "free_y", nrow = 1) +
  scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
  scale_fill_manual(
    values = c("HK" = "#D95F02", "Spleen" = "#0878B6"),
    guide = "none"
  ) +
  labs(
    #title = "V???J pairs meeting descriptive infection-enrichment criteria",
    title = "C",
    #subtitle = paste(
      #"Higher mean proportion in infected fish and detected in at least",
      #"two of three infected samples; no pair was significant after BH correction"
    #),
    x = expression(log[2]~"fold change (infected/control)"),
    y = "V???J pair"
  ) +
  theme_bw(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey88"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

print(p_vj_candidates_bar)

########## V-J-CDR3_length classes
library(dplyr)
library(ggplot2)

# Reapply family-name cleaning to ensure the S-number and T-number suffixes
# are removed while retaining D.
clean_v_family <- function(x) {
  x <- as.character(x)
  x <- sub("\\*.*$", "", x)
  x <- sub("-.*$", "", x)
  x <- sub("S_?[0-9]+$", "", x)
  trimws(x)
}

clean_j_family <- function(x) {
  x <- as.character(x)
  x <- sub("\\*.*$", "", x)
  x <- sub("T_?[0-9]+(?=D?$)", "", x, perl = TRUE)
  x <- sub("-.*$", "", x)
  trimws(x)
}

top_configuration_classes <- vj_clonotypes %>%
  mutate(
    V_family = clean_v_family(V_family),
    J_family = clean_j_family(J_family),
    CDR3_length = nchar(CDR3.aa),
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI"))
  ) %>%
  group_by(Group, V_family, J_family, CDR3_length) %>%
  summarise(
    total_clone_count = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(Group) %>%
  slice_max(
    order_by = total_clone_count,
    n = 25,
    with_ties = FALSE
  ) %>%
  arrange(Group, total_clone_count) %>%
  ungroup() %>%
  mutate(
    configuration = paste(V_family, J_family, CDR3_length, sep = "_"),
    plot_label = paste(Group, configuration, sep = "___"),
    plot_label = factor(plot_label, levels = unique(plot_label))
  )

# Display the values plotted
top_configuration_classes %>%
  select(Group, configuration, total_clone_count) %>%
  print(n = Inf)

# Plot
p_vj_cdr3_classes <- ggplot(
  top_configuration_classes,
  aes(x = total_clone_count, y = plot_label, fill = Group)
) +
  geom_col(width = 0.82) +
  facet_wrap(~Group, scales = "free_y", ncol = 2) +
  scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
  scale_fill_manual(
    values = c(
      "HKC" = "#F8766D",
      "HKI" = "#7CAE00",
      "SpC" = "#00BFC4",
      "SpI" = "#C77CFF"
    ),
    guide = "none"
  ) +
  labs(
    #title = "Top 20 V-J-CDR3-length configuration classes",
    title = "D",
    x = "Total clone count",
    y = "V-J family-CDR3-length class"
  ) +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "grey85"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

print(p_vj_cdr3_classes)











#######################################Skip this
###CDR3-similarity network
library(stringdist)
library(igraph)
library(ggraph)
# One node per unique CDR3 amino-acid sequence.
# Sequences occurring in multiple samples are represented by one node.
node_data <- vj_clonotypes %>%
  filter(
    !is.na(CDR3.aa),
    CDR3.aa != ""
  ) %>%
  group_by(CDR3.aa) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_samples = n_distinct(Sample_clean),
    .groups = "drop"
  ) %>%
  rename(name = CDR3.aa)

seqs <- node_data$name

if (length(seqs) < 2) {
  stop("At least two unique CDR3 amino-acid sequences are needed.")
}

# Calculate pairwise Levenshtein distances and retain pairs
# differing by one or two amino-acid edits.
distance_matrix <- stringdist::stringdistmatrix(
  seqs,
  seqs,
  method = "lv"
)

edge_indices <- which(
  distance_matrix >= 1 &
    distance_matrix <= 2 &
    upper.tri(distance_matrix),
  arr.ind = TRUE
)

edge_data <- data.frame(
  from = seqs[edge_indices[, 1]],
  to = seqs[edge_indices[, 2]],
  distance = distance_matrix[edge_indices]
)

# Include all sequences as nodes, including sequences with no qualifying edges.
cdr3_graph <- igraph::graph_from_data_frame(
  d = edge_data,
  directed = FALSE,
  vertices = node_data
)

network_components <- igraph::components(cdr3_graph)

message("Unique CDR3 sequences: ", igraph::vcount(cdr3_graph))
message("Sequence-similarity edges: ", igraph::ecount(cdr3_graph))
message("Connected components: ", network_components$no)
message(
  "Largest component: ",
  max(network_components$csize),
  " sequences"
)

# Draw the network.
set.seed(123)

p_cdr3_network <- ggraph(cdr3_graph, layout = "fr") +
  geom_edge_link(
    colour = "grey65",
    alpha = 0.55,
    linewidth = 0.35
  ) +
  geom_node_point(
    shape = 21,
    size = 2.8,
    fill = "#E6A400",
    colour = "black",
    stroke = 0.35
  ) +
  theme_void(base_size = 14) +
  labs(title = "CDR3 amino-acid similarity network") +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

print(p_cdr3_network)












#####################################Nex high level analysis
############################################################
## ADVANCED IGH REPERTOIRE ANALYSIS
## Groups: HKC, HKI, SpC, SpI
## Clone definition: CDR3.aa
############################################################

library(vegan)
library(ggrepel)
library(stringdist)
library(igraph)

############################################################
## 1. Build metadata
############################################################

meta <- data.frame(Sample = names(imm_ds)) %>%
  mutate(
    Sample_clean = gsub("\\.clones_IGH", "", Sample),
    Group = sub("_.*", "", Sample_clean),
    Tissue = ifelse(grepl("^HK", Group), "HK", "Spleen"),
    Condition = ifelse(grepl("I$", Group), "Infected", "Control"),
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI"))
  )

table(meta$Group)

############################################################
## 2. Build full clone table
############################################################

all_clones <- bind_rows(
  lapply(names(imm_ds), function(s) {
    imm_ds[[s]] %>%
      select(
        CDR3.aa, CDR3.nt, Clones, Proportion,
        V.name, D.name, J.name, Sequence,
        CDR1.aa, CDR2.aa, FR1.aa, FR2.aa, FR3.aa, FR4.aa
      ) %>%
      mutate(Sample = s)
  })
)

all_clones <- all_clones %>%
  mutate(
    Sample_clean = sub("\\.clones_IGH$", "", Sample),
    Group = sub("_.*$", "", Sample_clean),
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI")),
    Tissue = ifelse(grepl("^HK", Group), "HK", "Spleen"),
    Condition = ifelse(grepl("I$", Group), "Infected", "Control"),
    CDR3_length = nchar(CDR3.aa),
    
    # Remove parenthetical annotations and allele designations
    V_gene_no_allele = sub("\\*.*$", "", sub("\\(.*\\)", "", V.name)),
    J_gene_no_allele = sub("\\*.*$", "", sub("\\(.*\\)", "", J.name)),
    
    # Collapse V genes to families, preserving D
    V_family = sub(
      "_?S_?[0-9]+$",
      "",
      sub("-.*$", "", V_gene_no_allele)
    ),
    
    # Remove terminal T plus digits, preserving a final D; then collapse at hyphen
    J_family = sub(
      "-.*$",
      "",
      sub("_?-?T_?[0-9]+(?=D?$)", "", J_gene_no_allele, perl = TRUE)
    )
  )

############################################################
## 3. Differential clone expansion
############################################################

clone_group_abund <- all_clones %>%
  group_by(Group, CDR3.aa) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    mean_prop = mean(Proportion, na.rm = TRUE),
    V_family = first(V_family),
    J_family = first(J_family),
    CDR3_length = first(CDR3_length),
    .groups = "drop"
  )

clone_wide <- clone_group_abund %>%
  select(Group, CDR3.aa, total_clones) %>%
  pivot_wider(
    names_from = Group,
    values_from = total_clones,
    values_fill = 0
  )

diff_expansion <- clone_wide %>%
  mutate(
    log2FC_HKI_vs_HKC = log2((HKI + 1) / (HKC + 1)),
    log2FC_SpI_vs_SpC = log2((SpI + 1) / (SpC + 1))
  )

top_HK_expanded <- diff_expansion %>%
  arrange(desc(log2FC_HKI_vs_HKC)) %>%
  slice_head(n = 50)

top_Sp_expanded <- diff_expansion %>%
  arrange(desc(log2FC_SpI_vs_SpC)) %>%
  slice_head(n = 50)

#View(top_HK_expanded)
#View(top_Sp_expanded)

############################################################
## 10. CDR3 motif analysis: k-mer enrichment
############################################################

get_kmers <- function(seq, k = 3) {
  if (is.na(seq) || nchar(seq) < k) return(NA)
  sapply(1:(nchar(seq) - k + 1), function(i) substr(seq, i, i + k - 1))
}

kmer_table <- all_clones %>%
  filter(!is.na(CDR3.aa)) %>%
  rowwise() %>%
  mutate(Kmer = list(get_kmers(CDR3.aa, k = 3))) %>%
  unnest(Kmer) %>%
  ungroup() %>%
  filter(!is.na(Kmer))

##
kmer_table <- kmer_table %>%
  mutate(
    Sample_clean = gsub("\\.clones_IGH", "", Sample),
    Group = sub("_.*", "", Sample_clean),
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI"))
  )

colnames(kmer_table)
table(kmer_table$Group)

##
kmer_group <- kmer_table %>%
  group_by(Group, Kmer) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    n_CDR3 = n_distinct(CDR3.aa),
    .groups = "drop"
  )


####
## Add Group to your current all_clones object
all_clones <- all_clones %>%
  mutate(
    Sample_clean = gsub("\\.clones_IGH", "", Sample),
    Group = sub("_.*", "", Sample_clean)
  )

table(all_clones$Group)


top_kmers <- kmer_group %>%
  group_by(Group) %>%
  slice_max(total_clones, n = 25, with_ties = FALSE) %>%
  ungroup()

ggplot(top_kmers,
       aes(reorder(Kmer, total_clones), total_clones, fill = Group)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  theme_bw(base_size = 9.5) +
  labs(
    #title = "Top 25 CDR3 3-mer Motifs",
    title = "D",
    x = "3-mer motif",
    y = "Abundance-weighted motif count"
  )

####New analysis on 3-aa motiffs
########################################################
############################################################
## CDR3 amino-acid motif analysis
## Tests selective remodeling within a preserved motif landscape
############################################################

## Required packages
library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(ggplot2)
library(vegan)

set.seed(1234)

############################################################
## 1. Construct clonotype-level dataset
############################################################

motif_input <- immdata$data %>%
  purrr::imap_dfr(
    ~ .x %>%
      dplyr::select(
        CDR3.aa,
        Clones
      ) %>%
      dplyr::mutate(Sample = .y)
  ) %>%
  dplyr::mutate(
    Sample = gsub("\\.clones_IGH$", "", Sample),
    
    Group = sub("_.*", "", Sample),
    
    Tissue = dplyr::case_when(
      grepl("^HK", Group) ~ "HK",
      grepl("^Sp", Group) ~ "Spleen",
      TRUE ~ NA_character_
    ),
    
    Condition = dplyr::case_when(
      Group %in% c("HKC", "SpC") ~ "Control",
      Group %in% c("HKI", "SpI") ~ "Infected",
      TRUE ~ NA_character_
    ),
    
    CDR3.aa = as.character(CDR3.aa),
    Clones = as.numeric(Clones)
  ) %>%
  dplyr::filter(
    !is.na(CDR3.aa),
    CDR3.aa != "",
    !grepl("\\*", CDR3.aa),
    !is.na(Tissue),
    !is.na(Condition),
    !is.na(Clones),
    Clones > 0
  )

## Check sample metadata
sample_metadata <- motif_input %>%
  dplyr::distinct(Sample, Group, Tissue, Condition) %>%
  dplyr::arrange(Tissue, Condition, Sample)

print(sample_metadata)
table(sample_metadata$Tissue, sample_metadata$Condition)

############################################################
## Optional: retain only the definitive balanced 12 samples
############################################################

## Uncomment and edit if motif_input contains additional samples.

# final_samples <- c(
#   "HKC_3C3w", "HKC_4C3w", "HKC_5C3w",
#   "HKI_1I3w", "HKI_4I3w", "HKI_5I3w",
#   "SpC_1C3w", "SpC_3C3w", "SpC_5C3w",
#   "SpI_1I3w", "SpI_2I3w", "SpI_4I3w"
# )
#
# motif_input <- motif_input %>%
#   dplyr::filter(Sample %in% final_samples)
#
# sample_metadata <- sample_metadata %>%
#   dplyr::filter(Sample %in% final_samples)

############################################################
## 2. Collapse duplicated CDR3 amino-acid clonotypes
############################################################

motif_input <- motif_input %>%
  dplyr::group_by(
    Sample,
    Group,
    Tissue,
    Condition,
    CDR3.aa
  ) %>%
  dplyr::summarise(
    Clones = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  )

############################################################
## 3. Prepare full and terminal-trimmed CDR3 sequences
############################################################

## Trimming two residues from each end reduces the influence
## of recurrent V- and J-associated boundary residues.

terminal_trim <- 2

motif_input <- motif_input %>%
  dplyr::mutate(
    CDR3_full = CDR3.aa,
    CDR3_trimmed = dplyr::if_else(
      nchar(CDR3.aa) > 2 * terminal_trim + 2,
      substr(
        CDR3.aa,
        terminal_trim + 1,
        nchar(CDR3.aa) - terminal_trim
      ),
      NA_character_
    )
  )

############################################################
## 4. Function to extract overlapping amino-acid k-mers
############################################################

extract_kmers <- function(sequence, k = 3) {
  
  if (
    is.na(sequence) ||
    sequence == "" ||
    nchar(sequence) < k
  ) {
    return(character(0))
  }
  
  starts <- seq_len(nchar(sequence) - k + 1)
  
  substring(
    sequence,
    first = starts,
    last = starts + k - 1
  )
}

############################################################
## 5. Generate per-sample motif counts
############################################################
make_motif_table <- function(
    input_data,
    sequence_column,
    k = 3,
    weighting = c("clonotype", "abundance")) {
  
  weighting <- match.arg(weighting)
  sequence_column <- rlang::ensym(sequence_column)
  
  input_data %>%
    dplyr::mutate(
      Sequence_for_motifs = as.character(!!sequence_column),
      
      Motif = purrr::map(
        Sequence_for_motifs,
        extract_kmers,
        k = k
      ),
      
      Motif_weight = if (weighting == "clonotype") {
        rep(1, dplyr::n())
      } else {
        as.numeric(Clones)
      }
    ) %>%
    dplyr::filter(!is.na(Sequence_for_motifs)) %>%
    tidyr::unnest_longer(Motif) %>%
    dplyr::filter(
      !is.na(Motif),
      nchar(Motif) == k
    ) %>%
    dplyr::group_by(
      Sample,
      Group,
      Tissue,
      Condition,
      Motif
    ) %>%
    dplyr::summarise(
      Motif_count = sum(Motif_weight, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::group_by(Sample) %>%
    dplyr::mutate(
      Motif_frequency = Motif_count / sum(Motif_count)
    ) %>%
    dplyr::ungroup()
}

###Then rerun all four tables:
motifs_full_clonotype <- make_motif_table(
  motif_input,
  CDR3_full,
  k = 3,
  weighting = "clonotype"
)

motifs_full_abundance <- make_motif_table(
  motif_input,
  CDR3_full,
  k = 3,
  weighting = "abundance"
)

motifs_trimmed_clonotype <- make_motif_table(
  motif_input,
  CDR3_trimmed,
  k = 3,
  weighting = "clonotype"
)

motifs_trimmed_abundance <- make_motif_table(
  motif_input,
  CDR3_trimmed,
  k = 3,
  weighting = "abundance"
)



## B. Motifs are weighted by clone abundance
motifs_full_abundance <- make_motif_table(
  motif_input,
  CDR3_full,
  k = 3,
  weighting = "abundance"
)

## C. Clonotype-weighted after terminal trimming
motifs_trimmed_clonotype <- make_motif_table(
  motif_input,
  CDR3_trimmed,
  k = 3,
  weighting = "clonotype"
)

## D. Abundance-weighted after terminal trimming
motifs_trimmed_abundance <- make_motif_table(
  motif_input,
  CDR3_trimmed,
  k = 3,
  weighting = "abundance"
)

############################################################
## 7. Filter extremely rare motifs
############################################################

## Retain motifs detected in at least 25% of samples.
## This reduces noise and the multiple-testing burden.

filter_motifs <- function(motif_table, minimum_prevalence = 0.25) {
  
  n_samples <- dplyr::n_distinct(motif_table$Sample)
  
  retained <- motif_table %>%
    dplyr::group_by(Motif) %>%
    dplyr::summarise(
      N_samples = dplyr::n_distinct(Sample),
      .groups = "drop"
    ) %>%
    dplyr::filter(
      N_samples >= ceiling(minimum_prevalence * n_samples)
    ) %>%
    dplyr::pull(Motif)
  
  motif_table %>%
    dplyr::filter(Motif %in% retained)
}

motifs_full_clonotype_f <- filter_motifs(
  motifs_full_clonotype
)

motifs_full_abundance_f <- filter_motifs(
  motifs_full_abundance
)

motifs_trimmed_clonotype_f <- filter_motifs(
  motifs_trimmed_clonotype
)

motifs_trimmed_abundance_f <- filter_motifs(
  motifs_trimmed_abundance
)

############################################################
## 8. Convert motif table into sample-by-motif matrix
############################################################

make_motif_matrix <- function(motif_table) {
  
  motif_table %>%
    dplyr::select(
      Sample,
      Motif,
      Motif_frequency
    ) %>%
    tidyr::pivot_wider(
      names_from = Motif,
      values_from = Motif_frequency,
      values_fill = 0
    ) %>%
    tibble::column_to_rownames("Sample") %>%
    as.matrix()
}

############################################################
## 9. Global motif analysis function
############################################################

run_global_motif_analysis <- function(
    motif_table,
    metadata,
    analysis_name) {
  
  motif_matrix <- make_motif_matrix(motif_table)
  
  metadata_used <- metadata %>%
    dplyr::filter(Sample %in% rownames(motif_matrix)) %>%
    dplyr::arrange(match(Sample, rownames(motif_matrix)))
  
  stopifnot(
    identical(
      metadata_used$Sample,
      rownames(motif_matrix)
    )
  )
  
  ##########################################################
  ## Hellinger transformation
  ##########################################################
  
  motif_hellinger <- vegan::decostand(
    motif_matrix,
    method = "hellinger"
  )
  
  motif_distance <- vegan::vegdist(
    motif_hellinger,
    method = "euclidean"
  )
  
  ##########################################################
  ## PERMANOVA: tissue ?? condition
  ##########################################################
  
  permanova_interaction <- vegan::adonis2(
    motif_distance ~ Tissue * Condition,
    data = metadata_used,
    permutations = 9999,
    by = "margin"
  )
  
  ##########################################################
  ## Additive model
  ##########################################################
  
  permanova_additive <- vegan::adonis2(
    motif_distance ~ Tissue + Condition,
    data = metadata_used,
    permutations = 9999,
    by = "margin"
  )
  
  ##########################################################
  ## Dispersion analysis
  ##########################################################
  
  group_factor <- interaction(
    metadata_used$Tissue,
    metadata_used$Condition,
    drop = TRUE
  )
  
  dispersion_model <- vegan::betadisper(
    motif_distance,
    group_factor
  )
  
  dispersion_test <- vegan::permutest(
    dispersion_model,
    permutations = 9999
  )
  
  ##########################################################
  ## PCA
  ##########################################################
  
  pca_model <- prcomp(
    motif_hellinger,
    center = TRUE,
    scale. = FALSE
  )
  
  explained_variance <- 100 *
    pca_model$sdev^2 /
    sum(pca_model$sdev^2)
  
  pca_scores <- as.data.frame(pca_model$x) %>%
    tibble::rownames_to_column("Sample") %>%
    dplyr::left_join(
      metadata_used,
      by = "Sample"
    )
  
  pca_plot <- ggplot(
    pca_scores,
    aes(
      x = PC1,
      y = PC2,
      colour = Condition,
      shape = Tissue
    )
  ) +
    geom_point(
      size = 4,
      alpha = 0.9
    ) +
    stat_ellipse(
      aes(group = interaction(Tissue, Condition)),
      type = "norm",
      linewidth = 0.6,
      linetype = 2,
      show.legend = FALSE
    ) +
    scale_colour_manual(
      values = c(
        "Control" = "#2C6DB2",
        "Infected" = "#C43C39"
      )
    ) +
    labs(
      title = analysis_name,
      x = paste0(
        "PC1 (",
        round(explained_variance[1], 1),
        "%)"
      ),
      y = paste0(
        "PC2 (",
        round(explained_variance[2], 1),
        "%)"
      ),
      colour = "Condition",
      shape = "Tissue"
    ) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 13
      ),
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.7
      )
    )
  
  ##########################################################
  ## Return results
  ##########################################################
  
  list(
    matrix = motif_matrix,
    distance = motif_distance,
    metadata = metadata_used,
    permanova_interaction = permanova_interaction,
    permanova_additive = permanova_additive,
    dispersion_test = dispersion_test,
    pca_scores = pca_scores,
    pca_plot = pca_plot
  )
}

############################################################
## 10. Run global analyses
############################################################

global_full_clonotype <- run_global_motif_analysis(
  motifs_full_clonotype_f,
  sample_metadata,
  "Full CDR3: clonotype-weighted motifs"
)

global_full_abundance <- run_global_motif_analysis(
  motifs_full_abundance_f,
  sample_metadata,
  "Full CDR3: abundance-weighted motifs"
)

global_trimmed_clonotype <- run_global_motif_analysis(
  motifs_trimmed_clonotype_f,
  sample_metadata,
  "Trimmed CDR3: clonotype-weighted motifs"
)

global_trimmed_abundance <- run_global_motif_analysis(
  motifs_trimmed_abundance_f,
  sample_metadata,
  "Trimmed CDR3: abundance-weighted motifs"
)

############################################################
## 11. Inspect PERMANOVA and dispersion results
############################################################

global_full_clonotype$permanova_interaction
global_full_clonotype$permanova_additive
global_full_clonotype$dispersion_test

global_full_abundance$permanova_interaction
global_full_abundance$permanova_additive
global_full_abundance$dispersion_test

global_trimmed_clonotype$permanova_interaction
global_trimmed_clonotype$permanova_additive
global_trimmed_clonotype$dispersion_test

global_trimmed_abundance$permanova_interaction
global_trimmed_abundance$permanova_additive
global_trimmed_abundance$dispersion_test

############################################################
## 13. Calculate pairwise cosine similarity
############################################################

cosine_similarity <- function(motif_matrix) {
  
  numerator <- motif_matrix %*% t(motif_matrix)
  
  magnitude <- sqrt(
    rowSums(motif_matrix^2)
  )
  
  denominator <- outer(magnitude, magnitude)
  
  numerator / denominator
}

cosine_matrix <- cosine_similarity(
  global_trimmed_clonotype$matrix
)

cosine_long <- as.data.frame(as.table(cosine_matrix)) %>%
  dplyr::rename(
    Sample_1 = Var1,
    Sample_2 = Var2,
    Cosine_similarity = Freq
  ) %>%
  dplyr::filter(
    as.character(Sample_1) <
      as.character(Sample_2)
  ) %>%
  dplyr::left_join(
    sample_metadata %>%
      dplyr::select(
        Sample,
        Tissue_1 = Tissue,
        Condition_1 = Condition
      ),
    by = c("Sample_1" = "Sample")
  ) %>%
  dplyr::left_join(
    sample_metadata %>%
      dplyr::select(
        Sample,
        Tissue_2 = Tissue,
        Condition_2 = Condition
      ),
    by = c("Sample_2" = "Sample")
  ) %>%
  dplyr::mutate(
    Comparison = dplyr::case_when(
      Tissue_1 == Tissue_2 &
        Condition_1 == Condition_2 ~ "Within group",
      
      Tissue_1 == Tissue_2 &
        Condition_1 != Condition_2 ~ "Between conditions",
      
      Tissue_1 != Tissue_2 &
        Condition_1 == Condition_2 ~ "Between tissues",
      
      TRUE ~ "Different tissue and condition"
    )
  )

cosine_summary <- cosine_long %>%
  dplyr::group_by(Comparison) %>%
  dplyr::summarise(
    N_pairs = dplyr::n(),
    Median_similarity = median(Cosine_similarity),
    IQR_similarity = IQR(Cosine_similarity),
    Minimum = min(Cosine_similarity),
    Maximum = max(Cosine_similarity),
    .groups = "drop"
  )

print(cosine_summary)

############################################################
## 14. Plot global similarity
############################################################

cosine_plot <- ggplot(
  cosine_long,
  aes(
    x = Comparison,
    y = Cosine_similarity,
    fill = Comparison
  )
) +
  geom_boxplot(
    width = 0.65,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    width = 0.12,
    size = 1.8,
    alpha = 0.65
  ) +
  scale_fill_manual(
    values = c(
      "Within group" = "#8064A2",
      "Between conditions" = "#E45756",
      "Between tissues" = "#4C78A8",
      "Different tissue and condition" = "grey65"
    )
  ) +
  labs(
    title = "Similarity of CDR3 amino-acid motif profiles",
    x = NULL,
    y = "Cosine similarity"
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 13
    ),
    axis.text.x = element_text(
      angle = 30,
      hjust = 1
    ),
    legend.position = "none",
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    )
  )

cosine_plot

############################################################
## 15. Differential representation of individual motifs
############################################################

## The analysis is performed separately within each tissue.
## With n = 3 per condition, results should be interpreted
## as exploratory and reported with FDR correction.

test_individual_motifs <- function(
    motif_table,
    minimum_samples = 3) {
  
  all_samples <- motif_table %>%
    dplyr::distinct(
      Sample,
      Tissue,
      Condition
    )
  
  motif_complete <- motif_table %>%
    dplyr::select(
      Sample,
      Tissue,
      Condition,
      Motif,
      Motif_frequency
    ) %>%
    tidyr::complete(
      Sample = all_samples$Sample,
      Motif,
      fill = list(Motif_frequency = 0)
    ) %>%
    dplyr::select(
      Sample,
      Motif,
      Motif_frequency
    ) %>%
    dplyr::left_join(
      all_samples,
      by = "Sample"
    )
  
  motif_complete %>%
    dplyr::group_by(Tissue, Motif) %>%
    dplyr::filter(
      sum(Motif_frequency > 0) >= minimum_samples,
      dplyr::n_distinct(Condition) == 2
    ) %>%
    dplyr::summarise(
      Control_median = median(
        Motif_frequency[Condition == "Control"],
        na.rm = TRUE
      ),
      
      Infected_median = median(
        Motif_frequency[Condition == "Infected"],
        na.rm = TRUE
      ),
      
      Log2_fold_change = log2(
        (Infected_median + 1e-7) /
          (Control_median + 1e-7)
      ),
      
      P_value = tryCatch(
        wilcox.test(
          Motif_frequency[Condition == "Infected"],
          Motif_frequency[Condition == "Control"],
          exact = FALSE
        )$p.value,
        error = function(e) NA_real_
      ),
      
      .groups = "drop"
    ) %>%
    dplyr::group_by(Tissue) %>%
    dplyr::mutate(
      Adjusted_P = p.adjust(
        P_value,
        method = "BH"
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(Adjusted_P, P_value)
}

differential_full_clonotype <- test_individual_motifs(
  motifs_full_clonotype_f
)

differential_full_abundance <- test_individual_motifs(
  motifs_full_abundance_f
)

differential_trimmed_clonotype <- test_individual_motifs(
  motifs_trimmed_clonotype_f
)

differential_trimmed_abundance <- test_individual_motifs(
  motifs_trimmed_abundance_f
)

## Inspect the strongest motifs
differential_trimmed_clonotype %>%
  dplyr::filter(P_value < 0.05) %>%
  print(n = 50)

differential_trimmed_abundance %>%
  dplyr::filter(P_value < 0.05) %>%
  print(n = 50)

## Motifs significant after FDR correction
differential_trimmed_clonotype %>%
  dplyr::filter(Adjusted_P < 0.05)

differential_trimmed_abundance %>%
  dplyr::filter(Adjusted_P < 0.05)

############################################################
## 16. Compare clonotype- and abundance-weighted results
############################################################

motif_comparison <- differential_trimmed_clonotype %>%
  dplyr::select(
    Tissue,
    Motif,
    Clonotype_log2FC = Log2_fold_change,
    Clonotype_P = P_value,
    Clonotype_FDR = Adjusted_P
  ) %>%
  dplyr::full_join(
    differential_trimmed_abundance %>%
      dplyr::select(
        Tissue,
        Motif,
        Abundance_log2FC = Log2_fold_change,
        Abundance_P = P_value,
        Abundance_FDR = Adjusted_P
      ),
    by = c("Tissue", "Motif")
  ) %>%
  dplyr::mutate(
    Same_direction = sign(Clonotype_log2FC) ==
      sign(Abundance_log2FC),
    
    Interpretation = dplyr::case_when(
      Clonotype_FDR < 0.05 &
        Abundance_FDR < 0.05 &
        Same_direction ~
        "Consistent compositional and expansion effect",
      
      Clonotype_FDR < 0.05 &
        (is.na(Abundance_FDR) | Abundance_FDR >= 0.05) ~
        "Primarily repertoire-composition effect",
      
      Abundance_FDR < 0.05 &
        (is.na(Clonotype_FDR) | Clonotype_FDR >= 0.05) ~
        "Primarily clonal-expansion effect",
      
      TRUE ~ "No FDR-significant effect"
    )
  ) %>%
  dplyr::arrange(
    pmin(
      Clonotype_FDR,
      Abundance_FDR,
      na.rm = TRUE
    )
  )

print(motif_comparison, n = 50)

############################################################
## 17. Plot the strongest altered motifs
############################################################

top_motifs <- differential_trimmed_abundance %>%
  dplyr::filter(!is.na(P_value)) %>%
  dplyr::group_by(Tissue) %>%
  dplyr::slice_min(
    order_by = P_value,
    n = 10,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup() %>%
  dplyr::pull(Motif) %>%
  unique()

top_motif_data <- motifs_trimmed_abundance_f %>%
  dplyr::filter(Motif %in% top_motifs) %>%
  tidyr::complete(
    nesting(
      Sample,
      Group,
      Tissue,
      Condition
    ),
    Motif = top_motifs,
    fill = list(
      Motif_count = 0,
      Motif_frequency = 0
    )
  )

top_motif_plot <- ggplot(
  top_motif_data,
  aes(
    x = Condition,
    y = Motif_frequency,
    colour = Condition
  )
) +
  geom_boxplot(
    aes(fill = Condition),
    width = 0.60,
    alpha = 0.25,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.10,
    size = 1.7
  ) +
  facet_grid(
    Tissue ~ Motif,
    scales = "free_y"
  ) +
  scale_colour_manual(
    values = c(
      "Control" = "#2C6DB2",
      "Infected" = "#C43C39"
    )
  ) +
  scale_fill_manual(
    values = c(
      "Control" = "#2C6DB2",
      "Infected" = "#C43C39"
    )
  ) +
  labs(
    title = "CDR3 motifs showing the strongest infection-associated changes",
    x = NULL,
    y = "Normalized motif frequency"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 12
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "none",
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.4
    )
  )

top_motif_plot

####End of the above motiff analysis
################################################################








############################################################
## 11. Convergent CDR3 similarity clusters
## Warning: can be slow if many clones; uses top abundant clones
############################################################

top_clones_for_network <- all_clones %>%
  group_by(CDR3.aa) %>%
  summarise(
    total_clones = sum(Clones, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(total_clones)) %>%
  slice_head(n = 500)

seqs <- top_clones_for_network$CDR3.aa

dist_mat <- stringdistmatrix(seqs, seqs, method = "lv")

edge_df <- which(dist_mat <= 2 & dist_mat > 0, arr.ind = TRUE) %>%
  as.data.frame() %>%
  filter(row < col) %>%
  mutate(
    from = seqs[row],
    to = seqs[col],
    distance = dist_mat[cbind(row, col)]
  ) %>%
  select(from, to, distance)

cdr3_graph <- graph_from_data_frame(edge_df, directed = FALSE)

plot(
  cdr3_graph,
  vertex.size = 4,
  vertex.label = NA,
  #main = "CDR3 amino-acid similarity Network"
  main = "F"
)

clusters <- components(cdr3_graph)

cluster_table <- data.frame(
  CDR3.aa = names(clusters$membership),
  Cluster = clusters$membership
) %>%
  left_join(top_clones_for_network, by = "CDR3.aa")

#View(cluster_table)

############################################################
## 12. Approximate lineage analysis
## Lineage definition: same V family + same J family + same CDR3 length
############################################################
all_clones_full <- bind_rows(
  lapply(names(imm_ds), function(s) {
    imm_ds[[s]] %>%
      select(
        CDR3.aa,
        CDR3.nt,
        Clones,
        Proportion,
        V.name,
        D.name,
        J.name
      ) %>%
      mutate(Sample = s)
  })
) %>%
  mutate(
    Sample_clean = gsub("\\.clones_IGH", "", Sample),
    Group = sub("_.*", "", Sample_clean),
    
    V_gene_no_allele = sub("\\*.*", "", V.name),
    J_gene_no_allele = sub("\\*.*", "", J.name),
    
    V_family = sub("-.*", "", V_gene_no_allele),
    J_family = sub("-.*", "", J_gene_no_allele),
    
    CDR3_length = nchar(CDR3.aa)
  )

##
lineage_df <- all_clones_full %>%
  mutate(
    LineageID = paste(
      V_family,
      J_family,
      CDR3_length,
      sep = "_"
    )
  )

lineage_summary <- lineage_df %>%
  group_by(Group, LineageID) %>%
  summarise(
    n_CDR3 = n_distinct(CDR3.aa),
    total_clones = sum(Clones, na.rm = TRUE),
    mean_CDR3_length = mean(CDR3_length, na.rm = TRUE),
    .groups = "drop"
  )

top_lineages <- lineage_summary %>%
  group_by(Group) %>%
  slice_max(total_clones, n = 20, with_ties = FALSE) %>%
  ungroup()

ggplot(top_lineages,
       aes(reorder(LineageID, total_clones), total_clones, fill = Group)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  theme_bw(base_size = 10) +
  labs(
    title = "Top 20 V-J-CDR3-Length Configration Classes",
    x = "V-J family-CDR3-length classes",
    y = "Total clone count"
  )









############################################################
## TRUE-LIKE BCR CLONAL LINEAGE RECONSTRUCTION
## Definition:
##   Same V gene/family
##   Same J gene/family
##   Similar CDR3.aa
##
## Input required:
##   imm_ds
############################################################

library(dplyr)
library(tidyr)
library(ggplot2)
library(stringdist)
library(igraph)
library(ggraph)
library(tidygraph)

############################################################
## 1. Build full clone table
############################################################

all_clones_full <- bind_rows(
  lapply(names(imm_ds), function(s) {
    imm_ds[[s]] %>%
      select(
        CDR3.aa,
        CDR3.nt,
        Clones,
        Proportion,
        V.name,
        J.name
      ) %>%
      mutate(Sample = s)
  })
) %>%
  mutate(
    Sample_clean = gsub("\\.clones_IGH", "", Sample),
    Group = sub("_.*", "", Sample_clean),
    Tissue = ifelse(grepl("^HK", Group), "HK", "Spleen"),
    Condition = ifelse(grepl("I$", Group), "Infected", "Control"),
    
    V_gene_no_allele = sub("\\*.*", "", V.name),
    J_gene_no_allele = sub("\\*.*", "", J.name),
    
    #V_family = sub("-.*", "", V_gene_no_allele),
    V_family = sub(
      "-.*$",
      "",
      sub("S[0-9]+$", "", V_gene_no_allele)
    ),
    
    #J_family = sub("-.*", "", J_gene_no_allele),
    J_family = sub(
      "-.*$",
      "",
      sub("T[0-9]+(?=D?$)", "", J_gene_no_allele, perl = TRUE)
    ),
    CDR3_length = nchar(CDR3.aa),
    
    Group = factor(Group, levels = c("HKC", "HKI", "SpC", "SpI")),
    Tissue = factor(Tissue, levels = c("HK", "Spleen")),
    Condition = factor(Condition, levels = c("Control", "Infected"))
  ) %>%
  filter(
    !is.na(CDR3.aa),
    !is.na(V_family),
    !is.na(J_family)
  )

############################################################
## 2. Collapse identical CDR3s within each sample
############################################################

clone_table <- all_clones_full %>%
  group_by(
    Sample,
    Group,
    Tissue,
    Condition,
    V_family,
    J_family,
    CDR3.aa,
    CDR3.nt,
    CDR3_length
  ) %>%
  summarise(
    Clones = sum(Clones, na.rm = TRUE),
    Proportion = sum(Proportion, na.rm = TRUE),
    .groups = "drop"
  )

############################################################
## 3. Define candidate lineage blocks
## Same V family + J family + similar CDR3 length
############################################################

clone_table <- clone_table %>%
  mutate(
    BlockID = paste(
      V_family,
      J_family,
      CDR3_length,
      sep = "_"
    )
  )

############################################################
## 4. Function to build lineages within each block
############################################################
build_lineages_one_block <- function(df, max_aa_distance = 1) {
  
  seqs <- unique(df$CDR3.aa)
  
  if (length(seqs) == 1) {
    df$LineageID <- paste0(df$BlockID[1], "_L1")
    return(df)
  }
  
  dmat <- stringdist::stringdistmatrix(
    seqs,
    seqs,
    method = "lv"
  )
  
  edges <- which(
    dmat <= max_aa_distance & dmat > 0,
    arr.ind = TRUE
  ) %>%
    as.data.frame() %>%
    filter(row < col)
  
  if (nrow(edges) == 0) {
    
    lineage_map <- data.frame(
      CDR3.aa = seqs,
      Component = seq_along(seqs)
    )
    
  } else {
    
    edge_df <- data.frame(
      from = seqs[edges$row],
      to = seqs[edges$col]
    )
    
    g <- igraph::graph_from_data_frame(
      edge_df,
      vertices = data.frame(name = seqs),
      directed = FALSE
    )
    
    comps <- igraph::components(g)
    
    lineage_map <- data.frame(
      CDR3.aa = names(comps$membership),
      Component = comps$membership
    )
  }
  
  lineage_map <- lineage_map %>%
    mutate(
      LineageID = paste0(df$BlockID[1], "_L", Component)
    ) %>%
    select(CDR3.aa, LineageID)
  
  df %>%
    left_join(lineage_map, by = "CDR3.aa")
}

############################################################
## 5. Build all lineages
## max_aa_distance = 1 is strict
## Try 2 for a more relaxed definition
############################################################

max_aa_distance <- 1

lineage_df <- clone_table %>%
  group_by(BlockID) %>%
  group_modify(~ build_lineages_one_block(.x, max_aa_distance)) %>%
  ungroup()

View(lineage_df)

############################################################
## 6. Lineage-level summary
############################################################
lineage_summary <- lineage_df %>%
  group_by(LineageID) %>%
  summarise(
    V_family = dplyr::first(V_family),
    J_family = dplyr::first(J_family),
    CDR3_length = dplyr::first(CDR3_length),
    
    n_CDR3_aa = n_distinct(CDR3.aa),
    n_CDR3_nt = n_distinct(CDR3.nt),
    n_samples = n_distinct(Sample),
    n_groups = n_distinct(Group),
    
    total_clones = sum(Clones, na.rm = TRUE),
    mean_clone_size = mean(Clones, na.rm = TRUE),
    max_clone_size = max(Clones, na.rm = TRUE),
    
    groups_present = paste(sort(unique(as.character(Group))), collapse = ";"),
    samples_present = paste(sort(unique(Sample)), collapse = ";"),
    
    .groups = "drop"
  ) %>%
  arrange(desc(total_clones))






View(lineage_summary)

############################################################
## 7. Sample-level lineage metrics
############################################################

sample_lineage_metrics <- lineage_df %>%
  group_by(Sample, Group, Tissue, Condition, LineageID) %>%
  summarise(
    lineage_clones = sum(Clones, na.rm = TRUE),
    n_CDR3_aa = n_distinct(CDR3.aa),
    n_CDR3_nt = n_distinct(CDR3.nt),
    .groups = "drop"
  ) %>%
  group_by(Sample, Group, Tissue, Condition) %>%
  summarise(
    n_lineages = n_distinct(LineageID),
    mean_lineage_size = mean(lineage_clones, na.rm = TRUE),
    median_lineage_size = median(lineage_clones, na.rm = TRUE),
    max_lineage_size = max(lineage_clones, na.rm = TRUE),
    
    mean_lineage_aa_diversity = mean(n_CDR3_aa, na.rm = TRUE),
    mean_lineage_nt_diversity = mean(n_CDR3_nt, na.rm = TRUE),
    
    expanded_lineages = sum(lineage_clones >= 10, na.rm = TRUE),
    
    .groups = "drop"
  )

View(sample_lineage_metrics)

############################################################
## 8. Compare lineage metrics across groups
############################################################

metrics_long <- sample_lineage_metrics %>%
  pivot_longer(
    cols = c(
      n_lineages,
      mean_lineage_size,
      median_lineage_size,
      max_lineage_size,
      mean_lineage_aa_diversity,
      mean_lineage_nt_diversity,
      expanded_lineages
    ),
    names_to = "Metric",
    values_to = "Value"
  )

p_lineage_metrics <- ggplot(
  metrics_long,
  aes(x = Group, y = Value, fill = Group)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 2.5) +
  facet_wrap(~ Metric, scales = "free_y", ncol = 2) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none"
  ) +
  labs(
    #title = "Clonal Lineage Architecture",
    title = "A",
    x = "",
    y = "Value"
  )

p_lineage_metrics


############################################################
## 8. Exact values underlying the lineage-metrics figure
############################################################

library(dplyr)
library(tidyr)

metric_columns <- c(
  "n_lineages",
  "mean_lineage_size",
  "median_lineage_size",
  "max_lineage_size",
  "mean_lineage_aa_diversity",
  "mean_lineage_nt_diversity",
  "expanded_lineages"
)

############################################################
## 8.1 Exact value for every sample
############################################################

lineage_exact_values <- sample_lineage_metrics %>%
  select(
    Sample,
    Group,
    all_of(metric_columns)
  ) %>%
  arrange(Group, Sample)

print(lineage_exact_values, n = Inf, width = Inf)

# Optional: open as a spreadsheet-style table in RStudio
View(lineage_exact_values)





############################################################
## 9. Statistics for lineage metrics
############################################################

lineage_metric_tests <- metrics_long %>%
  group_by(Metric) %>%
  summarise(
    kruskal_p = kruskal.test(Value ~ Group)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    padj = p.adjust(kruskal_p, method = "BH")
  )

lineage_metric_tests

pairwise_lineage_tests <- bind_rows(
  lapply(unique(metrics_long$Metric), function(m) {
    
    df <- metrics_long %>% filter(Metric == m)
    
    hk_p <- tryCatch(
      wilcox.test(
        Value ~ Group,
        data = df %>% filter(Group %in% c("HKC", "HKI")),
        exact = FALSE
      )$p.value,
      error = function(e) NA_real_
    )
    
    sp_p <- tryCatch(
      wilcox.test(
        Value ~ Group,
        data = df %>% filter(Group %in% c("SpC", "SpI")),
        exact = FALSE
      )$p.value,
      error = function(e) NA_real_
    )
    
    data.frame(
      Metric = m,
      HKC_vs_HKI_p = hk_p,
      SpC_vs_SpI_p = sp_p
    )
  })
) %>%
  mutate(
    HKC_vs_HKI_padj = p.adjust(HKC_vs_HKI_p, method = "BH"),
    SpC_vs_SpI_padj = p.adjust(SpC_vs_SpI_p, method = "BH")
  )

pairwise_lineage_tests

############################################################
## 10. Identify infection-associated lineages
############################################################

infected_lineages <- lineage_df %>%
  filter(Condition == "Infected") %>%
  pull(LineageID) %>%
  unique()

control_lineages <- lineage_df %>%
  filter(Condition == "Control") %>%
  pull(LineageID) %>%
  unique()

infection_specific_lineages <- setdiff(
  infected_lineages,
  control_lineages
)

control_specific_lineages <- setdiff(
  control_lineages,
  infected_lineages
)

shared_lineages <- intersect(
  infected_lineages,
  control_lineages
)

lineage_summary <- lineage_summary %>%
  mutate(
    Lineage_category = case_when(
      LineageID %in% infection_specific_lineages ~ "Infection-specific",
      LineageID %in% control_specific_lineages ~ "Control-specific",
      LineageID %in% shared_lineages ~ "Shared",
      TRUE ~ "Private"
    )
  )

lineage_category_counts <- lineage_summary %>%
  count(Lineage_category)

lineage_category_counts

ggplot(
  lineage_category_counts,
  aes(x = Lineage_category, y = n, fill = Lineage_category)
) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n), vjust = -0.4, size = 4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme_bw(base_size = 13) +
  theme(
    legend.position = "none",
    panel.grid = element_blank()
    ) +
  labs(
    #title = "Lineage Categories",
    title = "B",
    x = "",
    y = "Number of lineages"
  )

############################################################
## 11. Top expanded lineages
############################################################

top_lineages <- lineage_summary %>%
  slice_max(total_clones, n = 20)

ggplot(
  top_lineages,
  aes(
    x = reorder(LineageID, total_clones),
    y = total_clones,
    fill = Lineage_category
  )
) +
  geom_col() +
  coord_flip() +
  theme_bw(base_size = 11) +
  labs(
    title = "Top 20 Expanded BCR Lineages",
    x = "Lineage",
    y = "Total clone count"
  )

############################################################
## 12. Build lineage trees / networks
## For the top infection-specific lineages
############################################################

build_lineage_graph <- function(lineage_id) {
  
  df <- lineage_df %>%
    filter(LineageID == lineage_id) %>%
    group_by(CDR3.aa, Group, Tissue, Condition) %>%
    summarise(
      Clones = sum(Clones, na.rm = TRUE),
      .groups = "drop"
    )
  
  seqs <- df$CDR3.aa
  
  if (length(seqs) < 2) return(NULL)
  
  dmat <- stringdistmatrix(seqs, seqs, method = "lv")
  
  g_full <- graph_from_adjacency_matrix(
    as.matrix(dmat),
    mode = "undirected",
    weighted = TRUE,
    diag = FALSE
  )
  
  mst_g <- mst(g_full)
  
  V(mst_g)$name <- seqs
  
  node_meta <- df %>%
    select(CDR3.aa, Group, Tissue, Condition, Clones)
  
  V(mst_g)$Group <- node_meta$Group[
    match(V(mst_g)$name, node_meta$CDR3.aa)
  ]
  
  V(mst_g)$Condition <- node_meta$Condition[
    match(V(mst_g)$name, node_meta$CDR3.aa)
  ]
  
  V(mst_g)$Clones <- node_meta$Clones[
    match(V(mst_g)$name, node_meta$CDR3.aa)
  ]
  
  mst_g
}

top_infection_lineages <- lineage_summary %>%
  filter(Lineage_category == "Infection-specific") %>%
  slice_max(total_clones, n = 6) %>%
  pull(LineageID)

top_infection_lineages

############################################################
## 13. Plot lineage networks
############################################################
#install.packages(
 # c("ggraph", "tidygraph"),
 # repos = "https://cloud.r-project.org"
#)

library(ggraph)
library(tidygraph)


for (lin in top_infection_lineages) {
  
  g <- build_lineage_graph(lin)
  
  if (is.null(g)) next
  
  p <- ggraph(g, layout = "fr") +
    geom_edge_link(alpha = 0.5) +
    geom_node_point(
      aes(
        color = Group,
        size = Clones
      ),
      alpha = 0.9
    ) +
    theme_void() +
    labs(
      #title = paste("Lineage tree:", lin)
      title = paste("D")
    )
  
  print(p)
  
  ggsave(
    paste0("Lineage_tree_", gsub("[^A-Za-z0-9]", "_", lin), ".png"),
    p,
    width = 7,
    height = 6,
    dpi = 300
  )
}

############################################################
## 14. Network topology metrics per lineage
############################################################

lineage_network_metrics <- bind_rows(
  lapply(unique(lineage_df$LineageID), function(lin) {
    
    g <- build_lineage_graph(lin)
    
    if (is.null(g)) {
      return(
        data.frame(
          LineageID = lin,
          n_nodes = 1,
          n_edges = 0,
          mean_degree = 0,
          max_degree = 0,
          diameter = 0
        )
      )
    }
    
    data.frame(
      LineageID = lin,
      n_nodes = vcount(g),
      n_edges = ecount(g),
      mean_degree = mean(degree(g)),
      max_degree = max(degree(g)),
      diameter = diameter(g, weights = NA)
    )
  })
) %>%
  left_join(
    lineage_summary %>%
      select(
        LineageID,
        Lineage_category,
        total_clones,
        n_samples,
        groups_present
      ),
    by = "LineageID"
  )

View(lineage_network_metrics)

############################################################
## 15. Compare topology by lineage category
############################################################

network_long <- lineage_network_metrics %>%
  pivot_longer(
    cols = c(
      n_nodes,
      n_edges,
      mean_degree,
      max_degree,
      diameter,
      total_clones,
      n_samples
    ),
    names_to = "Metric",
    values_to = "Value"
  )

ggplot(
  network_long,
  aes(
    x = Lineage_category,
    y = Value,
    fill = Lineage_category
  )
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, alpha = 0.5) +
  facet_wrap(~ Metric, scales = "free_y", ncol = 2) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1),
    legend.position = "none"
  ) +
  labs(
    #title = "Lineage Network Topology",
    title = "E",
    x = "",
    y = "Value"
  )

############################################################
##

#######################################################NEW
###New - lineage tree for top expanded 5 BCR
############################################################
## Top 5 most expanded BCR lineages
## Expansion defined by total clone abundance
############################################################

library(dplyr)
library(igraph)
library(stringdist)
library(ggraph)
library(tidygraph)
library(ggplot2)

############################################################
## 1. Build one lineage network
############################################################

build_lineage_graph <- function(lineage_id) {
  
  lineage_raw <- lineage_df %>%
    filter(LineageID == lineage_id) %>%
    filter(
      !is.na(CDR3.aa),
      CDR3.aa != "",
      !is.na(Clones)
    )
  
  if (nrow(lineage_raw) == 0) {
    return(NULL)
  }
  
  ## One node per unique CDR3 sequence
  ## Node colour is assigned from the group contributing
  ## the greatest clone abundance for that CDR3.
  node_meta <- lineage_raw %>%
    group_by(CDR3.aa, Group, Tissue, Condition) %>%
    summarise(
      group_clones = sum(Clones, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(CDR3.aa) %>%
    arrange(desc(group_clones), .by_group = TRUE) %>%
    summarise(
      Clones = sum(group_clones, na.rm = TRUE),
      
      Dominant_group = dplyr::first(Group),
      Dominant_tissue = dplyr::first(Tissue),
      Dominant_condition = dplyr::first(Condition),
      
      Groups_present = paste(
        sort(unique(as.character(Group))),
        collapse = ";"
      ),
      
      n_groups = n_distinct(Group),
      
      .groups = "drop"
    ) %>%
    mutate(
      Node_group = ifelse(
        n_groups > 1,
        "Shared across groups",
        as.character(Dominant_group)
      )
    )
  
  seqs <- node_meta$CDR3.aa
  
  if (length(seqs) < 2) {
    return(NULL)
  }
  
  ##########################################################
  ## Pairwise amino-acid Levenshtein distances
  ##########################################################
  
  dmat <- stringdistmatrix(
    seqs,
    seqs,
    method = "lv"
  )
  
  rownames(dmat) <- seqs
  colnames(dmat) <- seqs
  
  ##########################################################
  ## Complete weighted graph followed by MST
  ##########################################################
  
  g_full <- graph_from_adjacency_matrix(
    as.matrix(dmat),
    mode = "undirected",
    weighted = TRUE,
    diag = FALSE
  )
  
  mst_g <- mst(
    g_full,
    weights = E(g_full)$weight
  )
  
  ##########################################################
  ## Add node metadata
  ##########################################################
  
  V(mst_g)$name <- seqs
  
  idx <- match(
    V(mst_g)$name,
    node_meta$CDR3.aa
  )
  
  V(mst_g)$Clones <- node_meta$Clones[idx]
  V(mst_g)$Group <- node_meta$Node_group[idx]
  V(mst_g)$Dominant_group <- node_meta$Dominant_group[idx]
  V(mst_g)$Tissue <- node_meta$Dominant_tissue[idx]
  V(mst_g)$Condition <- node_meta$Dominant_condition[idx]
  V(mst_g)$Groups_present <- node_meta$Groups_present[idx]
  
  mst_g
}

############################################################
## 2. Identify the five most expanded lineages
############################################################
## This ranks all lineages, irrespective of whether they are
## shared, infection-specific, or control-specific.

top_expanded_lineages <- lineage_summary %>%
  filter(
    !is.na(LineageID),
    !is.na(total_clones)
  ) %>%
  arrange(desc(total_clones)) %>%
  slice_head(n = 5) %>%
  pull(LineageID)

top_expanded_lineages

## Optional summary table
top_expanded_lineage_summary <- lineage_summary %>%
  filter(LineageID %in% top_expanded_lineages) %>%
  arrange(desc(total_clones))

print(top_expanded_lineage_summary)

write.csv(
  top_expanded_lineage_summary,
  "Top_5_expanded_lineages_summary.csv",
  row.names = FALSE
)

############################################################
## 3. Plot the five lineage networks separately
############################################################

top_lineage_plots <- list()

for (lin in top_expanded_lineages) {
  
  g <- build_lineage_graph(lin)
  
  if (is.null(g)) {
    message(
      "Skipping ", lin,
      ": fewer than two unique CDR3 sequences."
    )
    next
  }
  
  lineage_total <- lineage_summary %>%
    filter(LineageID == lin) %>%
    pull(total_clones)
  
  lineage_category <- lineage_summary %>%
    filter(LineageID == lin) %>%
    pull(Lineage_category)
  
  p <- ggraph(
    g,
    layout = "fr"
  ) +
    geom_edge_link(
      aes(
        width = 1 / weight
      ),
      alpha = 0.45
    ) +
    geom_node_point(
      aes(
        color = Group,
        size = Clones
      ),
      alpha = 0.90
    ) +
    scale_edge_width(
      range = c(0.2, 1.3),
      guide = "none"
    ) +
    scale_size_continuous(
      range = c(3, 14)
    ) +
    theme_void(base_size = 13) +
    labs(
      title = paste(
        #"Expanded BCR lineage:",
        "C"
        #lin
     # ),
      #subtitle = paste0(
        #"Total clone abundance = ",
        #lineage_total,
        #"; category = ",
        #lineage_category
      ),
      color = "Group",
      size = "Clone abundance"
    ) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold")
    )
  
  print(p)
  
  top_lineage_plots[[lin]] <- p
  
  ggsave(
    filename = paste0(
      "Top_expanded_lineage_",
      gsub("[^A-Za-z0-9]", "_", lin),
      ".png"
    ),
    plot = p,
    width = 8,
    height = 6.5,
    dpi = 300
  )
}

############################################################
## 4. Optional: combine the five trees into one figure
############################################################

if (!requireNamespace("patchwork", quietly = TRUE)) {
  install.packages("patchwork")
}

library(patchwork)

if (length(top_lineage_plots) > 0) {
  
  p_top5_combined <- wrap_plots(
    top_lineage_plots,
    ncol = 2,
    guides = "collect"
  ) +
    plot_annotation(
      title = "Five most expanded BCR lineages",
      subtitle = paste(
        "Node size represents clone abundance;",
        "node colour represents group origin"
      )
    ) &
    theme(
      legend.position = "bottom"
    )
  
  print(p_top5_combined)
  
  ggsave(
    "Top_5_expanded_BCR_lineages_combined.png",
    p_top5_combined,
    width = 15,
    height = 17,
    dpi = 300
  )
}

############################################################
## 5. Network metrics for only the top five lineages
############################################################

top5_lineage_network_metrics <- bind_rows(
  lapply(
    top_expanded_lineages,
    function(lin) {
      
      g <- build_lineage_graph(lin)
      
      if (is.null(g)) {
        return(
          data.frame(
            LineageID = lin,
            n_nodes = 1,
            n_edges = 0,
            mean_degree = 0,
            max_degree = 0,
            diameter = 0,
            mean_edge_distance = NA_real_
          )
        )
      }
      
      data.frame(
        LineageID = lin,
        n_nodes = vcount(g),
        n_edges = ecount(g),
        mean_degree = mean(degree(g)),
        max_degree = max(degree(g)),
        diameter = diameter(
          g,
          weights = NA
        ),
        mean_edge_distance = mean(
          E(g)$weight,
          na.rm = TRUE
        )
      )
    }
  )
) %>%
  left_join(
    lineage_summary %>%
      select(
        LineageID,
        Lineage_category,
        total_clones,
        n_samples,
        groups_present
      ),
    by = "LineageID"
  ) %>%
  arrange(desc(total_clones))

print(top5_lineage_network_metrics)

write.csv(
  top5_lineage_network_metrics,
  "Top_5_expanded_lineage_network_metrics.csv",
  row.names = FALSE
)




