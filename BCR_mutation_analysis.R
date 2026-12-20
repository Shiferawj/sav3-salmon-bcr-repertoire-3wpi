#!/usr/bin/env Rscript
# SHM analysis from MiXCR germline alignments (output of 01_export_mutations.sh).
# Usage: Rscript 02_shm_from_mixcr.R <samples.tsv> <out_dir> [public_categories.csv]
#   samples.tsv: sample, group, tissue, condition, file, and optionally fish
#   public_categories.csv: CDR3.aa, Public_category (optional, otherwise computed below)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
})

#args <- commandArgs(TRUE)
args <- c(
  "C:/Users/sje054/OneDrive - UiT Office 365/BCR/SHM_results/analysis/samples.tsv",
  "C:/Users/sje054/OneDrive - UiT Office 365/BCR/SHM_results/analysis/shm_out_rstudio"
)
if (length(args) < 2) stop("Usage: Rscript 02_shm_from_mixcr.R <samples.tsv> <out_dir> [public_categories.csv]")
out <- args[2]
pt <- file.path(out, "plot_tables")
dir.create(pt, showWarnings = FALSE, recursive = TRUE)

regions <- c("FR1", "CDR1", "FR2", "CDR2", "FR3")
cdrs <- c("CDR1", "CDR2")
transitions <- c("A>G", "G>A", "C>T", "T>C")

# a substitution is treated as a germline allele if seen in >= 3 clonotypes,
# >= 2 fish and >= 20% of clonotypes of that V gene covering the region
allele_min_clonotypes <- 3
allele_min_fish <- 2
allele_min_fraction <- 0.20

# clonotypes below this V identity are mostly reads from genes or alleles missing in the reference
min_v_identity <- 0.95

# regions used for the clonotype-level analyses (Fig 8C-F); a clonotype must cover all of them
burden_regions <- c("CDR1", "CDR2")
expanded_min_reads <- 10

sheet <- read_tsv(args[1], show_col_types = FALSE)
if (!"fish" %in% names(sheet)) sheet$fish <- sheet$sample

# ---- read data ----
raw <- bind_rows(lapply(seq_len(nrow(sheet)), function(i) {
  s <- sheet[i, ]
  read_tsv(s$file, col_types = cols(.default = col_character()), na = character(), progress = FALSE) %>%
    mutate(Sample = s$sample, Group = s$group, Tissue = s$tissue, Condition = s$condition, Fish = s$fish)
}))
not_covered <- function(x) x %in% c("", "region_not_covered")

clones <- raw %>%
  transmute(Sample, Group, Tissue, Condition, Fish,
            cloneId = as.integer(cloneId), Clones = as.numeric(readCount),
            V = sub("\\(.*", "", bestVHit), CDR3.aa = aaSeqCDR3,
            vIdentity = suppressWarnings(as.numeric(vBestIdentityPercent)))
for (r in regions) {
  L <- raw[[paste0("nLength", r)]]
  clones[[paste0("cov_", r)]] <- !not_covered(L)
  clones[[paste0("len_", r)]] <- ifelse(not_covered(L), 0L, suppressWarnings(as.integer(L)))
}
clones <- clones %>%
  mutate(covered_nt = len_FR1 + len_CDR1 + len_FR2 + len_CDR2 + len_FR3,
         cov_CDR2_FR3 = cov_CDR2 & cov_FR3,
         len_CDR2_FR3 = len_CDR2 + len_FR3,
         V_family = sub("-.*", "", sub("\\*.*", "", V)),
         full_rank = ave(-Clones, Sample, FUN = function(x) rank(x, ties.method = "first")))
clones$cov_burden <- Reduce(`&`, lapply(burden_regions, function(r) clones[[paste0("cov_", r)]]))
clones$len_burden <- Reduce(`+`, lapply(burden_regions, function(r) clones[[paste0("len_", r)]]))

# ---- V identity filter ----
low_identity <- clones %>% filter(covered_nt > 0, !is.na(vIdentity), vIdentity < min_v_identity)
clones <- clones %>% anti_join(low_identity, by = c("Sample", "cloneId"))

# ---- substitutions ----
# mutationsDetailed entries look like "SC54A:SQ18K:SQ18K"; empty 2nd field = silent
subs <- bind_rows(lapply(regions, function(r) {
  tibble(Sample = raw$Sample, cloneId = as.integer(raw$cloneId), region = r,
         covered = !not_covered(raw[[paste0("nLength", r)]]),
         m = raw[[paste0("mutationsDetailedIn", r)]])
})) %>%
  filter(covered, m != "") %>%
  select(-covered) %>%
  separate_rows(m, sep = ",") %>%
  filter(m != "")
parts <- str_split_fixed(subs$m, ":", 3)
nt <- str_match(parts[, 1], "^S([ACGTN])(\\d+)([ACGTN])$")
subs <- subs %>%
  mutate(frm = nt[, 2], pos = as.integer(nt[, 3]), to = nt[, 4], aa = parts[, 2]) %>%
  filter(!is.na(frm), frm != "N", to != "N") %>%
  mutate(Mutation = paste0(frm, ">", to),
         transition = Mutation %in% transitions,
         kind = case_when(str_detect(aa, "[X*]") ~ "other", aa != "" ~ "R", TRUE ~ "S")) %>%
  select(-m) %>%
  inner_join(clones %>% select(Sample, cloneId, Group, Fish, V, Clones), by = c("Sample", "cloneId"))

# ---- remove germline alleles ----
key <- c("V", "region", "pos", "frm", "to")
n_cov <- bind_rows(lapply(regions, function(r)
  clones %>% filter(.data[[paste0("cov_", r)]]) %>% count(V, name = "n_cov") %>% mutate(region = r)))
recurrent <- subs %>%
  group_by(across(all_of(key))) %>%
  summarise(n_clonotypes = n(), n_fish = n_distinct(Fish), .groups = "drop") %>%
  left_join(n_cov, by = c("V", "region")) %>%
  mutate(frac = n_clonotypes / n_cov,
         likely_allele = n_clonotypes >= allele_min_clonotypes & n_fish >= allele_min_fish &
           frac >= allele_min_fraction) %>%
  arrange(desc(n_clonotypes))
subs <- subs %>% left_join(recurrent %>% select(all_of(key), likely_allele), by = key)
shm <- subs %>% filter(!likely_allele)

# ---- per clonotype ----
pc <- shm %>%
  group_by(Sample, cloneId) %>%
  summarise(subs = n(),
            R_cdr = sum(kind == "R" & region %in% cdrs),
            S_cdr = sum(kind == "S" & region %in% cdrs),
            .groups = "drop")
pr <- shm %>%
  count(Sample, cloneId, region) %>%
  pivot_wider(names_from = region, values_from = n, names_prefix = "subs_", values_fill = 0)
pa <- subs %>% count(Sample, cloneId, name = "subs_including_alleles")
clones <- clones %>%
  left_join(pc, by = c("Sample", "cloneId")) %>%
  left_join(pr, by = c("Sample", "cloneId")) %>%
  left_join(pa, by = c("Sample", "cloneId"))
for (c in c("subs", "R_cdr", "S_cdr", "subs_including_alleles", paste0("subs_", regions))) {
  if (!c %in% names(clones)) clones[[c]] <- 0L
  clones[[c]] <- as.integer(coalesce(as.numeric(clones[[c]]), 0))
}
clones$subs_burden <- Reduce(`+`, lapply(burden_regions, function(r) clones[[paste0("subs_", r)]]))
clones <- clones %>%
  mutate(subs_CDR2_FR3 = subs_CDR2 + subs_FR3,
         mutation_freq = ifelse(covered_nt > 0, subs / covered_nt, NA_real_),
         mutation_freq_CDR2_FR3 = ifelse(cov_CDR2_FR3, subs_CDR2_FR3 / len_CDR2_FR3, NA_real_),
         CDR_RS_ratio = R_cdr / (S_cdr + 1))

# ---- public categories ----
if (length(args) >= 3) {
  pub <- read_csv(args[3], show_col_types = FALSE) %>% distinct(CDR3.aa, Public_category)
  clones <- clones %>%
    left_join(pub, by = "CDR3.aa") %>%
    mutate(Public_category = coalesce(Public_category, "Other/private"))
} else {
  public_in <- function(g) clones %>%
    filter(Group %in% g) %>%
    group_by(Group, CDR3.aa) %>%
    summarise(n = n_distinct(Sample), .groups = "drop") %>%
    filter(n >= 2) %>%
    pull(CDR3.aa) %>%
    unique()
  inf_pub <- public_in(c("HKI", "SpI"))
  ctl_pub <- public_in(c("HKC", "SpC"))
  clones <- clones %>% mutate(Public_category = case_when(
    CDR3.aa %in% inf_pub & !CDR3.aa %in% ctl_pub ~ "Infection-specific public",
    CDR3.aa %in% ctl_pub & !CDR3.aa %in% inf_pub ~ "Control-specific public",
    CDR3.aa %in% inf_pub & CDR3.aa %in% ctl_pub ~ "Shared public",
    TRUE ~ "Other/private"))
}

write_tsv(clones, file.path(out, "shm_per_clonotype.tsv"))
write_tsv(subs, file.path(out, "shm_substitutions.tsv"))
write_tsv(recurrent, file.path(out, "recurrent_substitutions.tsv"))
write_tsv(low_identity %>% select(Sample, Group, cloneId, Clones, V, CDR3.aa, vIdentity, covered_nt),
          file.path(out, "removed_low_identity_clonotypes.tsv"))

# ---- per sample ----
per_sample <- clones %>%
  group_by(Sample, Group) %>%
  summarise(
    clonotypes = n(),
    reads = sum(Clones),
    clonotypes_with_V_coverage = sum(covered_nt > 0),
    clonotypes_CDR2_FR3 = sum(cov_CDR2_FR3),
    clonotypes_CDR1_CDR2 = sum(cov_CDR1 & cov_CDR2),
    median_vIdentity = median(vIdentity, na.rm = TRUE),
    mutation_freq_FR1_FR3 = sum((subs * Clones)[covered_nt > 0]) / sum((covered_nt * Clones)[covered_nt > 0]),
    mutation_freq_FR1_FR3_including_alleles = sum((subs_including_alleles * Clones)[covered_nt > 0]) /
      sum((covered_nt * Clones)[covered_nt > 0]),
    mutation_freq_CDR2_FR3 = sum((subs_CDR2_FR3 * Clones)[cov_CDR2_FR3]) / sum((len_CDR2_FR3 * Clones)[cov_CDR2_FR3]),
    frac_clonotypes_unmutated = mean(subs[covered_nt > 0] == 0),
    .groups = "drop") %>%
  left_join(shm %>%
              group_by(Sample) %>%
              summarise(transition_fraction = sum(transition * Clones) / sum(Clones),
                        CDR_R_over_S1 = sum((kind == "R" & region %in% cdrs) * Clones) /
                          (sum((kind == "S" & region %in% cdrs) * Clones) + 1)),
            by = "Sample") %>%
  left_join(low_identity %>% count(Sample, name = "clonotypes_removed_low_identity"), by = "Sample") %>%
  mutate(clonotypes_removed_low_identity = coalesce(clonotypes_removed_low_identity, 0L))
write_tsv(per_sample, file.path(out, "shm_per_sample.tsv"))
print(as.data.frame(per_sample %>% mutate(across(where(is.double), ~ signif(.x, 3)))), row.names = FALSE)

# ---- tables for figures ----
Vc <- clones %>% filter(covered_nt > 0)

# Fig 7A
Vc %>%
  group_by(Sample, Group) %>%
  summarise(total_mutations = sum(subs * Clones), total_compared_nt = sum(covered_nt * Clones), .groups = "drop") %>%
  mutate(overall_mutation_freq = total_mutations / total_compared_nt) %>%
  write_csv(file.path(pt, "sample_shm.csv"))

# Fig 7B
Vc %>%
  group_by(Sample, Group, V_family) %>%
  summarise(total_mutations = sum(subs * Clones), total_compared_nt = sum(covered_nt * Clones),
            total_clones = sum(Clones), .groups = "drop") %>%
  filter(total_compared_nt > 0) %>%
  mutate(mutation_freq = total_mutations / total_compared_nt) %>%
  write_csv(file.path(pt, "v_family_shm.csv"))

# Fig 7C, 7D
shm %>%
  group_by(Group, Mutation) %>%
  summarise(weighted_count = sum(Clones), raw_count = n(), .groups = "drop") %>%
  write_csv(file.path(pt, "mutation_spectrum_summary.csv"))

# Fig 7F
Vc %>%
  filter(Public_category != "Other/private") %>%
  select(Sample, Group, CDR3.aa, Public_category, Clones, subs, covered_nt, mutation_freq) %>%
  write_csv(file.path(pt, "shm_clone_category.csv"))

# Fig 8A, 8B: clonotypes covering CDR1 and CDR2
covC <- clones %>% filter(cov_CDR1, cov_CDR2)
cdr <- shm %>%
  filter(region %in% cdrs) %>%
  inner_join(covC %>% select(Sample, cloneId, Public_category, V_family), by = c("Sample", "cloneId"))
rs_table <- function(keys) {
  covC %>%
    distinct(across(all_of(keys))) %>%
    left_join(cdr %>%
                group_by(across(all_of(keys))) %>%
                summarise(total_R = sum((kind == "R") * Clones), total_S = sum((kind == "S") * Clones),
                          .groups = "drop"),
              by = keys) %>%
    mutate(total_R = coalesce(total_R, 0), total_S = coalesce(total_S, 0),
           CDR_RS_ratio = total_R / (total_S + 1))
}
write_csv(rs_table(c("Sample", "Group", "Public_category")), file.path(pt, "public_cdr_rs.csv"))
write_csv(rs_table(c("Sample", "Group", "V_family")), file.path(pt, "vfamily_cdr_rs.csv"))

# Fig 8C-F: substitutions counted in burden_regions, in clonotypes covering them
clone_shm <- clones %>%
  filter(cov_burden) %>%
  transmute(Sample, Group, Tissue, Condition, CDR3.aa, V, V_family, Clones, full_rank,
            total_mutations = subs_burden, R_cdr, S_cdr, CDR_RS_ratio,
            expanded = Clones >= expanded_min_reads)
write_csv(clone_shm, file.path(pt, "clone_shm.csv"))

# Fig 7E
shm %>%
  left_join(clones %>% select(Sample, cloneId, V_family), by = c("Sample", "cloneId")) %>%
  group_by(Group, V_family, Mutation) %>%
  summarise(weighted_count = sum(Clones), raw_count = n(), .groups = "drop") %>%
  write_csv(file.path(pt, "spectrum_by_vfamily.csv"))

# infection-specific public clonotypes by V family (supplementary)
Vc %>%
  filter(Public_category == "Infection-specific public") %>%
  select(Sample, Group, CDR3.aa, V_family, Clones, subs, covered_nt, mutation_freq) %>%
  write_csv(file.path(pt, "infection_public_by_vfamily.csv"))

# ---- statistics ----
stats <- list()
add <- function(figure, comparison, test, statistic, p, note = "")
  stats[[length(stats) + 1]] <<- tibble(figure, comparison, test, statistic = signif(statistic, 4), p = signif(p, 4), note)
kw <- function(x, g) { k <- kruskal.test(x, factor(g)); c(unname(k$statistic), k$p.value) }

k <- kw(per_sample$mutation_freq_FR1_FR3, per_sample$Group)
add("7A", "mutation frequency, four groups", "Kruskal-Wallis", k[1], k[2], "one value per sample")
k <- kw(per_sample$transition_fraction, per_sample$Group)
add("7D", "transition fraction, four groups", "Kruskal-Wallis", k[1], k[2], "one value per sample")
e7 <- Vc %>% filter(Public_category != "Other/private")
if (n_distinct(e7$Public_category) > 1) {
  k <- kw(e7$mutation_freq, e7$Public_category)
  add("7F", "mutation frequency, public categories", "Kruskal-Wallis", k[1], k[2], "clonotypes as observations")
}
rs_pub <- rs_table(c("Sample", "Group", "Public_category"))
k <- kw(rs_pub$CDR_RS_ratio, rs_pub$Public_category)
add("8A", "CDR1-CDR2 R/S, four categories", "Kruskal-Wallis", k[1], k[2], "one value per sample and category")
two <- rs_pub %>% filter(Public_category %in% c("Control-specific public", "Infection-specific public"))
if (n_distinct(two$Public_category) == 2) {
  w <- suppressWarnings(wilcox.test(CDR_RS_ratio ~ Public_category, data = two))
  add("8A", "control-specific vs infection-specific public", "Wilcoxon", unname(w$statistic), w$p.value)
}

cs <- clone_shm %>%
  mutate(lx = log10(Clones + 1), ly = log10(total_mutations + 1),
         rank_class = cut(full_rank, c(0, 10, 100, 1000, Inf), labels = c("1-10", "11-100", "101-1000", ">1000")))
slopes <- cs %>%
  group_by(Group) %>%
  group_modify(~ {
    m <- lm(ly ~ lx, data = .x)
    ci <- confint(m)["lx", ]
    sp <- suppressWarnings(cor.test(.x$Clones, .x$total_mutations, method = "spearman"))
    tibble(n_clonotypes = nrow(.x), slope = coef(m)[["lx"]], ci_low = ci[[1]], ci_high = ci[[2]],
           slope_p = summary(m)$coefficients["lx", 4], spearman_rho = unname(sp$estimate), spearman_p = sp$p.value)
  }) %>%
  ungroup()
write_tsv(slopes, file.path(out, "fig8C_slopes.tsv"))
for (i in seq_len(nrow(slopes)))
  add("8C", paste0(slopes$Group[i], ": abundance vs burden"), "Spearman", slopes$spearman_rho[i], slopes$spearman_p[i],
      sprintf("lm slope %.3f (95%% CI %.3f to %.3f), n = %d", slopes$slope[i], slopes$ci_low[i], slopes$ci_high[i],
              slopes$n_clonotypes[i]))
for (t in unique(cs$Tissue)) {
  co <- summary(lm(ly ~ lx * Condition, data = cs %>% filter(Tissue == t)))$coefficients
  r <- grep(":", rownames(co))
  add("8C", paste0(t, ": slope, control vs infected"), "lm interaction", co[r, 1], co[r, 4])
}
exp_tests <- cs %>%
  group_by(Group) %>%
  group_modify(~ {
    if (n_distinct(.x$expanded) < 2) return(tibble())
    a <- suppressWarnings(wilcox.test(total_mutations ~ expanded, data = .x))
    b <- suppressWarnings(wilcox.test(CDR_RS_ratio ~ expanded, data = .x))
    tibble(n_expanded = sum(.x$expanded), n_other = sum(!.x$expanded),
           burden_W = unname(a$statistic), burden_p = a$p.value, rs_W = unname(b$statistic), rs_p = b$p.value)
  }) %>%
  ungroup() %>%
  mutate(burden_p_adj = p.adjust(burden_p, "BH"), rs_p_adj = p.adjust(rs_p, "BH"))
write_tsv(exp_tests, file.path(out, "expanded_vs_other.tsv"))
for (i in seq_len(nrow(exp_tests))) {
  n <- sprintf("expanded n = %d, other n = %d", exp_tests$n_expanded[i], exp_tests$n_other[i])
  add("8C-D", paste0(exp_tests$Group[i], ": burden, expanded vs other"), "Wilcoxon, BH over groups",
      exp_tests$burden_W[i], exp_tests$burden_p_adj[i], n)
  add("8E", paste0(exp_tests$Group[i], ": R/S, expanded vs other"), "Wilcoxon, BH over groups",
      exp_tests$rs_W[i], exp_tests$rs_p_adj[i], n)
}
for (g in unique(cs$Group)) {
  x <- cs %>% filter(Group == g)
  k <- kw(x$total_mutations, x$rank_class)
  add("8D", paste0(g, ": burden across rank classes"), "Kruskal-Wallis", k[1], k[2])
  k <- kw(x$CDR_RS_ratio, x$rank_class)
  add("8E", paste0(g, ": R/S across rank classes"), "Kruskal-Wallis", k[1], k[2])
}
stats <- bind_rows(stats)
write_tsv(stats, file.path(out, "shm_stats.tsv"))
print(as.data.frame(stats), row.names = FALSE)

cat("clonotypes removed, V identity <", min_v_identity, ":", nrow(low_identity), "\n")
cat("substitutions removed as alleles:", sum(subs$likely_allele), "of", nrow(subs), "\n")
cat("clonotypes covering", paste(burden_regions, collapse = "+"), ":", nrow(clone_shm), "of", nrow(clones), "\n")
