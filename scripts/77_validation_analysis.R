# 77_validation_analysis.R
# Compute inter-reviewer agreement, rule-based consensus, weighted filter performance, and taxon breakdown sheets.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(tidyr)
  library(purrr)
  library(here)
})

candidate_paths <- c(
  file.path(dirname(here::here()), "Data", "00_config.R"),
  here::here("Data", "00_config.R"),
  here::here("00_config.R"),
  "00_config.R"
)
config_path <- candidate_paths[file.exists(candidate_paths)][1]
if (is.na(config_path)) stop("Cannot locate 00_config.R.")
source(config_path)

REVIEWER_FILES <- c(
  Aya    = "Validation_review_sheet_Aya.csv",
  Shimaa = "Validation_review_sheet_Shimaa.csv"
)
VALID_CODES <- c("F", "A", "R", "W", "H", "O", "U")
TARGETS <- list(
  explicit_aquaculture   = "F",
  aquatic_animal_related = c("F", "A"),
  any_seafood_or_aquatic = c("F", "A", "R")
)
B_BOOT  <- 2000L
N_AUDIT <- 100L

ref_dir <- file.path(PROJECT_ROOT, "Data", "reference")
dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)

f_rules  <- file.path(ref_dir, "validation_adjudication_rules.csv")
TISSUE_RE <- "^((kidney|liver|spleen|brain|bile|heart|intestine)(,| and |, and |/|\\s)*)+$"

if (!file.exists(f_rules)) {
  rules0 <- tribble(
    ~rule_id, ~priority, ~scope, ~tier, ~source_regex, ~organism_regex, ~requires_food_origin, ~applies_pair, ~code, ~description,
    "RAS_FACILITY", 10, "override", "core", "recirculating|\\bras\\b", NA, FALSE, NA, "F", "Recirculating aquaculture system wording is explicit aquaculture",
    "HOLDING_WATER", 20, "override", "core", "water for holding live", NA, FALSE, NA, "O", "Holding water for live fish treated like aquarium water",
    "WET_MARKET_SOLD_AS", 30, "override", "core", "wet market|sold as", NA, FALSE, NA, "R", "A stated sale or market stall is market seafood",
    "FROZEN_RAW_SEAFOOD", 40, "override", "core", "\\b(frozen|raw) (shrimp|prawns?|oysters?|fish|seafood|crabs?|clams?|mussels?)|^food, (prawns?|shrimp|fish)", NA, FALSE, NA, "R", "Food-chain wording means retail or food-chain seafood",
    "SEAFOOD_ALONE", 50, "override", "core", "^seafoods?( sample)?$", NA, FALSE, NA, "R", "Seafood alone is a food product",
    "TABLE_SHRIMP", 60, "override", "core", "table shrimp", NA, FALSE, NA, "R", "Table shrimp is a market product",
    "TISSUE_FISH_PATHOGEN", 70, "override", "extended", TISSUE_RE, "Aeromonas salmonicida|Edwardsiella|Streptococcus iniae", FALSE, NA, "A", "Tissue alone from a fish pathogen taxon is a fish tissue",
    "TISSUE_ALONE", 80, "override", "core", TISSUE_RE, NA, FALSE, NA, "U", "Tissue alone with no animal named cannot be determined",
    "GILL_HEPATOPANCREAS", 90, "override", "core", "^(gill|gills|hepatopancreas)$", NA, FALSE, NA, "A", "Aquatic-specific organs",
    "FARM_ALONE_AQUATIC_TAXON", 100, "override", "core", "^farm$", "^(Vibrio|Aeromonas|Edwardsiella|Streptococcus iniae)", FALSE, NA, "F", "Farm alone with an aquatic-associated taxon",
    "FARM_ALONE_OTHER", 110, "override", "core", "^farm( animal isolate)?$", NA, FALSE, NA, "O", "Farm alone with another taxon is not aquatic",
    "ENVIRONMENT_ALONE", 120, "override", "core", "^(environment|environmental)$", NA, FALSE, NA, "U", "Nothing identifiable",
    "TB_IMPORTED_FOOD_ORIGIN", 200, "tiebreak", "core", "shrimp|prawn|fish|oyster|seafood|clam|mussel|crab", NA, TRUE, "A|R", "R", "Reviewers split between A and R and a food origin is stated: imported product"
  )
  write_csv(rules0, f_rules)
}

rules <- read_csv(f_rules, col_types = cols(.default = "c"), na = c("", "NA"), show_col_types = FALSE) |>
  mutate(
    priority             = as.numeric(priority),
    requires_food_origin = as.logical(requires_food_origin)
  ) |>
  arrange(priority)

match_rule <- function(df, rr) {
  id  <- rep(NA_character_, nrow(df))
  cd  <- id
  pr  <- id
  src <- str_to_lower(str_squish(coalesce(df$isolation_source, "")))
  for (i in seq_len(nrow(rr))) {
    r   <- rr[i, ]
    hit <- is.na(id) & str_detect(src, regex(r$source_regex, ignore_case = TRUE))
    if (!is.na(r$organism_regex)) {
      hit <- hit & str_detect(df$organism_group, regex(r$organism_regex))
    }
    if (isTRUE(r$requires_food_origin)) {
      hit <- hit & !is.na(df$food_origin) & str_trim(df$food_origin) != ""
    }
    id[hit] <- r$rule_id
    cd[hit] <- r$code
    pr[hit] <- r$applies_pair
  }
  tibble(rule_id = id, rule_code = cd, applies_pair = pr)
}

read_sheet <- function(f) {
  p <- file.path(PATH_OUTPUTS, f)
  if (!file.exists(p)) stop("Missing reviewer sheet: ", p)
  x <- read_csv(p, col_types = cols(.default = "c"), show_col_types = FALSE)
  x$class_code <- str_to_upper(str_trim(x$class_code))
  x
}

key_path <- file.path(PATH_OUTPUTS, "Validation_sample_master_key.csv")
if (!file.exists(key_path)) stop("Missing master key file: ", key_path)

key <- read_csv(key_path, show_col_types = FALSE) |>
  mutate(
    across(c(strict_hit, candidate_hit, informative), as.logical),
    weight = as.numeric(weight)
  )

sa <- read_sheet(REVIEWER_FILES[["Aya"]])
sb <- read_sheet(REVIEWER_FILES[["Shimaa"]])

stopifnot(
  nrow(sa) == nrow(key),
  nrow(sb) == nrow(key),
  setequal(sa$record_id, key$record_id),
  setequal(sb$record_id, key$record_id),
  all(sa$class_code %in% VALID_CODES),
  all(sb$class_code %in% VALID_CODES)
)

base <- sa |>
  select(
    record_id, organism_group, country, isolation_source, isolation_type,
    food_origin, strain, isolate, code_Aya = class_code, note_Aya = note
  ) |>
  left_join(sb |> select(record_id, code_Shimaa = class_code, note_Shimaa = note), by = "record_id") |>
  left_join(
    key |> select(record_id, tax_group, stratum, strict_hit, candidate_hit, informative, weight),
    by = "record_id"
  ) |>
  mutate(agree = code_Aya == code_Shimaa)

# 1. Inter-reviewer agreement
kappa_fn <- function(x, y) {
  lv <- union(x, y)
  po <- mean(x == y)
  pe <- sum(vapply(lv, function(l) mean(x == l) * mean(y == l), numeric(1)))
  if (pe >= 1) NA_real_ else (po - pe) / (1 - pe)
}

set.seed(20260707)
kboot <- function(x, y) {
  b <- replicate(B_BOOT, {
    i <- sample.int(length(x), length(x), TRUE)
    kappa_fn(x[i], y[i])
  })
  quantile(b, c(0.025, 0.975), na.rm = TRUE)
}

ci_all <- kboot(base$code_Aya, base$code_Shimaa)
agr <- bind_rows(
  tibble(
    measure       = "Seven classes",
    agreement_pct = round(100 * mean(base$agree), 1),
    kappa         = kappa_fn(base$code_Aya, base$code_Shimaa),
    ci_lo         = ci_all[1],
    ci_hi         = ci_all[2]
  ),
  bind_rows(lapply(names(TARGETS), function(tn) {
    x  <- base$code_Aya %in% TARGETS[[tn]]
    y  <- base$code_Shimaa %in% TARGETS[[tn]]
    ci <- kboot(as.character(x), as.character(y))
    tibble(
      measure       = paste("Binary:", tn),
      agreement_pct = round(100 * mean(x == y), 1),
      kappa         = kappa_fn(as.character(x), as.character(y)),
      ci_lo         = ci[1],
      ci_hi         = ci[2]
    )
  }))
) |>
  mutate(across(c(kappa, ci_lo, ci_hi), ~ round(.x, 3)))
write_csv(agr, file.path(PATH_OUTPUTS, "Table_validation_agreement.csv"))

# ---- 2. Rule-based consensus and adjudication ----
TARGET_ALL <- c("F", "A", "R")
adj_file   <- file.path(PATH_OUTPUTS, "Validation_adjudicated.csv")
adj        <- if (file.exists(adj_file)) {
  read_csv(adj_file, col_types = cols(.default = "c"), show_col_types = FALSE)
} else {
  NULL
}

build_consensus <- function(rr) {
  ov       <- match_rule(base, rr |> filter(scope == "override"))
  tb       <- match_rule(base, rr |> filter(scope == "tiebreak"))
  pair     <- paste(pmin(base$code_Aya, base$code_Shimaa), pmax(base$code_Aya, base$code_Shimaa), sep = "|")
  tb_ok    <- !base$agree & !is.na(tb$rule_id) & !is.na(tb$applies_pair) & pair == tb$applies_pair
  relevant <- base$code_Aya %in% TARGET_ALL | base$code_Shimaa %in% TARGET_ALL
  
  code <- case_when(
    !is.na(ov$rule_id) ~ ov$rule_code,
    base$agree         ~ base$code_Aya,
    tb_ok              ~ tb$rule_code,
    !relevant          ~ "N",
    TRUE               ~ NA_character_
  )
  src <- case_when(
    !is.na(ov$rule_id) ~ paste0("override:", ov$rule_id),
    base$agree         ~ "agreement",
    tb_ok              ~ paste0("tiebreak:", tb$rule_id),
    !relevant          ~ "non-target disagreement",
    TRUE               ~ "unresolved"
  )
  if (!is.null(adj)) {
    m    <- match(base$record_id, adj$record_id)
    fill <- is.na(code) & !is.na(m)
    code[fill] <- toupper(adj$final_code[m[fill]])
    src[fill]  <- "author adjudication"
  }
  tibble(code = code, source = src)
}

cc <- build_consensus(rules |> filter(tier == "core"))
ce <- build_consensus(rules)
base <- base |>
  mutate(
    consensus_core     = cc$code,
    source_core        = cc$source,
    consensus_extended = ce$code,
    source_extended    = ce$source
  )

unres <- base |> filter(is.na(consensus_core) | is.na(consensus_extended))
write_csv(
  unres |> select(
    record_id, organism_group, country, isolation_source, isolation_type,
    food_origin, code_Aya, code_Shimaa, note_Aya, note_Shimaa
  ),
  file.path(PATH_OUTPUTS, "Validation_disagreements_for_adjudication.csv")
)

if (nrow(unres) > 0) {
  warning(nrow(unres), " unresolved disagreements set to 'U'.")
  base <- base |>
    mutate(
      consensus_core     = coalesce(consensus_core, "U"),
      consensus_extended = coalesce(consensus_extended, "U")
    )
}

write_csv(
  base |> select(
    record_id, tax_group, stratum, strict_hit, candidate_hit, informative, weight,
    organism_group, isolation_source, food_origin, code_Aya, code_Shimaa,
    consensus_core, source_core, consensus_extended, source_extended
  ),
  file.path(PATH_OUTPUTS, "Validation_final_labels.csv")
)

# 3. Weighted filter performance
label_sets  <- c("code_Aya", "code_Shimaa", "consensus_core", "consensus_extended")
classifiers <- list(
  strict_filter                = base$strict_hit,
  strict_plus_broad_vocabulary = base$strict_hit | base$candidate_hit
)
scopes <- list(
  all_records             = rep(TRUE, nrow(base)),
  informative_source_only = base$stratum != "D"
)
w   <- base$weight
grp <- split(seq_len(nrow(base)), paste(base$tax_group, base$stratum))

set.seed(20260707)
boot_idx <- replicate(
  B_BOOT,
  unlist(lapply(grp, function(i) i[sample.int(length(i), length(i), TRUE)])),
  simplify = FALSE
)

perf <- function(truth, pred, wt) {
  tp <- sum(wt * (truth & pred))
  fp <- sum(wt * (!truth & pred))
  fn <- sum(wt * (truth & !pred))
  tn <- sum(wt * (!truth & !pred))
  c(
    sensitivity               = tp / (tp + fn),
    specificity               = tn / (tn + fp),
    ppv                       = tp / (tp + fp),
    npv                       = tn / (tn + fn),
    target_prevalence         = (tp + fn) / (tp + fp + fn + tn),
    estimated_missed_records  = fn,
    estimated_flagged_records = tp + fp
  )
}

rows <- list()
for (ls in label_sets) {
  for (tn in names(TARGETS)) {
    for (cn in names(classifiers)) {
      for (sn in names(scopes)) {
        truth <- base[[ls]] %in% TARGETS[[tn]]
        pred  <- classifiers[[cn]]
        sc    <- scopes[[sn]]
        est   <- perf(truth[sc], pred[sc], w[sc])
        bs    <- t(vapply(boot_idx, function(ix) {
          ix <- ix[sc[ix]]
          perf(truth[ix], pred[ix], w[ix])
        }, numeric(length(est))))
        lo <- apply(bs, 2, quantile, probs = 0.025, na.rm = TRUE)
        hi <- apply(bs, 2, quantile, probs = 0.975, na.rm = TRUE)
        rows[[length(rows) + 1L]] <- tibble(
          labels     = ls,
          target     = tn,
          classifier = cn,
          scope      = sn,
          metric     = names(est),
          estimate   = unname(est),
          ci_lo      = unname(lo),
          ci_hi      = unname(hi)
        )
      }
    }
  }
}
perf_tab <- bind_rows(rows)
write_csv(perf_tab, file.path(PATH_OUTPUTS, "Table_validation_performance.csv"))

# 4. Performance by taxon and included composition
tax_rows <- list()
for (tg in unique(base$tax_group)) {
  for (tn in names(TARGETS)) {
    truth <- base$consensus_extended %in% TARGETS[[tn]]
    pred  <- base$strict_hit
    sel   <- base$tax_group == tg
    est   <- perf(truth[sel], pred[sel], w[sel])
    bs    <- t(vapply(boot_idx, function(ix) {
      ix <- ix[sel[ix]]
      perf(truth[ix], pred[ix], w[ix])
    }, numeric(length(est))))
    tax_rows[[length(tax_rows) + 1L]] <- tibble(
      tax_group = tg,
      target    = tn,
      metric    = names(est),
      estimate  = unname(est),
      ci_lo     = unname(apply(bs, 2, quantile, probs = 0.025, na.rm = TRUE)),
      ci_hi     = unname(apply(bs, 2, quantile, probs = 0.975, na.rm = TRUE))
    )
  }
}
tax_tab <- bind_rows(tax_rows)
write_csv(tax_tab, file.path(PATH_OUTPUTS, "Table_validation_by_taxon.csv"))

inc <- base |> filter(stratum == "A")
comp_fun <- function(d) {
  vapply(
    c(VALID_CODES, "N"),
    function(k) sum(d$weight * (d$consensus_extended == k)) / sum(d$weight),
    numeric(1)
  )
}
ca <- comp_fun(inc)
ia <- split(seq_len(nrow(inc)), inc$tax_group)
cb <- t(replicate(B_BOOT, comp_fun(inc[unlist(lapply(ia, function(i) i[sample.int(length(i), length(i), TRUE)])), ])))
comp <- tibble(
  class = names(ca),
  pct   = round(100 * ca, 1),
  ci_lo = round(100 * apply(cb, 2, quantile, probs = 0.025), 1),
  ci_hi = round(100 * apply(cb, 2, quantile, probs = 0.975), 1)
)
write_csv(comp, file.path(PATH_OUTPUTS, "Table_validation_included_composition.csv"))

# Human audit sheet
set.seed(20260707)
aud <- base |>
  slice_sample(n = min(N_AUDIT, nrow(base))) |>
  transmute(
    record_id, organism_group, country, isolation_source, isolation_type,
    food_origin, strain, isolate, class_code = "", note = ""
  )
write_csv(aud, file.path(PATH_OUTPUTS, "Validation_human_audit_sheet.csv"))

f_aud <- file.path(PATH_OUTPUTS, "Validation_human_audit_labels.csv")
if (file.exists(f_aud)) {
  al <- read_csv(f_aud, col_types = cols(.default = "c"), show_col_types = FALSE) |>
    mutate(class_code = str_to_upper(str_trim(class_code))) |>
    left_join(base |> select(record_id, consensus_extended), by = "record_id")
  audit_summary <- tibble(
    n_records     = nrow(al),
    agreement_pct = round(100 * mean(al$class_code == al$consensus_extended), 1),
    kappa         = round(kappa_fn(al$class_code, al$consensus_extended), 3)
  )
  write_csv(audit_summary, file.path(PATH_OUTPUTS, "Table_validation_human_audit_agreement.csv"))
}