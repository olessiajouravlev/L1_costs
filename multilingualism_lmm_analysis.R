# =============================================================================================
# L1 picture naming: bilingualism x word frequency / AoA x translation similarity
# Linear mixed-effects models with crossed random effects for participants and items
# =============================================================================================
# Fixed effects:  Bilingualism x English log frequency x Translation similarity
#                 Bilingualism x English AoA x Translation similarity
#                 + participant age (covariate)
# Random effects: maximal structure justified by the design (Barr et al., 2013), with a
#                 pre-specified simplification sequence if the maximal model does not converge.
# Section 6 adds the individual bilingual-experience analyses (Hypotheses 3 and 4): French age of
# onset, proficiency, use, and immersion, in a joint model and in single-predictor models.
#
# Packages: lme4, lmerTest, emmeans (install.packages(c("lme4", "lmerTest", "emmeans")))
# =============================================================================================

library(lme4)
library(lmerTest)   # Satterthwaite df and p values for summary()
library(emmeans)    # simple slopes for follow-up of interactions
options(width = 160)   # keep wide tables on one line in the console

data_file <- "4.BilingualCost_Data.csv"   # file name or full path to the data
if (!file.exists(data_file)) data_file <- file.choose()   # not found: pick the file in a dialog

# ---------------------------------------------------------------------------------------------
# 1. Data
# ---------------------------------------------------------------------------------------------
d <- read.csv(data_file, fileEncoding = "UTF-8-BOM")
if (!"Subject" %in% names(d)) d$Subject <- d$ID   # the participant column is "ID" in the current file
d$Subject <- factor(d$Subject)
d$Item    <- factor(d$Item_ID)
d$logRT   <- log(d$RT)          # trials are already error-free and trimmed (400-2000 ms)

# Correction confirmed by the authors: this participant acquired French from birth (age of onset 0).
# ID 1039 in the current data file (coded 46 in earlier versions).
d$French_AoO[d$Subject %in% c("1039", "46")] <- 0

# Note: French AoA is not used (the column is no longer in the data file). French frequency is
# used only in the robustness model in section 5.

# Standardize item-level predictors across the 120 items and participant-level predictors
# across the 176 participants (not across trials), so that 1 unit = 1 SD of items / participants.
z <- function(x) as.numeric(scale(x))

items <- unique(d[, c("Item", "English_Freq", "English__AoA", "TranslationSimilarity",
                      "French_Freq")])
stopifnot(nrow(items) == nlevels(d$Item))            # one row per item
items$EngFreq <- z(items$English_Freq)
items$EngAoA  <- z(items$English__AoA)
items$TS      <- z(items$TranslationSimilarity)
items$FrFreq  <- z(items$French_Freq)

subs <- unique(d[, c("Subject", "Bilingualsim", "Age", "French_Exposure",
                     "French_Proficiency", "French_AoO", "Immersion", "NoFrench")])
stopifnot(nrow(subs) == nlevels(d$Subject))          # one row per participant
subs$Bil   <- z(subs$Bilingualsim)   # English-French bilingualism score (column "Bilingualsim" in the data file)
subs$AgeZ  <- z(subs$Age)

d <- merge(d, items[, c("Item", "EngFreq", "EngAoA", "TS", "FrFreq")], by = "Item")
d <- merge(d, subs[,  c("Subject", "Bil", "AgeZ")], by = "Subject")

# ---------------------------------------------------------------------------------------------
# 2. Correlations among predictors (report these in the paper)
# ---------------------------------------------------------------------------------------------
cat("\nItem-level correlations (120 items):\n")
print(round(cor(items[, c("TranslationSimilarity", "English_Freq", "English__AoA",
                          "French_Freq")], use = "pairwise.complete.obs"), 2))

cat("\nParticipant-level correlations (176 participants):\n")
print(round(cor(subs[, c("Bilingualsim", "Age", "French_Exposure", "French_Proficiency",
                         "French_AoO")], use = "pairwise.complete.obs"), 2))

# Variance inflation factors for the fixed effects of a fitted lmer model
vif_mer <- function(fit) {
  v   <- as.matrix(vcov(fit))
  nam <- names(fixef(fit))
  keep <- nam != "(Intercept)"
  v <- v[keep, keep, drop = FALSE]
  s <- sqrt(diag(v))
  out <- diag(solve(v / (s %o% s)))
  names(out) <- nam[keep]
  round(out, 2)
}

# ---------------------------------------------------------------------------------------------
# 3. Main model
# ---------------------------------------------------------------------------------------------
# Fixed part. R expands both three-way terms into all their lower-order terms; the shared
# Bil x TS term is included once.
fixed <- "logRT ~ Bil * EngFreq * TS + Bil * EngAoA * TS + AgeZ"

# Random-effects structures, from maximal to simpler. The first one that converges without
# warnings and is not singular is used. Item-level predictors vary within participants (so they
# get by-participant slopes); participant-level predictors vary within items (by-item slopes).
random_structures <- list(
  maximal         = "(1 + EngFreq * TS + EngAoA * TS | Subject) + (1 + Bil + AgeZ | Item)",
  maximal_nocorr  = "(1 + EngFreq * TS + EngAoA * TS || Subject) + (1 + Bil + AgeZ || Item)",
  no_int_slopes   = "(1 + EngFreq + EngAoA + TS || Subject) + (1 + Bil + AgeZ || Item)",
  no_age_slope    = "(1 + EngFreq + EngAoA + TS || Subject) + (1 + Bil || Item)",
  intercepts_only = "(1 | Subject) + (1 | Item)"
)

ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

fit_ok <- function(fit) {
  msgs <- fit@optinfo$conv$lme4$messages
  is.null(msgs) && !isSingular(fit)
}

m <- NULL
for (nm in names(random_structures)) {
  cat("\nFitting random-effects structure:", nm, "\n")
  fit <- lmer(as.formula(paste(fixed, "+", random_structures[[nm]])),
              data = d, REML = FALSE, control = ctrl)
  if (fit_ok(fit)) { m <- fit; cat("-> converged; using structure:", nm, "\n"); break }
  cat("-> did not converge cleanly or was singular; simplifying\n")
}
stopifnot(!is.null(m))

summary(m)                       # estimates, SEs, Satterthwaite t tests for every term
cat("\nVIFs (fixed effects):\n"); print(vif_mer(m))

# Likelihood-ratio tests for the terms not contained in a higher-order term
# (the two three-way interactions and age). as(..., "lmerMod") makes drop1 use lme4's
# likelihood-ratio test rather than lmerTest's F test.
drop1(as(m, "lmerMod"), test = "Chisq")

# Likelihood-ratio test for any single term, e.g. a two-way interaction
lrt_term <- function(fit, term) {
  reduced <- update(fit, as.formula(paste(". ~ . -", term)))
  anova(reduced, fit)
}
# lrt_term(m, "Bil:TS")

# ---------------------------------------------------------------------------------------------
# 4. Follow-up of the three-way interactions: simple slopes
# ---------------------------------------------------------------------------------------------
emm_options(lmer.df = "asymptotic")   # Satterthwaite/KR df are very slow with ~20k trials

# Effect of translation similarity at low/mean/high bilingualism and low/high frequency
emtrends(m, ~ Bil * EngFreq, var = "TS",
         at = list(Bil = c(-1, 0, 1), EngFreq = c(-1, 1)))

# Effect of translation similarity at low/mean/high bilingualism and early/late AoA
emtrends(m, ~ Bil * EngAoA, var = "TS",
         at = list(Bil = c(-1, 0, 1), EngAoA = c(-1, 1)))

# Effect of bilingualism (the "bilingual cost") at low/high similarity
emtrends(m, ~ TS, var = "Bil", at = list(TS = c(-1, 1)))

# Effect of bilingualism for early/late-acquired words with dissimilar/similar translations
# (follow-up of the Bil x TS x AoA interaction; frequency held at its mean)
emtrends(m, ~ TS * EngAoA, var = "Bil", at = list(TS = c(-1, 1), EngAoA = c(-1, 1)))

# To express a log-RT effect b in ms at the model's geometric-mean RT: exp(intercept) * (exp(b) - 1)
gm <- exp(fixef(m)[["(Intercept)"]]); cat("\nGeometric-mean RT (ms):", round(gm, 1), "\n")

# ---------------------------------------------------------------------------------------------
# 5. Robustness: French (L2) frequency (reviewer comment 10)
# ---------------------------------------------------------------------------------------------
# French and English log frequency are strongly correlated across translation equivalents, so
# French frequency is tested in a separate model rather than added to the main model. The term
# of interest is whether L2 frequency modulates the bilingualism x similarity interaction.
m_fr <- lmer(as.formula(paste(fixed, "+ Bil * FrFreq * TS +", random_structures[[nm]])),
             data = d, REML = FALSE, control = ctrl)
summary(m_fr)
cat("\nVIFs with French frequency added:\n"); print(vif_mer(m_fr))
drop1(as(m_fr, "lmerMod"), test = "Chisq")

# ---------------------------------------------------------------------------------------------
# 6. Which aspects of bilingual experience predict L1 naming? (Hypotheses 3 and 4)
# ---------------------------------------------------------------------------------------------
# Experience variables (French = L2), standardized across the participants in this sample:
#   AoO  = French age of onset (French_AoO; a LATER onset is a HIGHER value)
#   Prof = French proficiency (French_Proficiency)
#   Use  = current French use (French_Exposure, % of time)
#   Imm  = immersion intensity, coded ordinally from the Immersion column (imm_levels below)
# Sample: participants with any French experience (NoFrench == 0). French age of onset is
# undefined for participants who never learned French, so they cannot enter these models.
#
# Hypotheses and the terms that test them (log RT, so positive = slower naming). Because a later
# onset means LESS experience, the predicted signs for AoO are the reverse of the other three.
#   H3  larger L1 costs with more L2 experience    X                    Prof, Use, Imm: +   AoO: -
#   H4a stronger cognate facilitation              X:TS                 Prof, Use, Imm: -   AoO: +
#   H4b larger frequency effects                   X:EngFreq            Prof, Use, Imm: -   AoO: +
#   H4c larger AoA effects                         X:EngAoA             Prof, Use, Imm: +   AoO: -
# The three-way terms (X:EngFreq:TS, X:TS:EngAoA) parallel the bilingualism model in section 3.

imm_levels <- c(CF = 1, LFI = 2, EFI = 3, Simultaneous = 4)   # edit here if immersion is recoded

ex <- subs[subs$NoFrench == 0, ]
cat("\nExperience analyses: participants with any French experience, n =", nrow(ex), "\n")
cat("Immersion categories in this sample (check that the coding is the one you want):\n")
print(table(ex$Immersion, useNA = "ifany"))
ex$Imm <- unname(imm_levels[as.character(ex$Immersion)])
stopifnot(!anyNA(ex[, c("French_AoO", "French_Proficiency", "French_Exposure", "Imm")]))
ex$AoO  <- z(ex$French_AoO)
ex$Prof <- z(ex$French_Proficiency)
ex$Use  <- z(ex$French_Exposure)
ex$ImmZ <- z(ex$Imm)

dx <- merge(d[d$Subject %in% ex$Subject, ], ex[, c("Subject", "AoO", "Prof", "Use", "ImmZ")],
            by = "Subject")
dx$Subject <- droplevels(dx$Subject)

# ---- 6a. Overlap among the experience variables ------------------------------------------------
cat("\nCorrelations among the experience variables (participants with French experience):\n")
print(round(cor(ex[, c("French_AoO", "French_Proficiency", "French_Exposure", "Imm",
                       "Bilingualsim")]), 2))
vif_vars <- function(df) round(diag(solve(cor(df))), 2)
cat("\nParticipant-level VIFs, all four variables:\n"); print(vif_vars(ex[, c("AoO", "Prof", "Use", "ImmZ")]))
cat("Participant-level VIFs, without immersion:\n");    print(vif_vars(ex[, c("AoO", "Prof", "Use")]))
# Immersion programs are defined largely by onset age and intensity, so immersion overlaps
# strongly with the other variables. If its VIF above is high (> 5), keep it out of the joint
# model and test it in its own model (6c). To include it in the joint model, add "ImmZ" below.
joint_vars <- c("AoO", "Prof", "Use")

# ---- Helpers --------------------------------------------------------------------------------------
# Fit the first random-effects structure that converges cleanly and is not singular
fit_first_ok <- function(fixed_part, structures, data) {
  for (k in names(structures)) {
    cat("Fitting random-effects structure:", k, "\n")
    f <- lmer(as.formula(paste(fixed_part, "+", structures[[k]])),
              data = data, REML = FALSE, control = ctrl)
    if (fit_ok(f)) { cat("-> converged; using structure:", k, "\n"); return(list(fit = f, structure = k)) }
    cat("-> did not converge cleanly or was singular; simplifying\n")
  }
  stop("No random-effects structure converged")
}

# Find a coefficient by its component variables, whatever order R puts them in
find_coef <- function(nms, parts) {
  hit <- nms[sapply(strsplit(nms, ":"), function(p) setequal(p, parts))]
  if (length(hit) == 1) hit else NA_character_
}

# Table of the hypothesis-relevant terms with their predicted and observed signs
hyp_table <- function(fit, vars) {
  cs <- coef(summary(fit)); nms <- rownames(cs)
  out <- list()
  for (v in vars) {
    s <- if (v == "AoO") -1 else 1           # AoO: later onset = less experience
    spec <- list(H3  = list(v,                  s),
                 H4a = list(c(v, "TS"),        -s),
                 H4b = list(c(v, "EngFreq"),   -s),
                 H4c = list(c(v, "EngAoA"),     s))
    for (h in names(spec)) {
      term <- find_coef(nms, spec[[h]][[1]])
      if (is.na(term)) next
      est <- cs[term, "Estimate"]
      out[[length(out) + 1]] <- data.frame(
        hypothesis = h, term = term, estimate = round(est, 4),
        SE = round(cs[term, "Std. Error"], 4), t = round(cs[term, "t value"], 2),
        p = signif(cs[term, "Pr(>|t|)"], 3),
        predicted_sign = ifelse(spec[[h]][[2]] > 0, "+", "-"),
        sign_as_predicted = sign(est) == spec[[h]][[2]])
    }
  }
  do.call(rbind, out)
}

# ---- 6b. Joint model: unique contribution of each experience variable ----------------------------
xs <- paste0("(", paste(joint_vars, collapse = " + "), ")")
fixed_joint <- paste("logRT ~", xs, "* EngFreq * TS +", xs, "* EngAoA * TS + AgeZ")
random_joint <- list(
  item_slopes     = paste("(1 + EngFreq + EngAoA + TS || Subject) + (1 +",
                          paste(joint_vars, collapse = " + "), "|| Item)"),
  item_intercepts = "(1 + EngFreq + EngAoA + TS || Subject) + (1 | Item)",
  intercepts_only = "(1 | Subject) + (1 | Item)"
)
cat("\nJoint experience model:\n", fixed_joint, "\n")
m_joint <- fit_first_ok(fixed_joint, random_joint, dx)$fit
summary(m_joint)
cat("\nVIFs (joint model):\n"); print(vif_mer(m_joint))
cat("\nHypothesis-relevant terms, joint model (each variable with the others held constant):\n")
print(hyp_table(m_joint, joint_vars), row.names = FALSE)
drop1(as(m_joint, "lmerMod"), test = "Chisq")   # likelihood-ratio tests of the three-way terms
# Likelihood-ratio test of a lower-order term, e.g. lrt_term(m_joint, "Use:TS")

# ---- 6c. Single-predictor models: which variable on its own best accounts for the data? ----------
# Each model has the same structure as the bilingualism model, with one experience variable in
# place of Bil, and all are fitted to the same participants with the same random effects, so
# their AIC values are directly comparable (lower = better; differences > 2 are meaningful).
single_vars <- c(AoO = "AoO", Proficiency = "Prof", Use = "Use", Immersion = "ImmZ",
                 Bilingualism_score = "Bil")
single_fits <- list()
for (lbl in names(single_vars)) {
  v <- single_vars[[lbl]]
  cat("\nSingle-predictor model:", lbl, "\n")
  f <- paste("logRT ~", v, "* EngFreq * TS +", v, "* EngAoA * TS + AgeZ +",
             "(1 + EngFreq + EngAoA + TS || Subject) + (1 +", v, "|| Item)")
  single_fits[[lbl]] <- lmer(as.formula(f), data = dx, REML = FALSE, control = ctrl)
}
aic_tab <- data.frame(model    = names(single_fits),
                      logLik   = round(sapply(single_fits, function(f) as.numeric(logLik(f))), 1),
                      AIC      = round(sapply(single_fits, AIC), 1),
                      singular = sapply(single_fits, isSingular))
aic_tab$delta_AIC <- round(aic_tab$AIC - min(aic_tab$AIC), 1)
cat("\nModel comparison (same participants, same number of parameters):\n")
print(aic_tab[order(aic_tab$AIC), ], row.names = FALSE)

for (lbl in names(single_fits)) {
  v <- single_vars[[lbl]]
  cat("\nHypothesis-relevant terms,", lbl, "model:\n")
  tab <- hyp_table(single_fits[[lbl]], v)
  if (!is.null(tab)) print(tab, row.names = FALSE)
  if (v == "Bil") print(coef(summary(single_fits[[lbl]]))[c("Bil:TS", "Bil:TS:EngAoA"), ])
  print(drop1(as(single_fits[[lbl]], "lmerMod"), test = "Chisq"))
}

