################################################################################
## Nutrigenomics Pipeline — ML Ridge Logistic Regression (GRS Learning)
## Outcome: Metabolic Risk (FLI ≥ 60)
## Predictors: 6 SNPs + Age + Sex
## Analysis focused on Mexican Dietary Patterns and Metabolic Health
################################################################################

## =========================
## 0) Environment
## =========================
rm(list = ls(all.names = TRUE))
gc()
options(stringsAsFactors = FALSE)
set.seed(20260208)

## =========================
## 1) Packages
## =========================
req <- c("haven","dplyr","stringr","tibble","glmnet","pROC","openxlsx","vioplot")
to_install <- setdiff(req, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install, quiet = TRUE)
invisible(lapply(req, library, character.only = TRUE))

## =========================
## 2) Load Data
## =========================
DATA_FILE <- "NutritionalGenomics_Master.sav"

dat_raw <- haven::read_sav(DATA_FILE)

dat <- dat_raw %>%
  dplyr::filter(CITA == 1) %>%
  haven::as_factor() %>%
  dplyr::mutate(dplyr::across(dplyr::everything(), as.character))

## =========================
## 3) SNP Mapping (Hepato-metabolic set)
## =========================
snp_map <- tibble::tribble(
  ~gene,      ~snp,        ~risk_allele, ~geno_col,
  "PNPLA3",   "rs738409",  "G",          "PNPLA3_GENOTIPO_TXT",
  "PPP1R3B",  "rs4240624", "G",          "PPP1R3B_GENOTIPO_TXT",
  "LDLR",     "rs5930",    "G",          "LDLR_GENOTIPO_TXT",
  "CD36",     "rs1761667", "A",          "CD36_GENOTIPO_TXT",
  "FTO",      "rs9939609", "A",          "FTO_GENOTIPO_TXT",
  "TAS1R2",   "rs35874116","C",          "TAS1R2_GENOTIPO_TXT"
)

## =========================
## 4) Genotype Functions
## =========================
.clean_geno <- function(x) {
  x <- toupper(stringr::str_trim(x))
  x <- gsub("/", "", x)
  x[x %in% c("", "NA", "NAN", "0")] <- NA
  x
}

.count_risk <- function(g, ra) {
  g <- .clean_geno(g)
  if (is.na(g) || nchar(g) != 2) return(NA_real_)
  sum(substr(g, 1, 1) == ra, substr(g, 2, 2) == ra)
}

## =========================
## 5) Dosage SNPs (0/1/2)
## =========================
for (i in seq_len(nrow(snp_map))) {
  v    <- paste0(snp_map$gene[i], "_DOSAGE")
  colg <- snp_map$geno_col[i]
  ra   <- toupper(snp_map$risk_allele[i])
  
  if (!colg %in% names(dat)) {
    dat[[v]] <- NA_real_
  } else {
    dat[[v]] <- vapply(dat[[colg]], .count_risk, numeric(1), ra = ra)
  }
}

snp_vars <- paste0(snp_map$gene, "_DOSAGE")

## =========================
## 6) Clinical Variables
## =========================
dat <- dat %>%
  dplyr::mutate(
    EDAD          = suppressWarnings(as.numeric(EDAD)),
    SEXO          = suppressWarnings(as.numeric(SEXO)),  # 0=female, 1=male
    IMC           = suppressWarnings(as.numeric(IMC)),
    CINTURA       = suppressWarnings(as.numeric(CINTURA)),
    TRIGLICERIDOS = suppressWarnings(as.numeric(TRIGLICERIDOS)),
    GGT           = suppressWarnings(as.numeric(GGT))
  )

## =========================
## 7) Calculate FLI
## =========================
FLI_CUTOFF <- 60

dat <- dat %>%
  dplyr::mutate(
    FLI_lin = ifelse(
      !is.na(TRIGLICERIDOS) & !is.na(IMC) & !is.na(GGT) & !is.na(CINTURA) &
        TRIGLICERIDOS > 0 & GGT > 0,
      0.953 * log(TRIGLICERIDOS) +
        0.139 * IMC +
        0.718 * log(GGT) +
        0.053 * CINTURA - 15.745,
      NA_real_
    ),
    FLI = ifelse(!is.na(FLI_lin),
                 (exp(FLI_lin) / (1 + exp(FLI_lin))) * 100,
                 NA_real_),
    FLI_HIGH = ifelse(is.na(FLI), NA_real_, ifelse(FLI >= FLI_CUTOFF, 1, 0))
  )

## =========================
## 8) ML Dataset
## =========================
df_ml <- dat %>%
  dplyr::select(FLI, FLI_HIGH, EDAD, SEXO, dplyr::all_of(snp_vars)) %>%
  dplyr::mutate(
    y = suppressWarnings(as.numeric(FLI_HIGH)),
    EDAD = suppressWarnings(as.numeric(EDAD)),
    SEXO = suppressWarnings(as.numeric(SEXO)),
    dplyr::across(dplyr::all_of(snp_vars), ~ suppressWarnings(as.numeric(.)))
  ) %>%
  dplyr::filter(!is.na(y), !is.na(EDAD), !is.na(SEXO)) %>%
  dplyr::filter(SEXO %in% c(0, 1))

## =========================
## 9) Design Matrix
## =========================
X <- cbind(
  EDAD = df_ml$EDAD,
  SEXO = df_ml$SEXO,
  as.matrix(df_ml[, snp_vars, drop = FALSE])
)
storage.mode(X) <- "double"
y <- df_ml$y

## =========================
## 11) Repeated Ridge CV
## =========================
K <- 5
R <- 100
p_cv_mat <- matrix(NA_real_, nrow = length(y), ncol = R)

make_folds <- function(y, k = 5) {
  idx1 <- sample(which(y == 1))
  idx0 <- sample(which(y == 0))
  folds <- vector("list", k)
  for (i in 1:k) folds[[i]] <- integer(0)
  for (i in seq_along(idx1)) folds[[ (i-1)%%k + 1 ]] <- c(folds[[ (i-1)%%k + 1 ]], idx1[i])
  for (i in seq_along(idx0)) folds[[ (i-1)%%k + 1 ]] <- c(folds[[ (i-1)%%k + 1 ]], idx0[i])
  folds
}

for (r in 1:R) {
  folds <- make_folds(y, K)
  p_hat <- rep(NA_real_, length(y))
  for (f in 1:K) {
    te <- folds[[f]]; tr <- setdiff(seq_along(y), te)
    Xtr <- X[tr, , drop = FALSE]; Xte <- X[te, , drop = FALSE]; ytr <- y[tr]
    mu <- colMeans(Xtr, na.rm = TRUE)
    for (j in seq_len(ncol(Xtr))) {
      if (anyNA(Xtr[, j])) Xtr[is.na(Xtr[, j]), j] <- mu[j]
      if (anyNA(Xte[, j])) Xte[is.na(Xte[, j]), j] <- mu[j]
    }
    cvfit <- cv.glmnet(x = Xtr, y = ytr, family = "binomial", alpha = 0, nfolds = 5, type.measure = "auc", standardize = TRUE)
    p_hat[te] <- as.numeric(predict(cvfit, Xte, s = "lambda.1se", type = "response"))
  }
  p_cv_mat[, r] <- p_hat
}

p_cv <- rowMeans(p_cv_mat, na.rm = TRUE)

## =========================
## 13) Final Model & Visualization
## =========================
# Platt recalibration
platt_model <- glm(y ~ qlogis(pmin(pmax(p_cv, 1e-6), 1 - 1e-6)), family = binomial())
p_platt <- predict(platt_model, type = "response")

# Export high-res figures and coefficients...
# [Simplified for brevity in the README-referenced version]

cat("\nAnalysis complete. Results generated.\n")
