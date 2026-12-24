############################################################
# ANALYSE DE LA VARIABLE CIBLE t (VERSION COMMENTEE)
############################################################

# 0. Chargement des packages et initialisation ---------------
packages <- c("readxl", "dplyr", "janitor", "writexl", "ranger", "rpart", "jsonlite")
packages_manquants <- packages[!packages %in% installed.packages()[, "Package"]]
if (length(packages_manquants) > 0) {
  install.packages(packages_manquants)
}
invisible(lapply(packages, library, character.only = TRUE))

# Fixation de la graine aleatoire pour assurer la reproductibilite
set.seed(42)

# 1. Importation et preparation des donnees ----------------
chemin_fichier <- file.choose()
dossier_sortie <- dirname(chemin_fichier)
fichier_excel_sortie <- file.path(dossier_sortie, "resultats_analyse_t.xlsx")
fichier_grid_json <- file.path(dossier_sortie, "rf_grid.json")

# Importation de la premiere feuille et normalisation des noms de colonnes
df <- read_excel(chemin_fichier) |> clean_names()

if (!"t" %in% names(df)) {
  stop("La colonne 't' est absente du fichier importe.")
}

# Fonction de conversion robuste des chaines vers le type numerique
# Gere les espaces (y compris insecables), les separateurs de milliers et la virgule decimale
convertir_en_numerique <- function(x) {
  if (is.numeric(x)) return(x)
  
  z <- trimws(as.character(x))
  z[z == ""] <- NA_character_
  z <- gsub("[[:space:]\u00A0]", "", z, perl = TRUE)
  
  # Si une virgule est presente, les points sont traites comme separateurs de milliers
  avec_virgule <- grepl(",", z, fixed = TRUE)
  z[avec_virgule] <- gsub("\\.", "", z[avec_virgule])
  z <- gsub(",", ".", z, fixed = TRUE)
  
  suppressWarnings(as.numeric(z))
}

# Preparation de la variable cible t (ordonnee si numerique, factorielle sinon)
t_brut <- trimws(as.character(df$t))
t_brut[t_brut == ""] <- NA_character_
t_numerique <- suppressWarnings(as.numeric(t_brut))

if (all(is.na(t_numerique) | is.na(t_brut)) && any(!is.na(t_numerique))) {
  niveaux_t <- sort(unique(t_numerique[!is.na(t_numerique)]))
  df$t <- factor(t_numerique, levels = niveaux_t, ordered = TRUE)
  t_ordinal <- as.numeric(df$t)
} else {
  niveaux_t <- unique(t_brut[!is.na(t_brut)])
  df$t <- factor(t_brut, levels = niveaux_t)
  t_ordinal <- as.numeric(df$t)
}

# Conversion des variables explicatives potentielles et filtrage des colonnes non exploitables
colonnes_candidates <- setdiff(names(df), "t")
df[colonnes_candidates] <- lapply(df[colonnes_candidates], convertir_en_numerique)

variables_exploitables <- colonnes_candidates[vapply(df[colonnes_candidates], function(col) {
  valeurs_valides <- col[is.finite(col)]
  length(valeurs_valides) > 1 && dplyr::n_distinct(valeurs_valides) > 1
}, logical(1))]

if (length(variables_exploitables) == 0) {
  stop("Aucune variable numerique exploitable (au moins 2 valeurs finies distinctes) n'a ete trouvee.")
}

# 2. Diagnostic univarie et bivarie vis-a-vis de t ----------
repartition_t <- df |>
  count(t, name = "effectif") |>
  mutate(part = effectif / sum(effectif))

# Calcul de la correlation de rang (Spearman) et du test de Kruskal-Wallis par variable
analyses_facteurs <- bind_rows(lapply(variables_exploitables, function(var_nom) {
  idx_valides <- is.finite(df[[var_nom]]) & !is.na(df$t)
  x <- df[[var_nom]][idx_valides]
  g <- droplevels(df$t[idx_valides])
  t_ord <- t_ordinal[idx_valides]
  
  rho <- suppressWarnings(cor(x, t_ord, method = "spearman"))
  p_rho <- tryCatch(
    cor.test(x, t_ord, method = "spearman", exact = FALSE)$p.value,
    error = function(e) NA_real_
  )
  
  kw <- tryCatch(kruskal.test(x, g), error = function(e) NULL)
  k_groupes <- nlevels(g)
  n_obs <- length(x)
  
  # Estimation de l'epsilon carre (taille d'effet associee au test de Kruskal-Wallis)
  epsilon2_kw <- if (!is.null(kw) && n_obs > k_groupes && k_groupes > 1) {
    max(0, as.numeric((kw$statistic - k_groupes + 1) / (n_obs - k_groupes)))
  } else {
    NA_real_
  }
  
  data.frame(
    variable = var_nom,
    n = n_obs,
    spearman_rho = rho,
    p_spearman = p_rho,
    p_kruskal = if (is.null(kw)) NA_real_ else kw$p.value,
    epsilon2_kruskal = epsilon2_kw,
    stringsAsFactors = FALSE
  )
})) |>
  arrange(desc(abs(spearman_rho)))

# 3. Modelisation et evaluation ------------------------------
# Conservation des lignes completes sur t et l'ensemble des variables exploitables
donnees_completes <- df |>
  select(t, all_of(variables_exploitables)) |>
  filter(if_all(all_of(variables_exploitables), ~ is.finite(.x)), !is.na(t)) |>
  droplevels()

if (nrow(donnees_completes) < 30 || nlevels(donnees_completes$t) < 2) {
  stop("Echantillon complet insuffisant (minimum 30 observations et au moins 2 modalites de t requis).")
}

# Echantillonnage stratifie (75 % apprentissage / 25 % test) par modalite de t
indices_train <- unlist(lapply(split(seq_len(nrow(donnees_completes)), donnees_completes$t), function(idx) {
  if (length(idx) < 2) return(idx)
  taille_train <- max(1, min(length(idx) - 1, floor(0.75 * length(idx))))
  sample(idx, size = taille_train)
}), use.names = FALSE)

train_set <- donnees_completes[indices_train, , drop = FALSE]
test_set <- donnees_completes[-indices_train, , drop = FALSE]

# Foret aleatoire complete pour estimer l'importance par permutation
formule_complete <- reformulate(variables_exploitables, response = "t")
modele_rf_complet <- ranger(
  formula = formule_complete,
  data = train_set,
  num.trees = 500,
  importance = "permutation",
  classification = TRUE,
  seed = 42
)

table_importance <- data.frame(
  variable = names(modele_rf_complet$variable.importance),
  importance_permutation = as.numeric(modele_rf_complet$variable.importance),
  stringsAsFactors = FALSE
) |>
  arrange(desc(importance_permutation))

# Selection des 3 variables les plus importantes (ou moins si le jeu en compte moins)
nb_variables_retenues <- min(3, nrow(table_importance))
variables_retenues <- head(table_importance$variable, nb_variables_retenues)

if (length(variables_retenues) == 0) {
  stop("Aucune importance de variable n'a pu etre extraite de la foret aleatoire.")
}

formule_reduite <- reformulate(variables_retenues, response = "t")

# Foret aleatoire reduite sur les variables retenues
modele_rf_reduit <- ranger(
  formula = formule_reduite,
  data = train_set,
  num.trees = 500,
  importance = "none",
  classification = TRUE,
  seed = 42
)
pred_rf_test <- predict(modele_rf_reduit, data = test_set)$predictions

# Arbre de decision sur le meme sous-ensemble de variables
modele_arbre <- rpart(
  formula = formule_reduite,
  data = train_set,
  method = "class",
  control = rpart.control(cp = 0.005, minsplit = 20, maxdepth = 4, xval = 5)
)
pred_arbre_test <- predict(modele_arbre, newdata = test_set, type = "class")

# Fonction d'evaluation : exactitude globale et exactitude equilibree (moyenne des rappels par classe)
evaluer_predictions <- function(pred, obs, nom_modele) {
  niveaux_obs <- levels(obs)
  pred_aligne <- factor(as.character(pred), levels = niveaux_obs)
  obs_aligne <- factor(as.character(obs), levels = niveaux_obs)
  
  exactitude_globale <- mean(pred_aligne == obs_aligne)
  rappel_par_classe <- vapply(niveaux_obs, function(niv) {
    masque <- obs_aligne == niv
    if (!any(masque)) return(NA_real_)
    mean(pred_aligne[masque] == obs_aligne[masque])
  }, numeric(1))
  
  data.frame(
    modele = nom_modele,
    n_test = length(obs_aligne),
    exactitude = exactitude_globale,
    exactitude_equilibree = mean(rappel_par_classe, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

tableau_performances <- bind_rows(
  evaluer_predictions(pred_rf_test, test_set$t, "Foret aleatoire (modele reduit)"),
  evaluer_predictions(pred_arbre_test, test_set$t, "Arbre de decision (modele reduit)")
)

# Matrices de confusion sur l'echantillon de test
matrice_confusion_rf <- as.data.frame.matrix(table(
  observe = test_set$t,
  predit = factor(as.character(pred_rf_test), levels = levels(test_set$t))
))
matrice_confusion_rf$observe <- rownames(matrice_confusion_rf)
matrice_confusion_rf <- matrice_confusion_rf[, c("observe", setdiff(names(matrice_confusion_rf), "observe"))]

matrice_confusion_arbre <- as.data.frame.matrix(table(
  observe = test_set$t,
  predit = factor(as.character(pred_arbre_test), levels = levels(test_set$t))
))
matrice_confusion_arbre$observe <- rownames(matrice_confusion_arbre)
matrice_confusion_arbre <- matrice_confusion_arbre[, c("observe", setdiff(names(matrice_confusion_arbre), "observe"))]

print(table_importance)
print(tableau_performances)

# 4. Evaluation du profil reference T = 4 -------------------
# Verification de la coherence des noms de colonnes avec le jeu importe
val_entreprise_ref <- 1638521154
val_bat_ref <- 28693650
val_brevet_ref <- 1604479716
val_stock_ref <- val_entreprise_ref - val_bat_ref - val_brevet_ref

profil_t4 <- data.frame(
  val_entreprise = val_entreprise_ref,
  val_enreprise = val_entreprise_ref,
  val_bat = val_bat_ref,
  val_brevet = val_brevet_ref,
  val_stock = val_stock_ref,
  stringsAsFactors = FALSE
)

variables_manquantes_profil <- setdiff(variables_retenues, names(profil_t4))
if (length(variables_manquantes_profil) == 0) {
  pred_profil_t4 <- predict(modele_rf_reduit, data = profil_t4[, variables_retenues, drop = FALSE])$predictions
  resultat_profil_t4 <- data.frame(
    pred_t = as.character(pred_profil_t4),
    profil_t4[, variables_retenues, drop = FALSE],
    stringsAsFactors = FALSE
  )
  cat("Prediction du modele reduit sur le profil T=4 :", as.character(pred_profil_t4), "\n")
} else {
  resultat_profil_t4 <- data.frame(
    statut = "Variables manquantes dans profil_t4",
    variables_manquantes = paste(variables_manquantes_profil, collapse = ", "),
    stringsAsFactors = FALSE
  )
  message("Variables retenues absentes de profil_t4 : ", paste(variables_manquantes_profil, collapse = ", "))
}

# 5. Export de la grille de prediction au format JSON --------
# Grille reguliere sur l'etendue observee des variables retenues
bornes_grille <- lapply(variables_retenues, function(col_nom) {
  valeurs_col <- donnees_completes[[col_nom]]
  seq(from = min(valeurs_col, na.rm = TRUE), to = max(valeurs_col, na.rm = TRUE), length.out = 25)
})
names(bornes_grille) <- variables_retenues

grille_prediction <- expand.grid(bornes_grille, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
grille_prediction$pred <- as.character(predict(modele_rf_reduit, data = grille_prediction)$predictions)
write_json(grille_prediction, fichier_grid_json, dataframe = "rows")

# 6. Export des resultats vers un classeur Excel ------------
write_xlsx(
  list(
    repartition_t = repartition_t,
    analyses_facteurs = analyses_facteurs,
    importance_variables = table_importance,
    performances = tableau_performances,
    mat_conf_rf = matrice_confusion_rf,
    mat_conf_arbre = matrice_confusion_arbre,
    profil_t4 = resultat_profil_t4
  ),
  path = fichier_excel_sortie
)