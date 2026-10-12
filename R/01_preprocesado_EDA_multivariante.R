# ==============================================================
# 01 — PREPROCESADO, ANÁLISIS EXPLORATORIO Y MULTIVARIANTE
# House Prices – Advanced Regression Techniques
# Kaggle: house-prices-advanced-regression-techniques
# URL   : https://www.kaggle.com/competitions/
#         house-prices-advanced-regression-techniques
# ==============================================================
#
# CRITERIOS ESTADÍSTICOS GENERALES DEL ANÁLISIS
#   · SalePrice y la mayoría de superficies son asimétricas, con colas
#     largas y valores extremos. Por eso, para medir asociación entre
#     variables numéricas u ordinales se usa la correlación de Spearman
#     (relación monótona, basada en rangos, robusta a atípicos). Pearson
#     mide solo relación lineal, es muy sensible a valores extremos y su
#     contraste de significación supone normalidad bivariante.
#   · Para comparar el precio entre grupos se usan contrastes no
#     paramétricos (Mann-Whitney / Kruskal-Wallis) con tamaño del efecto,
#     en lugar de t de Student o ANOVA, que suponen normalidad.
#   · Los valores atípicos se detectan con el boxplot ajustado por
#     asimetría, pero NO se sustituyen: son viviendas reales (grandes o
#     caras), no errores de medida.
# ==============================================================


# ==============================================================
# 0. INSTALACIÓN Y CARGA DE LIBRERÍAS
# ==============================================================
rm(list = ls())
graphics.off()


if (!requireNamespace("pacman", quietly = TRUE)) {
  install.packages("pacman")
}

# Paquetes que se cargan (attach). Todos los paquetes del análisis se
# cargan aquí, en un único sitio.
pacman::p_load(
  tidyverse, skimr, naniar, corrplot,
  plotly, scales, gridExtra, moments, viridis, nortest,
  robustbase, VIM, fastDummies,
  DescTools, vcd, FactoMineR, factoextra,
  ggrepel, cluster, dendextend
)

# Paquetes que solo se usan con la sintaxis paquete::función. Se instalan
# si faltan, pero NO se cargan, para evitar que enmascaren funciones de
# otros paquetes (MASS::select tapa a dplyr::select, mclust::map tapa a
# purrr::map, fastcluster::hclust sustituye a stats::hclust...).
for (pkg in c("MASS", "car", "mclust", "fastcluster")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}


# ------------------------------------------------------------------
# FUNCIONES AUXILIARES (se usan en todo el script)
# ------------------------------------------------------------------

# Formato homogéneo de p-valores para tablas y subtítulos
fmt_p <- function(p) {
  ifelse(is.na(p), "p = NA",
         ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))
}

# Interpretación de la fuerza de asociación (V de Cramér, Phi, |rho|...)
# Umbrales habituales de Cohen: 0.10 / 0.30 / 0.50
interpretar_fuerza <- function(x) {
  case_when(
    is.na(x)      ~ NA_character_,
    abs(x) < 0.10 ~ "Insignificante",
    abs(x) < 0.30 ~ "Débil",
    abs(x) < 0.50 ~ "Moderada",
    TRUE          ~ "Fuerte"
  )
}

# Kruskal-Wallis: ¿difiere la distribución de y entre los grupos de g?
# Tamaño del efecto: eta^2_H = (H - k + 1) / (n - k), proporción de la
# variabilidad de los rangos explicada por el grupo.
# Umbrales orientativos: 0.01 pequeño, 0.06 moderado, 0.14 grande.
interpretar_eta2 <- function(e) {
  case_when(
    is.na(e)  ~ NA_character_,
    e < 0.01  ~ "Insignificante",
    e < 0.06  ~ "Pequeño",
    e < 0.14  ~ "Moderado",
    TRUE      ~ "Grande"
  )
}

kw_resumen <- function(y, g) {
  ok <- !is.na(y) & !is.na(g)
  y  <- y[ok]
  g  <- droplevels(as.factor(g[ok]))
  k  <- nlevels(g)
  n  <- length(y)
  if (k < 2) {
    return(tibble(H = NA_real_, gl = NA_real_, p_valor = NA_real_,
                  eta2_H = NA_real_, Efecto = NA_character_))
  }
  kt   <- kruskal.test(y, g)
  H    <- unname(kt$statistic)
  eta2 <- max(0, (H - k + 1) / (n - k))
  tibble(H = H, gl = k - 1, p_valor = kt$p.value,
         eta2_H = eta2, Efecto = interpretar_eta2(eta2))
}

# Mann-Whitney (Wilcoxon de rangos) para dos grupos.
# Tamaño del efecto: correlación biserial de rangos r = 2U/(n1*n2) - 1
# (r > 0: el primer nivel de g tiende a tener valores mayores).
wilcox_resumen <- function(y, g) {
  ok <- !is.na(y) & !is.na(g)
  y  <- y[ok]
  g  <- droplevels(as.factor(g[ok]))
  if (nlevels(g) != 2) stop("wilcox_resumen() necesita exactamente 2 grupos")
  wt <- wilcox.test(y ~ g, exact = FALSE)
  n1 <- sum(g == levels(g)[1])
  n2 <- sum(g == levels(g)[2])
  r_rb <- 2 * unname(wt$statistic) / (n1 * n2) - 1
  tibble(n1 = n1, n2 = n2, W = unname(wt$statistic), p_valor = wt$p.value,
         r_biserial = r_rb, Efecto = interpretar_fuerza(r_rb))
}

# V de Cramér (única implementación del script).
# corregida = TRUE aplica la corrección de sesgo de Bergsma (2013): la V
# clásica está sesgada al alza en tablas grandes y poco pobladas, lo que
# favorece artificialmente a las variables con muchas categorías
# (p. ej., Neighborhood, con 25 barrios). Para RANKINGS entre variables
# con distinto número de categorías debe usarse la versión corregida.
v_cramer <- function(tabla, corregida = TRUE) {
  tabla <- tabla[rowSums(tabla) > 0, colSums(tabla) > 0, drop = FALSE]
  r <- nrow(tabla); k <- ncol(tabla); n <- sum(tabla)
  if (r < 2 || k < 2 || n < 2) return(NA_real_)
  chi2 <- unname(suppressWarnings(chisq.test(tabla, correct = FALSE)$statistic))
  phi2 <- chi2 / n
  if (!corregida) return(sqrt(phi2 / (min(r, k) - 1)))
  phi2_c <- max(0, phi2 - (k - 1) * (r - 1) / (n - 1))
  r_c    <- r - (r - 1)^2 / (n - 1)
  k_c    <- k - (k - 1)^2 / (n - 1)
  den    <- min(k_c - 1, r_c - 1)
  if (den <= 0) return(NA_real_)
  sqrt(phi2_c / den)
}


# Tema gráfico personalizado
theme_hp <- theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0),
    plot.subtitle = element_text(color = "grey40", size = 10),
    axis.title = element_text(size = 10),
    legend.title = element_text(face = "bold", size = 9),
    strip.text = element_text(face = "bold")
  )

# ------------------------------------------------------------------
# RUTAS Y FIGURAS
# El directorio de trabajo debe ser la carpeta raíz del proyecto
# (la que contiene data/, R/ y figures/).
# ------------------------------------------------------------------
dir_datos   <- "data"
dir_figuras <- "figures"

# Las figuras principales se guardan en figures/ (las que usa el README).
# Poner FALSE para no guardarlas.
GUARDAR_FIGURAS <- TRUE
guardar_fig <- function(p, nombre, ancho = 9, alto = 5.5) {
  if (!GUARDAR_FIGURAS) return(invisible(NULL))
  dir.create(dir_figuras, showWarnings = FALSE)
  ggsave(file.path(dir_figuras, paste0(nombre, ".png")), p,
         width = ancho, height = alto, dpi = 150, bg = "white")
}

set.seed(123)

# ==============================================================
# a) PREPARACIÓN DE LOS DATOS
# ==============================================================

# --------------------------------------------------------------
# a.1) DESCRIPCIÓN DEL CONJUNTO ORIGINAL
# --------------------------------------------------------------
cat(strrep("=", 65), "\n")
cat("NOMBRE   : House Prices – Advanced Regression Techniques\n")
cat("FUENTE   : Kaggle\n")
cat("ENLACE   : https://www.kaggle.com/competitions/\n")
cat("           house-prices-advanced-regression-techniques\n")
cat("CONTEXTO : Precios de venta de viviendas residenciales\n")
cat("           en Ames, Iowa (EE.UU.) — años 2006-2010\n")
cat(strrep("=", 65), "\n\n")

# Datos: data/train.csv (descargar de Kaggle, ver README)
ruta_csv <- file.path(dir_datos, "train.csv")
if (!file.exists(ruta_csv)) {
  stop("No se encuentra ", ruta_csv, ". Descarga train.csv de Kaggle en la carpeta data/ ",
       "y fija como directorio de trabajo la carpeta raíz del proyecto (ver README).")
}
train_raw <- read.csv(ruta_csv, header = TRUE, stringsAsFactors = FALSE)

n_obs  <- nrow(train_raw)
n_vars <- ncol(train_raw)
n_num  <- sum(sapply(train_raw, is.numeric))
n_chr  <- sum(sapply(train_raw, is.character))

cat(sprintf("Número de individuos (filas)     : %d\n",   n_obs))
cat(sprintf("Número de variables (columnas)   : %d\n",   n_vars))
cat(sprintf("  - Variables numéricas          : %d\n",   n_num))
cat(sprintf("  - Variables de texto (categ.)  : %d\n\n", n_chr))

cat("Variables del dataset:\n")
print(names(train_raw))

cat("\nPrimeras 5 filas (primeras 10 columnas):\n")
print(head(train_raw[, 1:10], 5))


# --------------------------------------------------------------
# a.2) TRANSFORMACIÓN, LIMPIEZA E IMPUTACIÓN
# --------------------------------------------------------------
train <- train_raw  # copia de trabajo: train_raw queda intacto

# Renombrar variables con nombres no sintácticos en R
train <- train %>%
  rename(FlrSF_1st  = X1stFlrSF,
         FlrSF_2nd  = X2ndFlrSF,
         Porch_3Ssn = X3SsnPorch)

# ==============================================================================
# ---> ELIMINACIÓN DE LAS DOS VENTAS ANÓMALAS CONOCIDAS
# ==============================================================================
# El autor del dataset (De Cock, 2011) advierte de viviendas de más de
# 4000 sq ft. Aquí eliminamos solo las 2 que, además, se vendieron a un
# precio anormalmente bajo (ventas parciales): son las únicas que
# contradicen la relación superficie-precio del resto de los datos.
# Es la ÚNICA eliminación de observaciones del análisis: el resto de
# valores extremos son viviendas reales y se conservan (ver PASO 9).
train <- train %>%
  filter(!(GrLivArea > 4000 & SalePrice < 300000))

n_eliminadas <- nrow(train_raw) - nrow(train)
cat(sprintf("\nSe han eliminado %d ventas anómalas (GrLivArea > 4000 y SalePrice < 300.000).\n",
            n_eliminadas))
# ==============================================================================


# --- PASO 1: Diagnóstico de valores NA (datos brutos) ---------
# IMPORTANTE: en este dataset la mayoría de NA NO son datos perdidos.
# Según el diccionario de datos, NA en PoolQC, Alley, Fence, GarageType,
# BsmtQual, etc. significa que la vivienda NO TIENE esa característica
# (sin piscina, sin callejón, sin garaje...). Por eso NO se eliminan
# variables por su porcentaje de NA: primero se recodifican los NA
# estructurales (PASO 2) y solo después se miden los perdidos reales.
miss_df <- data.frame(
  Variable    = names(train),
  N_NA        = colSums(is.na(train)),
  Pct_NA      = round(100 * colMeans(is.na(train)), 2)
) %>%
  filter(N_NA > 0) %>%
  arrange(desc(Pct_NA))

cat("\n--- NA brutos por variable (antes de la recodificación semántica) ---\n")
print(miss_df, row.names = FALSE)

p_miss <- gg_miss_var(train, show_pct = TRUE) +
  labs(
    title    = "Porcentaje de NA por variable (datos brutos)",
    subtitle = str_wrap(sprintf(paste0("n = %d viviendas, %d variables. La mayoría de NA significan ",
                              "'no tiene la característica', no dato perdido"),
                       nrow(train), ncol(train)), 90),
    y = "% NA"
  ) + theme_hp
print(p_miss)


# --- PASO 2: Recodificación semántica de los NA estructurales ---
# Categóricas: NA = "no tiene la característica" -> nivel "None"
na_none_cat <- c(
  "Alley", "MasVnrType", "BsmtQual", "BsmtCond",
  "BsmtExposure", "BsmtFinType1", "BsmtFinType2", "FireplaceQu",
  "GarageType", "GarageFinish", "GarageQual", "GarageCond",
  "PoolQC", "Fence", "MiscFeature"
)
na_none_cat <- intersect(na_none_cat, names(train))

for (v in na_none_cat) {
  train[[v]][is.na(train[[v]])] <- "None"
}

# Numéricas: NA = "no tiene la característica" -> 0
# (área de mampostería, superficies y baños de sótano, plazas y área de garaje)
na_zero_num <- c(
  "MasVnrArea", "BsmtFinSF1", "BsmtFinSF2", "BsmtUnfSF",
  "TotalBsmtSF", "BsmtFullBath", "BsmtHalfBath",
  "GarageCars", "GarageArea"
)
for (v in na_zero_num) {
  train[[v]][is.na(train[[v]])] <- 0
}

# GarageYrBlt: NA = vivienda sin garaje, por lo que el año no está
# definido. Imputar 0 crearía un "año 0" absurdo que distorsiona medias,
# varianzas y correlaciones. Además, la variable es casi redundante con
# YearBuilt (la mayoría de garajes se construyen con la casa), así que
# se elimina del análisis.
rho_garage_year <- cor(train$GarageYrBlt, train$YearBuilt,
                       method = "spearman", use = "complete.obs")
cat(sprintf("\nGarageYrBlt eliminada: NA estructurales (sin garaje) y rho de Spearman con YearBuilt = %.2f\n",
            rho_garage_year))
train <- train %>% dplyr::select(-GarageYrBlt)

# Electrical tiene un único NA real: se imputa por la moda
moda_elec <- names(which.max(table(train$Electrical)))
train$Electrical[is.na(train$Electrical)] <- moda_elec

# Perdidos REALES que quedan tras la recodificación
miss_real <- data.frame(
  Variable = names(train),
  N_NA     = colSums(is.na(train)),
  Pct_NA   = round(100 * colMeans(is.na(train)), 2)
) %>%
  filter(N_NA > 0)

cat("\n--- Valores perdidos REALES tras la recodificación semántica ---\n")
print(miss_real, row.names = FALSE)
cat("Solo LotFrontage tiene perdidos reales relevantes: se imputan en el PASO 6 (k-NN).\n")


# --- PASO 3: Feature Engineering ------------------------------
# Se crean ANTES de convertir YrSold a factor, porque las operaciones
# aritméticas requieren valores numéricos.

# Transformación de Box-Cox de SalePrice.
# lambda se estima por máxima verosimilitud (MASS::boxcox). Un lambda
# próximo a 0 indica que la transformación óptima es casi el logaritmo.
precio_limpio <- train$SalePrice[!is.na(train$SalePrice) & train$SalePrice > 0]
b_cox <- MASS::boxcox(lm(precio_limpio ~ 1), plotit = FALSE,
                      lambda = seq(-1, 1, by = 0.01))
lambda_opt <- b_cox$x[which.max(b_cox$y)]
cat(sprintf("\nLambda óptimo de Box-Cox para SalePrice: %.2f\n", lambda_opt))

train <- train %>%
  mutate(
    SalePrice_BC  = (SalePrice^lambda_opt - 1) / lambda_opt,
    HouseAge      = YrSold - YearBuilt,
    RemodAge      = YrSold - YearRemodAdd,
    TotalSF       = TotalBsmtSF + FlrSF_1st + FlrSF_2nd,
    TotalBaths    = FullBath + 0.5 * HalfBath + BsmtFullBath + 0.5 * BsmtHalfBath,
    HasPool       = factor(ifelse(PoolArea > 0, "Sí", "No"), levels = c("No", "Sí")),
    HasGarage     = factor(ifelse(GarageArea > 0, "Sí", "No"), levels = c("No", "Sí")),
    HasFireplace  = factor(ifelse(Fireplaces > 0, "Sí", "No"), levels = c("No", "Sí")),
    HasBasement   = factor(ifelse(TotalBsmtSF > 0, "Sí", "No"), levels = c("No", "Sí")),
    QualSF        = OverallQual * TotalSF,
    TotalPorchSF  = OpenPorchSF + EnclosedPorch + Porch_3Ssn + ScreenPorch
  )

# Asociación de las variables derivadas con SalePrice.
# Se usa Spearman: SalePrice es muy asimétrico (no normal) y la relación
# con las superficies no es estrictamente lineal. Nota: Spearman es
# invariante a transformaciones monótonas, por lo que daría exactamente
# el mismo valor con SalePrice_BC; no tiene sentido calcular ambas.
new_feats <- c("QualSF", "TotalSF", "TotalBaths",
               "TotalPorchSF", "HouseAge", "RemodAge")

cor_new <- sapply(new_feats, function(v)
  cor(train[[v]], train$SalePrice, method = "spearman")) %>%
  sort(decreasing = TRUE)

cat("\nCorrelación de Spearman de las variables derivadas con SalePrice:\n")
print(round(cor_new, 3))


# --- PASO 4: Conversión al tipo de dato correcto --------------

# MSSubClass: código numérico que representa tipo de vivienda,
# no una magnitud, por lo que la hacemos factor nominal
train$MSSubClass <- factor(train$MSSubClass)

# OverallQual / OverallCond: escala 1–10 con orden real → ordinal
train$OverallQual <- factor(train$OverallQual, levels = 1:10, ordered = TRUE)
train$OverallCond <- factor(train$OverallCond, levels = 1:10, ordered = TRUE)

# MoSold: número del mes → factor con etiquetas legibles
train$MoSold <- factor(train$MoSold, levels = 1:12, labels = month.abb)

# YrSold: año de venta → factor nominal
train$YrSold <- factor(train$YrSold)

# Variables de calidad con escala estandarizada Po-Ex (Poor-Excellent)
# "None" se incluye como primer nivel (casas sin esa característica)
quality_levels <- c("None", "Po", "Fa", "TA", "Gd", "Ex")
ord_qual_vars  <- c(
  "ExterQual", "ExterCond",  "BsmtQual",   "BsmtCond",
  "HeatingQC", "KitchenQual","FireplaceQu",
  "GarageQual","GarageCond"
)
for (v in ord_qual_vars) {
  train[[v]] <- factor(train[[v]], levels = quality_levels, ordered = TRUE)
}

# Resto de variables de texto → factor nominal
chr_vars <- names(train)[sapply(train, is.character)]
train[chr_vars] <- lapply(train[chr_vars], factor)


# --- PASO 5: Variables categóricas casi constantes ------------
# Una variable en la que casi todas las viviendas tienen el mismo valor
# (p. ej., Utilities: 99,9 % "AllPub") no aporta información y produce
# tablas de contingencia casi vacías, con medidas de asociación inestables.
# Criterio: se eliminan las categóricas originales cuya categoría más
# frecuente supera el 95 % de las observaciones. Las indicadoras
# derivadas (HasPool, etc.) se conservan para el análisis descriptivo.
umbral_moda <- 0.95

vars_cat_originales <- names(train)[sapply(train, is.factor)] %>%
  setdiff(c("HasPool", "HasGarage", "HasFireplace", "HasBasement"))

tabla_moda <- tibble(
  Variable = vars_cat_originales,
  Moda     = sapply(vars_cat_originales, function(v) names(which.max(table(train[[v]])))),
  Pct_moda = sapply(vars_cat_originales, function(v) round(100 * max(prop.table(table(train[[v]]))), 1))
) %>%
  arrange(desc(Pct_moda))

vars_casi_constantes <- tabla_moda$Variable[tabla_moda$Pct_moda >= 100 * umbral_moda]

cat(sprintf("\n--- Variables categóricas casi constantes (moda >= %d%%): se eliminan ---\n",
            round(100 * umbral_moda)))
print(tabla_moda %>% filter(Variable %in% vars_casi_constantes), n = Inf)

train <- train %>% dplyr::select(-all_of(vars_casi_constantes))


# --- PASO 6: Imputación k-NN de LotFrontage (perdidos reales) ---
# LotFrontage (metros lineales de calle) tiene un 17,7 % de perdidos
# reales. Se compara la imputación k-NN (VIM, distancia de Gower para
# datos mixtos) con la alternativa simple de la mediana por barrio.
#
# Variables para calcular la distancia entre viviendas: características
# de la PARCELA que determinan su fachada (superficie, forma,
# configuración, barrio, tipo de edificio y zonificación).
# SalePrice se excluye a propósito: usar la variable respuesta para
# imputar un predictor introduciría fuga de información (data leakage)
# en la futura regresión.
#
# Selección de k por validación con enmascaramiento:
#   1. Se toman solo las viviendas con LotFrontage observado.
#   2. Se oculta al azar un 10 % de esos valores (cuyo valor real conocemos).
#   3. Se imputan con cada método y se mide el error (RMSE y MAE).
#   4. Se repite 20 veces y se promedia.
# Así el error se mide sobre valores que el método no ha visto, y se usa
# exactamente la misma función (VIM::kNN) que en la imputación final.
cat("\n", strrep("=", 65), "\n")
cat("PASO 6 — IMPUTACIÓN DE LotFrontage: SELECCIÓN DE k POR VALIDACIÓN\n")
cat(strrep("=", 65), "\n")

dist_vars_lf <- c("LotArea", "LotShape", "LotConfig", "Neighborhood",
                  "BldgType", "MSZoning")

# LotFrontage se lee como entero; se pasa a double porque la mediana de
# un número par de vecinos puede ser x.5 y, si la columna es entera, VIM
# truncaría el valor imputado (pérdida de precisión silenciosa).
train$LotFrontage <- as.double(train$LotFrontage)

datos_lf  <- as.data.frame(train[, c("LotFrontage", dist_vars_lf)])
datos_obs <- datos_lf[!is.na(datos_lf$LotFrontage), ]

k_candidatos <- c(1, 3, 5, 7, 10, 15)
n_rep        <- 20
pct_mask     <- 0.10

set.seed(123)
res_val_lf <- purrr::map_dfr(seq_len(n_rep), function(r) {
  idx_mask <- sample(nrow(datos_obs), round(pct_mask * nrow(datos_obs)))
  verdad   <- datos_obs$LotFrontage[idx_mask]
  tmp      <- datos_obs
  tmp$LotFrontage[idx_mask] <- NA

  # Alternativa simple: mediana del barrio (calculada sin los valores ocultos)
  med_barrio <- tapply(tmp$LotFrontage, tmp$Neighborhood, median, na.rm = TRUE)
  pred_base  <- unname(med_barrio[as.character(tmp$Neighborhood[idx_mask])])
  pred_base[is.na(pred_base)] <- median(tmp$LotFrontage, na.rm = TRUE)

  fila_base <- tibble(Rep = r, Metodo = "Mediana por barrio", k = NA_real_,
                      RMSE = sqrt(mean((pred_base - verdad)^2)),
                      MAE  = mean(abs(pred_base - verdad)))

  filas_knn <- purrr::map_dfr(k_candidatos, function(kk) {
    imp  <- VIM::kNN(tmp, variable = "LotFrontage", k = kk,
                     dist_var = dist_vars_lf, imp_var = FALSE)
    pred <- imp$LotFrontage[idx_mask]
    tibble(Rep = r, Metodo = "k-NN (Gower)", k = kk,
           RMSE = sqrt(mean((pred - verdad)^2)),
           MAE  = mean(abs(pred - verdad)))
  })

  bind_rows(fila_base, filas_knn)
})

resumen_val_lf <- res_val_lf %>%
  group_by(Metodo, k) %>%
  summarise(
    RMSE_media = mean(RMSE),
    RMSE_sd    = sd(RMSE),
    MAE_media  = mean(MAE),
    .groups    = "drop"
  ) %>%
  arrange(RMSE_media)

cat("\nError de imputación de LotFrontage (valores ocultos, 20 repeticiones):\n")
print(resumen_val_lf %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = Inf)

mejor_knn  <- resumen_val_lf %>% filter(Metodo == "k-NN (Gower)") %>% slice_min(RMSE_media, n = 1)
k_optimo   <- mejor_knn$k
rmse_base  <- resumen_val_lf$RMSE_media[resumen_val_lf$Metodo == "Mediana por barrio"]
usar_knn   <- mejor_knn$RMSE_media < rmse_base

cat(sprintf("\n→ Mejor k-NN: k = %d (RMSE = %.2f) | Mediana por barrio: RMSE = %.2f\n",
            k_optimo, mejor_knn$RMSE_media, rmse_base))
cat(sprintf("→ Método elegido: %s (reducción del RMSE = %.1f%%)\n",
            ifelse(usar_knn, sprintf("k-NN con k = %d", k_optimo), "mediana por barrio"),
            100 * (rmse_base - mejor_knn$RMSE_media) / rmse_base))

p_k_lf <- resumen_val_lf %>%
  filter(Metodo == "k-NN (Gower)") %>%
  ggplot(aes(x = k, y = RMSE_media)) +
  geom_hline(yintercept = rmse_base, linetype = "dashed", color = "#D7191C") +
  annotate("text", x = max(k_candidatos), y = rmse_base, label = "Mediana por barrio",
           vjust = -0.6, hjust = 1, color = "#D7191C", size = 3.5) +
  geom_errorbar(aes(ymin = RMSE_media - RMSE_sd, ymax = RMSE_media + RMSE_sd),
                width = 0.4, color = "grey50") +
  geom_line(color = "#2C7BB6", linewidth = 1) +
  geom_point(color = "#2C7BB6", size = 2.5) +
  geom_point(data = mejor_knn, color = "#1A9641", size = 4) +
  scale_x_continuous(breaks = k_candidatos) +
  labs(
    title    = "Selección de k para imputar LotFrontage",
    subtitle = str_wrap(sprintf(paste0("RMSE medio (± 1 desv. típica) al imputar valores ocultos, %d repeticiones. ",
                              "k elegido = %d"), n_rep, k_optimo), 90),
    x = "Número de vecinos (k)", y = "RMSE (pies lineales)"
  ) + theme_hp
print(p_k_lf)

# Imputación final. Se guarda una indicadora de qué valores son imputados,
# por transparencia (y para poder controlar su efecto en la regresión).
train$LotFrontage_imputada <- is.na(train$LotFrontage)

if (usar_knn) {
  train <- VIM::kNN(as.data.frame(train), variable = "LotFrontage", k = k_optimo,
                    dist_var = dist_vars_lf, imp_var = FALSE)
} else {
  train <- train %>%
    group_by(Neighborhood) %>%
    mutate(LotFrontage = if_else(is.na(LotFrontage),
                                 median(LotFrontage, na.rm = TRUE),
                                 as.double(LotFrontage))) %>%
    ungroup()
}
train <- as_tibble(train)

cat(sprintf("LotFrontage: %d valores imputados.\n", sum(train$LotFrontage_imputada)))


# --- PASO 7: Verificación final de valores perdidos -----------
n_na_restantes <- sum(is.na(train))
cat(sprintf("\nValores perdidos tras la imputación: %d\n", n_na_restantes))
if (n_na_restantes > 0) {
  cat("Variables con NAs restantes:\n")
  print(names(which(colSums(is.na(train)) > 0)))
}



# ==============================================================
# a.4) DETECCIÓN DE VALORES ATÍPICOS
# ==============================================================
# Método: boxplot ajustado por asimetría (Hubert y Vandervieren, 2008),
# basado en el medcouple. El boxplot clásico de Tukey supone simetría y,
# en variables con cola derecha larga, marca como atípicos demasiados
# valores perfectamente normales.
#
# DECISIÓN: los atípicos se DETECTAN y se DOCUMENTAN, pero NO se sustituyen.
#   · Son viviendas reales (casas grandes, parcelas enormes, garajes de
#     3-4 plazas), no errores de medida: sustituir su superficie por la de
#     sus vecinos dejaría su precio real asociado a una superficie
#     ficticia y falsearía las relaciones entre variables.
#   · Los errores claros ya se eliminaron (las 2 ventas anómalas).
#   · El resto del análisis usa métodos robustos (Spearman, medianas,
#     contrastes de rangos) y, en PCA y clúster, transformación logarítmica
#     de las variables muy asimétricas.
#   · En TotalBsmtSF y GarageArea, el 0 significa "sin sótano" / "sin
#     garaje": los límites se calculan solo con los valores positivos y los
#     ceros nunca se marcan como atípicos.

out_vars              <- c("GrLivArea", "LotArea", "LotFrontage",
                           "TotalBsmtSF", "GarageArea", "HouseAge")
vars_cero_estructural <- c("TotalBsmtSF", "GarageArea")

cat("\n", strrep("=", 65), "\n")
cat("PASO 8 — DIAGNÓSTICO DE ATÍPICOS (Hubert & Vandervieren)\n")
cat(strrep("=", 65), "\n")

options(mc_doScale_quiet = TRUE)

# --- Justificación visual: Tukey vs Boxplot Ajustado ---
# Tomamos SalePrice como ejemplo de distribución asimétrica positiva
sp_clean <- train$SalePrice[!is.na(train$SalePrice)]
q1 <- quantile(sp_clean, 0.25)
q3 <- quantile(sp_clean, 0.75)
iqr <- q3 - q1
lim_tukey_sup <- q3 + 1.5 * iqr
lim_adj_sup <- robustbase::adjboxStats(sp_clean)$fence[2]

p_justificacion <- ggplot(train, aes(x = SalePrice)) +
  geom_density(fill = "#2C7BB6", alpha = 0.4, color = "black", linewidth = 0.8) +
  geom_vline(xintercept = lim_tukey_sup, color = "#D7191C", linetype = "dashed", linewidth = 1) +
  geom_vline(xintercept = lim_adj_sup, color = "#1A9641", linetype = "solid", linewidth = 1) +
  annotate("text", x = lim_tukey_sup, y = 0.000004, label = "Límite Clásico (Tukey)", color = "#D7191C", angle = 90, vjust = -0.5, size = 3.5, fontface = "bold") +
  annotate("text", x = lim_adj_sup, y = 0.000004, label = "Límite Ajustado (Medcouple)", color = "#1A9641", angle = 90, vjust = -0.5, size = 3.5, fontface = "bold") +
  scale_x_continuous(labels = label_dollar()) +
  labs(
    title = "Justificación: Método Clásico vs Boxplot Ajustado por Asimetría",
    subtitle = str_wrap(sprintf(paste0("Atípicos superiores de SalePrice: Tukey = %d viviendas | ",
                              "Boxplot ajustado = %d viviendas.\n",
                              "El método clásico asume simetría y marca demasiados valores en la cola derecha."),
                       sum(sp_clean > lim_tukey_sup), sum(sp_clean > lim_adj_sup)), 90),
    x = "Precio de Venta (USD)", y = "Densidad"
  ) + theme_hp

print(p_justificacion)

# --- Aplicación del método (solo detección) ---
detectar_atipicos <- function(x, excluir_ceros = FALSE) {
  base   <- if (excluir_ceros) x[!is.na(x) & x > 0] else x[!is.na(x)]
  fences <- robustbase::adjboxStats(base)$fence
  flag   <- !is.na(x) & (x < fences[1] | x > fences[2])
  if (excluir_ceros) flag[!is.na(x) & x == 0] <- FALSE
  list(fences = fences, flag = flag)
}

det_out <- lapply(out_vars, function(v)
  detectar_atipicos(train[[v]], excluir_ceros = v %in% vars_cero_estructural))
names(det_out) <- out_vars

flags_atipicos <- sapply(det_out, `[[`, "flag")

diag_out <- tibble(
  Variable = out_vars,
  Lim_Inf  = sapply(det_out, function(d) round(d$fences[1], 1)),
  Lim_Sup  = sapply(det_out, function(d) round(d$fences[2], 1)),
  N_inf    = sapply(out_vars, function(v) sum(det_out[[v]]$flag & train[[v]] < det_out[[v]]$fences[1])),
  N_sup    = sapply(out_vars, function(v) sum(det_out[[v]]$flag & train[[v]] > det_out[[v]]$fences[2])),
  Pct_out  = round(100 * colMeans(flags_atipicos), 1)
) %>%
  arrange(desc(Pct_out))

cat("\nLímites del boxplot ajustado y número de atípicos por variable:\n")
print(diag_out, n = Inf)

# Nº de variables en las que cada vivienda es atípica
train$N_atipicos <- rowSums(flags_atipicos)

# ¿Son errores o viviendas reales? Si fueran errores de registro, su
# precio no guardaría relación con el valor extremo. Se compara, para cada
# variable, el precio mediano de los atípicos SUPERIORES e INFERIORES con
# el del resto de viviendas. (Juntar atípicos superiores e inferiores en
# un solo grupo mezclaría efectos opuestos.)
perfil_atipicos <- purrr::map_dfr(out_vars, function(v) {
  x   <- train[[v]]
  f   <- det_out[[v]]$fences
  sup <- det_out[[v]]$flag & x > f[2]
  inf <- det_out[[v]]$flag & x < f[1]
  tibble(
    Variable          = v,
    N_sup             = sum(sup),
    Precio_atip_sup   = if (any(sup)) median(train$SalePrice[sup]) else NA_real_,
    N_inf             = sum(inf),
    Precio_atip_inf   = if (any(inf)) median(train$SalePrice[inf]) else NA_real_,
    Precio_resto      = median(train$SalePrice[!det_out[[v]]$flag])
  )
})

cat("\nPrecio mediano de las viviendas atípicas frente al resto:\n")
print(perfil_atipicos %>% mutate(across(starts_with("Precio"), ~ dollar(.x))), n = Inf)
cat("Lectura: si los atípicos superiores en superficie se venden más caros y los\n")
cat("inferiores más baratos, el valor extremo es coherente con el precio: son viviendas\n")
cat("reales fuera de lo común, no errores de registro. Por eso se conservan.\n")

# --- Visualización: valores marcados como atípicos ---
df_atip <- purrr::map_dfr(out_vars, function(v) {
  tibble(Variable = v, Valor = train[[v]], Atipico = det_out[[v]]$flag)
})
df_fences <- diag_out %>%
  dplyr::select(Variable, Lim_Inf, Lim_Sup) %>%
  pivot_longer(-Variable, names_to = "Limite", values_to = "Valor") %>%
  # El límite inferior solo se dibuja si cae dentro del rango observado
  left_join(df_atip %>% group_by(Variable) %>% summarise(minimo = min(Valor), .groups = "drop"),
            by = "Variable") %>%
  filter(Valor >= minimo)

p_atipicos <- ggplot(df_atip, aes(x = "", y = Valor)) +
  geom_jitter(aes(color = Atipico), width = 0.25, alpha = 0.5, size = 1) +
  geom_hline(data = df_fences, aes(yintercept = Valor),
             linetype = "dashed", color = "grey30") +
  facet_wrap(~ Variable, scales = "free_y", nrow = 2) +
  scale_color_manual(values = c(`FALSE` = "#74ADD1", `TRUE` = "#D7191C"),
                     labels = c("Dentro de los límites", "Atípico"), name = NULL) +
  scale_y_continuous(labels = label_comma()) +
  labs(
    title    = "Valores atípicos según el boxplot ajustado (se conservan)",
    subtitle = str_wrap(paste0("Líneas discontinuas: límites ajustados por asimetría. En TotalBsmtSF y GarageArea ",
                      "los ceros (sin sótano / sin garaje) no se evalúan"), 90),
    x = NULL, y = "Valor"
  ) +
  theme_hp + theme(legend.position = "bottom")
print(p_atipicos)


# --- PASO 9: Estandarización de variables numéricas (Z-Score) --
# Se crean copias estandarizadas (media 0, desviación 1) para modelos que
# las necesiten. No sustituyen a las originales.
cat("\nPASO 9 — Estandarización Z-Score\n")
vars_a_escalar <- c("GrLivArea", "LotArea", "TotalBsmtSF", "TotalSF")

for (v in vars_a_escalar) {
  train[[paste0(v, "_z")]] <- as.numeric(scale(train[[v]]))
}

# --- PASO 10: One Hot Encoding (Evitando Dummy Variable Trap) ---
cat("\nPASO 10 — One Hot Encoding (fastDummies)\n")
vars_categoricas_clave <- c("Neighborhood", "BldgType", "SaleCondition")

# Se elimina la primera categoría (categoría de referencia) para evitar
# multicolinealidad perfecta (trampa de las variables ficticias)
train <- dummy_cols(train,
                    select_columns = vars_categoricas_clave,
                    remove_first_dummy = TRUE,
                    remove_selected_columns = FALSE) # Se conservan para el EDA
cat("Variables dummy de Neighborhood, BldgType y SaleCondition creadas.\n")


# --- PASO 11: Verificación de reglas lógicas ------------------
# Se comprueban reglas de coherencia interna del dataset. Si alguna se
# incumple, se muestran las viviendas afectadas para revisarlas a mano:
# no se corrigen automáticamente, porque una corrección automática puede
# introducir valores tan falsos como el error original.
cat("\n--- PASO 11: Verificación de reglas lógicas ---\n")

reglas_vivienda <- tribble(
  ~Regla,                                         ~Expresion,
  "Precio positivo",                              "SalePrice > 0",
  "Superficie de parcela positiva",               "LotArea > 0",
  "Sup. habitable >= planta baja",                "GrLivArea >= FlrSF_1st",
  "Sup. habitable = P.baja + P.alta + baja cal.", "GrLivArea == FlrSF_1st + FlrSF_2nd + LowQualFinSF",
  "Construida antes de la venta",                 "YearBuilt <= YrSold_num",
  "Reforma posterior a la construcción",          "YearRemodAdd >= YearBuilt",
  "Garaje: área 0 <=> tipo 'None'",               "(GarageArea == 0) == (GarageType == 'None')",
  "Sótano: área 0 <=> calidad 'None'",            "(TotalBsmtSF == 0) == (BsmtQual == 'None')"
)

datos_reglas <- train %>% mutate(YrSold_num = as.integer(as.character(YrSold)))

violaciones <- reglas_vivienda %>%
  mutate(
    Cumple_vec    = purrr::map(Expresion, ~ with(datos_reglas, eval(parse(text = .x)))),
    N_violaciones = purrr::map_int(Cumple_vec, ~ sum(!.x, na.rm = TRUE)),
    Ids           = purrr::map_chr(Cumple_vec, ~ paste(head(datos_reglas$Id[which(!.x)], 10), collapse = ", "))
  ) %>%
  dplyr::select(Regla, N_violaciones, Ids)

print(violaciones, n = Inf)

if (sum(violaciones$N_violaciones) > 0) {
  warning("Hay viviendas que incumplen alguna regla lógica: revisar los Id indicados.")
} else {
  cat("\n✓ Datos lógicamente consistentes: no se detectan violaciones.\n")
}




# --------------------------------------------------------------
# a.3) RESUMEN FINAL DEL CONJUNTO
# --------------------------------------------------------------
cat("\n", strrep("=", 65), "\n")
cat("RESUMEN FINAL (TRAS PREPROCESADO)\n")
cat(strrep("=", 65), "\n")
cat(sprintf("Individuos                : %d\n",  nrow(train)))
# Columnas auxiliares (dummies, z-scores e indicadoras de control)
cols_auxiliares <- grep("(_z$|^Neighborhood_|^BldgType_|^SaleCondition_|^N_atipicos$|_imputada$)",
                        names(train), value = TRUE)

train_resumen <- train %>% dplyr::select(-all_of(cols_auxiliares))

cat(sprintf("Variables totales         : %d\n",  ncol(train_resumen)))
cat(sprintf("  - Numéricas             : %d\n",  sum(sapply(train_resumen, is.numeric))))
cat(sprintf("  - Factor / Ordinal      : %d\n",  sum(sapply(train_resumen, is.factor))))
cat(sprintf("  - Valores perdidos      : %d\n",  sum(is.na(train_resumen))))

print(skim(train_resumen))

# Se guarda el conjunto preprocesado para el script de modelización
# (02_modelizacion.R), que parte exactamente de estos datos.
saveRDS(train, file.path(dir_datos, "train_preprocesado.rds"))
cat("\nDatos preprocesados guardados en 'data/train_preprocesado.rds'.\n")


# ==============================================================
# b) ANÁLISIS EXPLORATORIO DE DATOS (EDA)
# ==============================================================

# ==============================================================
# b.1) ESTUDIO DESCRIPTIVO
# ==============================================================


# ------------------------------------------------------------------
# BLOQUE 0 — Prueba de normalidad y QQ-Plots con Bandas de Confianza
# ------------------------------------------------------------------
cat("\n", strrep("=", 65), "\n")
cat("ANÁLISIS DE NORMALIDAD: ORIGINAL VS BOX-COX\n")
cat(strrep("=", 65), "\n")

# Evaluación visual: QQ-Plots con bandas de confianza de la librería 'car'
par(mfrow = c(1, 2))
car::qqPlot(train$SalePrice, pch = 19, col = "#D7191C",
            main = "QQ-Plot: SalePrice Original",
            xlab = "Cuantiles teóricos", ylab = "Cuantiles muestrales")

car::qqPlot(train$SalePrice_BC, pch = 19, col = "#2C7BB6",
            main = paste0("QQ-Plot: SalePrice (Box-Cox, λ=", round(lambda_opt,2), ")"),
            xlab = "Cuantiles teóricos", ylab = "Cuantiles muestrales")
par(mfrow = c(1, 1)) # Restaurar panel gráfico

# Evaluación analítica: Test de Lilliefors sobre la variable original vs transformada
precio_valido <- train$SalePrice[!is.na(train$SalePrice)]
precio_bc_valido <- train$SalePrice_BC[!is.na(train$SalePrice_BC)]

test_orig <- nortest::lillie.test(precio_valido)
test_bc <- nortest::lillie.test(precio_bc_valido)

cat(sprintf("Test Lilliefors (Original) : D = %.3f, p-valor = %.2e\n",
            test_orig$statistic, test_orig$p.value))
cat(sprintf("Test Lilliefors (Box-Cox)  : D = %.3f, p-valor = %.2e\n",
            test_bc$statistic, test_bc$p.value))

cat("\nInterpretación:\n")
cat("  · Se rechaza la normalidad en ambos casos. Con n ≈ 1.450 el test es muy potente\n")
cat("    y detecta desviaciones pequeñas, así que el p-valor por sí solo no mide\n")
cat("    'cuánto' se aleja de la normal.\n")
cat("  · La comparación útil es el estadístico D (distancia máxima a la normal) y el\n")
cat("    QQ-plot: tras Box-Cox, D se reduce mucho y los puntos se ajustan a la recta\n")
cat("    salvo en las colas. La variable transformada está mucho más cerca de la normal.\n")
cat(sprintf("  · lambda = %.2f es próximo a 0, por lo que la transformación óptima es\n", lambda_opt))
cat("    prácticamente el logaritmo del precio.\n\n")


# ------------------------------------------------------------------
# BLOQUE 1 — Distribución de la variable respuesta: SalePrice
# ------------------------------------------------------------------
p_sp1 <- ggplot(train, aes(x = SalePrice)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 fill = "#2C7BB6", alpha = 0.75, color = "white") +
  geom_density(color = "#D7191C", linewidth = 1.1) +
  scale_x_continuous(labels = label_dollar()) +
  labs(
    title    = "Distribución de SalePrice (precio de venta)",
    subtitle = str_wrap(sprintf("n = %d  |  Media = %s  |  Mediana = %s  |  Asimetría = %.2f  |  Curtosis = %.2f (normal = 3)",
                       nrow(train),
                       dollar(round(mean(train$SalePrice))),
                       dollar(median(train$SalePrice)),
                       skewness(train$SalePrice),
                       kurtosis(train$SalePrice)), 65),
    x = "Precio de venta (USD)", y = "Densidad"
  ) + theme_hp

p_sp2 <- ggplot(train, aes(x = SalePrice_BC)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 fill = "#1A9641", alpha = 0.75, color = "white") +
  geom_density(color = "#D7191C", linewidth = 1.1) +
  labs(
    title    = sprintf("Distribución de SalePrice (Box-Cox, λ = %.2f)", lambda_opt),
    subtitle = str_wrap(sprintf("Lambda estimado por máxima verosimilitud | Asimetría = %.2f | Curtosis = %.2f (normal = 3)",
                       skewness(train$SalePrice_BC),
                       kurtosis(train$SalePrice_BC)), 65),
    x = "SalePrice transformado (Box-Cox)", y = "Densidad"
  ) + theme_hp

grid.arrange(p_sp1, p_sp2, ncol = 2,
             top = "Variable respuesta: SalePrice original y transformación Box-Cox óptima")
guardar_fig(arrangeGrob(p_sp1, p_sp2, ncol = 2), "01_distribucion_precio", ancho = 14, alto = 5)



# ------------------------------------------------------------------
# BLOQUE 2 — Tabla de estadísticos descriptivos (vars. numéricas)
# ------------------------------------------------------------------
num_vars_key <- c(
  "SalePrice", "LotArea",    "LotFrontage", "GrLivArea",
  "TotalSF",   "TotalBsmtSF","FlrSF_1st",   "FlrSF_2nd",
  "GarageArea","TotalBaths", "HouseAge",    "RemodAge",
  "Fireplaces","TotRmsAbvGrd","WoodDeckSF", "OpenPorchSF"
)

stats_tbl <- train %>%
  dplyr::select(all_of(num_vars_key)) %>%
  pivot_longer(everything(), names_to = "Variable", values_to = "Valor") %>%
  group_by(Variable) %>%
  summarise(
    N       = sum(!is.na(Valor)),
    Media   = round(mean(Valor,            na.rm = TRUE), 1),
    Mediana = round(median(Valor,          na.rm = TRUE), 1),
    DT      = round(sd(Valor,             na.rm = TRUE), 1),
    Min     = round(min(Valor,            na.rm = TRUE), 1),
    Q1      = round(quantile(Valor, 0.25, na.rm = TRUE), 1),
    Q3      = round(quantile(Valor, 0.75, na.rm = TRUE), 1),
    Max     = round(max(Valor,            na.rm = TRUE), 1),
    RIC     = round(IQR(Valor,            na.rm = TRUE), 1),
    Asim    = round(skewness(Valor,       na.rm = TRUE), 2),
    Kurt    = round(kurtosis(Valor,       na.rm = TRUE), 2),  # normal = 3
    .groups = "drop"
  ) %>%
  arrange(desc(abs(Asim)))

cat("\nTabla de estadísticos descriptivos — variables numéricas clave:\n")
print(stats_tbl, n = Inf)
cat("\nLectura: las variables con |asimetría| > 1 (cola derecha larga) se resumen mejor\n")
cat("con la mediana y el rango intercuartílico (RIC) que con la media y la desviación típica,\n")
cat("que están infladas por los valores extremos.\n")



# ------------------------------------------------------------------
# BLOQUE 3 — Histogramas en mosaico (variables numéricas clave)
# ------------------------------------------------------------------
hist_vars <- c(
  "LotArea", "GrLivArea", "TotalBsmtSF", "GarageArea",
  "TotalSF", "TotalBaths","HouseAge",    "LotFrontage"
)

plots_hist <- lapply(hist_vars, function(v) {
  ggplot(train, aes(x = .data[[v]])) +
    geom_histogram(bins = 40, fill = "#4393C3", alpha = 0.85, color = "white") +
    scale_x_continuous(labels = label_comma()) +
    labs(title = v, x = NULL, y = "Frec.") +
    theme_minimal(base_size = 8) +
    theme(plot.title = element_text(face = "bold", size = 9))
})

do.call(grid.arrange, c(plots_hist, ncol = 4,
                        top = "Distribución de variables numéricas clave"))


# ------------------------------------------------------------------
# BLOQUE 4 — Boxplot: SalePrice por calidad general (OverallQual)
# ------------------------------------------------------------------
# Contraste: Kruskal-Wallis (no paramétrico, no supone normalidad).
# Como OverallQual es ordinal, también se da la rho de Spearman, que
# mide si el precio crece de forma monótona con la calidad.
kw_qual  <- kw_resumen(train$SalePrice, train$OverallQual)
rho_qual <- cor(as.numeric(train$OverallQual), train$SalePrice, method = "spearman")

p_qual <- ggplot(train, aes(x = OverallQual, y = SalePrice, fill = OverallQual)) +
  geom_boxplot(outlier.alpha = 0.35, outlier.size = 0.8) +
  scale_y_continuous(labels = label_dollar()) +
  scale_fill_viridis_d(option = "plasma") +
  labs(
    title    = "Precio de venta por Calidad General (OverallQual)",
    subtitle = str_wrap(sprintf(paste0("Escala ordinal: 1 = Muy deficiente → 10 = Excelente  |  ",
                              "Kruskal-Wallis: %s, eta2_H = %.2f (%s)  |  rho de Spearman = %.2f"),
                       fmt_p(kw_qual$p_valor), kw_qual$eta2_H, kw_qual$Efecto, rho_qual), 90),
    x = "Calidad general", y = "Precio de venta (USD)"
  ) +
  theme_hp + theme(legend.position = "none")
print(p_qual)
guardar_fig(p_qual, "02_precio_por_calidad")


# ------------------------------------------------------------------
# BLOQUES 5 y 6 — Scatterplots: SalePrice vs superficie
# ------------------------------------------------------------------
# Se usa Spearman (no Pearson): SalePrice no es normal y la dispersión del
# precio aumenta con la superficie (heterocedasticidad). La recta MCO se
# muestra solo como referencia visual de la tendencia.
scatter_precio <- function(var_x, titulo, etiqueta_x) {
  rho <- cor(train[[var_x]], train$SalePrice, method = "spearman")
  ggplot(train, aes(x = .data[[var_x]], y = SalePrice,
                    color = as.numeric(OverallQual))) +
    geom_point(alpha = 0.45, size = 1.5) +
    geom_smooth(method = "lm", formula = y ~ x, color = "black",
                se = TRUE, linewidth = 0.9, linetype = "dashed") +
    scale_y_continuous(labels = label_dollar()) +
    scale_x_continuous(labels = label_comma()) +
    scale_color_viridis_c(option = "plasma", name = "Calidad\nGeneral") +
    labs(
      title    = titulo,
      subtitle = str_wrap(sprintf(paste0("rho de Spearman = %.3f  |  La dispersión del precio crece con la ",
                                "superficie: la recta es solo una referencia visual"), rho), 90),
      x = etiqueta_x, y = "Precio de venta (USD)"
    ) + theme_hp
}

p_scatter1 <- scatter_precio("GrLivArea", "SalePrice vs Superficie habitable (GrLivArea)",
                             "Superficie habitable (sq ft)")
print(p_scatter1)

p_scatter2 <- scatter_precio("TotalSF",
                             "SalePrice vs Superficie Total (TotalSF = sótano + P.baja + P.alta)",
                             "Superficie total (sq ft)")
print(p_scatter2)


# ------------------------------------------------------------------
# BLOQUE 7 — Precio mediano por Neighborhood (todos los barrios)
# ------------------------------------------------------------------
# Atención a los barrios con pocas ventas (n pequeño): su mediana es
# poco fiable y no debe interpretarse sola.
kw_barrio <- kw_resumen(train$SalePrice, train$Neighborhood)

p_neigh <- train %>%
  group_by(Neighborhood) %>%
  summarise(median_price = median(SalePrice), n = n(), .groups = "drop") %>%
  mutate(Neighborhood = fct_reorder(Neighborhood, median_price)) %>%
  ggplot(aes(x = Neighborhood, y = median_price, fill = median_price)) +
  geom_col() +
  geom_text(aes(label = paste0("n=", n)),
            hjust = -0.1, size = 2.7, color = "grey30") +
  scale_y_continuous(labels = label_dollar(),
                     expand = expansion(mult = c(0, 0.18))) +
  scale_fill_viridis_c(option = "magma", labels = label_dollar(),
                       name = "Precio\nmediano") +
  coord_flip() +
  labs(
    title    = "Precio mediano de venta por Barrio (Neighborhood)",
    subtitle = str_wrap(sprintf(paste0("Ordenado de menor a mayor precio mediano  |  Kruskal-Wallis: %s, ",
                              "eta2_H = %.2f (%s)"),
                       fmt_p(kw_barrio$p_valor), kw_barrio$eta2_H, kw_barrio$Efecto), 90),
    x = NULL, y = "Precio mediano (USD)"
  ) + theme_hp
print(p_neigh)
guardar_fig(p_neigh, "03_precio_por_barrio", alto = 7)


# ------------------------------------------------------------------
# BLOQUE 8 — Evolución del precio según la antigüedad de la casa
# ------------------------------------------------------------------
# Se usa loess (suavizado local) porque la relación no es lineal: el
# precio cae con la antigüedad, pero se estabiliza en las casas antiguas.
p_age <- ggplot(train, aes(x = HouseAge, y = SalePrice)) +
  geom_point(alpha = 0.45, color = "#2C7BB6") +
  geom_smooth(method = "loess", formula = y ~ x, color = "#D7191C",
              se = TRUE, linetype = "dashed") +
  scale_y_continuous(labels = label_dollar()) +
  labs(
    title = "Precio de venta vs Antigüedad de la vivienda (HouseAge)",
    subtitle = str_wrap(sprintf("rho de Spearman = %.3f  |  Curva: suavizado loess",
                       cor(train$SalePrice, train$HouseAge, method = "spearman")), 90),
    x = "Antigüedad (años)", y = "Precio de venta (USD)"
  ) + theme_hp
print(p_age)


# ------------------------------------------------------------------
# BLOQUE 9 — Precio mediano y volumen de ventas por mes
# ------------------------------------------------------------------
# Dos preguntas distintas:
#   · ¿Cambia el PRECIO según el mes?  -> Kruskal-Wallis
#   · ¿Cambia el VOLUMEN de ventas?    -> chi-cuadrado de bondad de ajuste
#                                         frente a un reparto uniforme
kw_mes     <- kw_resumen(train$SalePrice, train$MoSold)
chi_vol    <- chisq.test(table(train$MoSold))

cat(sprintf("\nPrecio por mes  — Kruskal-Wallis: %s, eta2_H = %.3f (%s)\n",
            fmt_p(kw_mes$p_valor), kw_mes$eta2_H, kw_mes$Efecto))
cat(sprintf("Volumen por mes — Chi-cuadrado de uniformidad: X² = %.1f, %s\n",
            chi_vol$statistic, fmt_p(chi_vol$p.value)))
cat(sprintf("Interpretación: el número de ventas %s varía según el mes; el precio %s.\n",
            ifelse(chi_vol$p.value < 0.05, "SÍ", "NO"),
            ifelse(kw_mes$p_valor < 0.05,
                   sprintf("también difiere, aunque el efecto es %s", tolower(kw_mes$Efecto)),
                   "NO difiere significativamente entre meses")))

p_mes <- train %>%
  group_by(MoSold) %>%
  summarise(median_price = median(SalePrice), n = n(), .groups = "drop") %>%
  ggplot(aes(x = MoSold, y = median_price, group = 1)) +
  geom_line(color = "#2C7BB6", linewidth = 1.2) +
  geom_point(aes(size = n), color = "#D7191C", alpha = 0.85) +
  scale_y_continuous(labels = label_dollar()) +
  labs(
    title    = "Precio mediano y volumen de ventas por mes",
    subtitle = str_wrap(sprintf(paste0("Tamaño del punto = nº de ventas  |  Precio: Kruskal-Wallis %s  |  ",
                              "Volumen: chi-cuadrado %s"),
                       fmt_p(kw_mes$p_valor), fmt_p(chi_vol$p.value)), 90),
    x = "Mes de venta", y = "Precio mediano (USD)", size = "Nº ventas"
  ) + theme_hp
print(p_mes)


# ------------------------------------------------------------------
# BLOQUE 10 — Variables indicadoras binarias (HasXxx)
# ------------------------------------------------------------------
# Contraste de Mann-Whitney para cada indicadora y tamaño del efecto
# (correlación biserial de rangos). Con HasPool solo hay unas pocas
# viviendas con piscina: el contraste tiene muy poca potencia.
bin_vars <- c("HasPool", "HasGarage", "HasFireplace", "HasBasement")

tests_bin <- purrr::map_dfr(bin_vars, function(v) {
  wilcox_resumen(train$SalePrice, factor(train[[v]], levels = c("Sí", "No"))) %>%
    mutate(Variable = v, .before = 1)
})
cat("\nMann-Whitney: precio de las viviendas CON vs SIN cada característica\n")
cat("(r biserial > 0: las viviendas con la característica son más caras)\n")
print(tests_bin %>% mutate(across(c(p_valor, r_biserial), ~ signif(.x, 3))))

plots_bin <- lapply(bin_vars, function(v) {
  tst <- tests_bin %>% filter(Variable == v)
  train %>%
    group_by(.data[[v]]) %>%
    summarise(mediana = median(SalePrice), n = n(), .groups = "drop") %>%
    ggplot(aes(x = .data[[v]], y = mediana, fill = .data[[v]])) +
    geom_col(width = 0.55) +
    geom_text(aes(label = paste0("n=", n)),
              vjust = -0.4, size = 3, color = "grey30") +
    scale_y_continuous(labels = label_dollar(),
                       expand = expansion(mult = c(0, 0.15))) +
    scale_fill_manual(values = c("No" = "#FC8D59", "Sí" = "#74ADD1")) +
    labs(title = v,
         subtitle = str_wrap(sprintf("%s | r = %.2f", fmt_p(tst$p_valor), tst$r_biserial), 90),
         x = NULL, y = "Precio mediano") +
    theme_minimal(base_size = 9) +
    theme(plot.title = element_text(face = "bold"),
          legend.position = "none")
})

do.call(grid.arrange, c(plots_bin, ncol = 4,
                        top = "Precio mediano según características adicionales (Mann-Whitney)"))


# ------------------------------------------------------------------
# BLOQUE 11 — Violin + Boxplot por tipo de edificio (BldgType)
# ------------------------------------------------------------------
kw_bldg <- kw_resumen(train$SalePrice, train$BldgType)

p_bldg <- ggplot(train, aes(x = BldgType, y = SalePrice, fill = BldgType)) +
  # trim = TRUE: el violín no se extiende más allá de los datos observados
  # (con trim = FALSE dibujaría densidad en precios negativos)
  geom_violin(trim = TRUE, alpha = 0.65) +
  geom_boxplot(width = 0.1, fill = "white",
               outlier.size = 0.5, outlier.alpha = 0.4) +
  scale_y_continuous(labels = label_dollar()) +
  scale_fill_brewer(palette = "Set1") +
  labs(
    title = "Distribución del precio de venta por tipo de edificio (BldgType)",
    subtitle = str_wrap(sprintf("Kruskal-Wallis: %s, eta2_H = %.3f (%s)",
                       fmt_p(kw_bldg$p_valor), kw_bldg$eta2_H, kw_bldg$Efecto), 90),
    x = "Tipo de edificio", y = "Precio de venta (USD)"
  ) +
  theme_hp + theme(legend.position = "none")
print(p_bldg)


# ------------------------------------------------------------------
# BLOQUE 12 — Selección sistemática de variables categóricas clave
# ------------------------------------------------------------------
# ¿Qué variables categóricas se asocian más con el precio?
# Se usa Kruskal-Wallis con el precio CONTINUO y su tamaño del efecto
# eta2_H, que es comparable entre variables con distinto número de
# categorías. Es preferible a dicotomizar el precio en "alto/bajo" y
# usar la V de Cramér: partir una variable continua por la mediana
# desperdicia información (una casa de 165.000 $ y otra de 700.000 $
# quedarían en el mismo grupo "alto").
vars_cat_eda <- train %>%
  dplyr::select(where(is.factor)) %>%
  names()

ranking_cat_eda <- purrr::map_dfr(vars_cat_eda, function(v) {
  kw_resumen(train$SalePrice, train[[v]]) %>%
    mutate(Variable = v, Niveles = nlevels(droplevels(train[[v]])), .before = 1)
}) %>%
  drop_na(eta2_H) %>%
  arrange(desc(eta2_H))

cat("\nRanking de variables categóricas por asociación con SalePrice (Kruskal-Wallis):\n")
print(ranking_cat_eda %>%
        mutate(H = round(H, 1), eta2_H = round(eta2_H, 3), p_valor = signif(p_valor, 3)) %>%
        head(15))

p_rank_cat <- ranking_cat_eda %>%
  slice_head(n = 15) %>%
  ggplot(aes(x = reorder(Variable, eta2_H), y = eta2_H, fill = Efecto)) +
  geom_col(color = "black", alpha = 0.85, width = 0.65) +
  geom_text(aes(label = sprintf("%.2f", eta2_H)), hjust = -0.15, size = 3.2) +
  geom_hline(yintercept = c(0.06, 0.14), linetype = c("dashed", "solid"), color = "grey40") +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  scale_fill_manual(values = c("Grande" = "#D7191C", "Moderado" = "#FDAE61",
                               "Pequeño" = "#74ADD1", "Insignificante" = "#E0E0E0")) +
  labs(
    title    = "Top 15 variables categóricas más asociadas con el precio",
    subtitle = str_wrap("Tamaño del efecto de Kruskal-Wallis (eta2_H). Líneas: 0.06 moderado, 0.14 grande", 90),
    x = NULL, y = "eta2_H", fill = "Efecto"
  ) + theme_hp + theme(legend.position = "bottom")
print(p_rank_cat)

# Se seleccionan las 8 variables categóricas con mayor asociación con el precio
# para los gráficos de frecuencias.
cat_key <- ranking_cat_eda %>%
  slice_head(n = 8) %>%
  pull(Variable)

plots_bar <- lapply(cat_key, function(v) {
  tmp <- train %>%
    dplyr::count(.data[[v]], name = "n") %>%
    arrange(desc(n)) %>%
    slice_head(n = 15) %>%
    mutate(nivel = fct_reorder(as.character(.data[[v]]), n))

  ggplot(tmp, aes(x = nivel, y = n)) +
    geom_col(fill = "#2CA25F", alpha = 0.85) +
    coord_flip() +
    labs(title = v, x = NULL, y = "Frec.") +
    theme_minimal(base_size = 8) +
    theme(plot.title = element_text(face = "bold", size = 8))
})

do.call(grid.arrange, c(plots_bar, ncol = 4,
                        top = "Frecuencias de las variables categóricas más asociadas con el precio"))


# ------------------------------------------------------------------
# BLOQUE 13 — Tabla de frecuencias: OverallQual
# ------------------------------------------------------------------
freq_qual <- train %>%
  dplyr::count(OverallQual, name = "Frecuencia") %>%
  mutate(
    `Porcentaje (%)`      = round(100 * Frecuencia / sum(Frecuencia), 1),
    `Frec. acumulada`     = cumsum(Frecuencia),
    `Porc. acumulado (%)` = round(100 * cumsum(Frecuencia) / sum(Frecuencia), 1)
  ) %>%
  rename(`Calidad general` = OverallQual)

cat("\nTabla de frecuencias: OverallQual\n")
print(freq_qual)


# ------------------------------------------------------------------
# BLOQUE 14 — Tabla resumen: SalePrice por OverallQual
# ------------------------------------------------------------------
tab_qual <- train %>%
  group_by(OverallQual) %>%
  summarise(
    N       = n(),
    `Mínimo` = dollar(min(SalePrice)),
    Q1      = dollar(quantile(SalePrice, 0.25)),
    Mediana = dollar(median(SalePrice)),
    Media   = dollar(round(mean(SalePrice))),
    Q3      = dollar(quantile(SalePrice, 0.75)),
    `Máximo` = dollar(max(SalePrice)),
    DT      = dollar(round(sd(SalePrice))),
    .groups = "drop"
  )

cat("\nEstadísticos de SalePrice por Calidad General (OverallQual):\n")
print(tab_qual)


# ------------------------------------------------------------------
# BLOQUE 15 — Matriz de correlación de Spearman
# Incluyendo variables categóricas ordinales
# ------------------------------------------------------------------
num_vars_spearman <- c(
  "SalePrice", "GrLivArea", "LotArea", "LotFrontage",
  "TotalBsmtSF", "GarageArea", "TotalSF", "TotalBaths",
  "HouseAge", "RemodAge", "TotRmsAbvGrd", "Fireplaces",
  "WoodDeckSF", "OpenPorchSF", "QualSF"
)

ord_vars_spearman <- intersect(c(
  "OverallQual", "OverallCond",
  "ExterQual", "ExterCond",
  "BsmtQual", "BsmtCond",
  "HeatingQC", "KitchenQual",
  "FireplaceQu", "GarageQual", "GarageCond"
), names(train))

train_cor <- train %>%
  dplyr::select(all_of(c(num_vars_spearman, ord_vars_spearman))) %>%
  mutate(
    across(all_of(ord_vars_spearman), ~ as.numeric(.x))
  )

cor_mat <- cor(train_cor, use = "pairwise.complete.obs", method = "spearman")

par(mar = c(0, 0, 3, 0))
corrplot(
  cor_mat,
  method = "color",
  type = "upper",
  order = "hclust",
  tl.cex = 0.72,
  tl.col = "black",
  addCoef.col = "black",
  number.cex = 0.45,
  col = colorRampPalette(c("#D7191C", "white", "#2C7BB6"))(200),
  title = "Matriz de correlación de Spearman — Numéricas + categóricas ordinales",
  mar = c(0, 0, 2, 0)
)


# ------------------------------------------------------------------
# BLOQUE 16 — Top 10 correlaciones de Spearman con SalePrice
# ------------------------------------------------------------------
cor_sp <- cor_mat["SalePrice", names(cor_mat["SalePrice", ]) != "SalePrice"]
top_cor_spearman_tbl <- tibble(
  Variable     = names(cor_sp),
  Rho_Spearman = as.numeric(cor_sp)
) %>%
  arrange(desc(abs(Rho_Spearman))) %>%
  slice_head(n = 10) %>%
  mutate(
    Signo      = if_else(Rho_Spearman > 0, "Positiva", "Negativa"),
    Intensidad = interpretar_fuerza(Rho_Spearman)
  )

cat("\nTop 10 correlaciones de Spearman con SalePrice:\n")
print(top_cor_spearman_tbl %>% mutate(Rho_Spearman = round(Rho_Spearman, 3)))

# Se muestra el signo: HouseAge, por ejemplo, se asocia NEGATIVAMENTE
# con el precio (más antigua, más barata), algo que el valor absoluto oculta.
p_cor <- top_cor_spearman_tbl %>%
  mutate(Variable = fct_reorder(Variable, abs(Rho_Spearman))) %>%
  ggplot(aes(x = Variable, y = Rho_Spearman, fill = Signo)) +
  geom_col() +
  geom_text(aes(label = sprintf("%.3f", Rho_Spearman),
                hjust = if_else(Rho_Spearman > 0, -0.1, 1.1)), size = 3.2) +
  geom_hline(yintercept = 0, color = "grey30") +
  scale_fill_manual(values = c("Positiva" = "#2C7BB6", "Negativa" = "#D7191C")) +
  scale_y_continuous(limits = c(-1, 1.1)) +
  coord_flip() +
  labs(
    title    = "Top 10: Variables con mayor correlación con SalePrice",
    subtitle = str_wrap("rho de Spearman (ordenadas por valor absoluto). Incluye variables ordinales de calidad", 90),
    x = NULL, y = "rho de Spearman", fill = "Relación"
  ) + theme_hp + theme(legend.position = "bottom")

print(p_cor)
guardar_fig(p_cor, "04_correlaciones_spearman")


# ==============================================================
# b.2) GRÁFICOS INTERACTIVOS (plotly)
# ==============================================================

# --- Interactivo 1: SalePrice vs TotalSF ----------------------
df_inter <- train %>%
  mutate(
    OverallQual_n = as.numeric(OverallQual),
    SP_fmt        = scales::dollar(SalePrice),
    SF_fmt        = scales::comma(TotalSF)
  )

p_interactive <- plot_ly(
  data      = df_inter,
  x         = ~TotalSF,
  y         = ~SalePrice,
  color     = ~OverallQual_n,
  colors    = viridis(10, option = "plasma"),
  type      = "scatter",
  mode      = "markers",
  marker    = list(size = 6, opacity = 0.65),
  text      = ~paste0(
    "<b>Precio de venta:</b> ",   SP_fmt,
    "<br><b>Superficie total:</b> ", SF_fmt, " sq ft",
    "<br><b>Barrio:</b> ",         Neighborhood,
    "<br><b>Calidad general:</b> ",OverallQual,
    "<br><b>Tipo de edificio:</b> ",BldgType,
    "<br><b>Estilo de la casa:</b> ",HouseStyle,
    "<br><b>Año construido:</b> ", YearBuilt,
    "<br><b>Año vendido:</b> ",    YrSold,
    "<br><b>Condición venta:</b> ",SaleCondition
  ),
  hoverinfo = "text"
) %>%
  layout(
    title = list(
      text = paste0(
        "<b>Precio de venta vs Superficie Total</b><br>",
        "<sup>Coloreado por Calidad General (1–10) — ",
        "House Prices · Ames, Iowa · Kaggle</sup>"
      ),
      font = list(size = 15)
    ),
    xaxis     = list(title = "Superficie total (sq ft)", tickformat = ","),
    yaxis     = list(title = "Precio de venta (USD)", tickprefix = "$", tickformat = ","),
    coloraxis = list(colorbar = list(title = "<b>Calidad<br>General</b>", tickvals = 1:10)),
    hovermode     = "closest",
    plot_bgcolor  = "#F8F9FA",
    paper_bgcolor = "#FFFFFF",
    font          = list(family = "Arial")
  )
print(p_interactive)


# --- Interactivo 2: SalePrice vs QualSF (feature reina) -------
df_inter_reina <- train %>%
  mutate(
    OverallQual_n = as.numeric(OverallQual),
    SP_fmt        = scales::dollar(SalePrice),
    QualSF_fmt    = scales::comma(QualSF),
    TotalSF_fmt   = scales::comma(TotalSF)
  )

p_interactive_reina <- plot_ly(
  data      = df_inter_reina,
  x         = ~QualSF,
  y         = ~SalePrice,
  color     = ~OverallQual_n,
  colors    = viridis(10, option = "plasma"),
  type      = "scatter",
  mode      = "markers",
  marker    = list(size = 6, opacity = 0.65),
  text      = ~paste0(
    "<b>Precio de venta:</b> ",       SP_fmt,
    "<br><b>QualSF (reina):</b> ",    QualSF_fmt,
    "<br><b>Superficie total:</b> ",  TotalSF_fmt, " sq ft",
    "<br><b>Barrio:</b> ",            Neighborhood,
    "<br><b>Calidad general:</b> ",   OverallQual,
    "<br><b>Tipo de edificio:</b> ",  BldgType,
    "<br><b>Estilo de la casa:</b> ", HouseStyle,
    "<br><b>Año construido:</b> ",    YearBuilt,
    "<br><b>Año vendido:</b> ",       YrSold,
    "<br><b>Condición venta:</b> ",   SaleCondition
  ),
  hoverinfo = "text"
) %>%
  layout(
    title = list(
      text = paste0(
        "<b>Precio de venta vs Feature reina (QualSF = OverallQual × TotalSF)</b><br>",
        "<sup>Coloreado por Calidad General (1–10) — House Prices · Ames, Iowa · Kaggle</sup>"
      ),
      font = list(size = 15)
    ),
    xaxis     = list(title = "QualSF (OverallQual × TotalSF)", tickformat = ","),
    yaxis     = list(title = "Precio de venta (USD)", tickprefix = "$", tickformat = ","),
    coloraxis = list(colorbar = list(title = "Calidad<br>General", tickvals = 1:10)),
    hovermode     = "closest",
    plot_bgcolor  = "#F8F9FA",
    paper_bgcolor = "#FFFFFF",
    font          = list(family = "Arial")
  )
print(p_interactive_reina)





# ==============================================================
# PARTE 1.5: TABLAS DE CONTINGENCIA Y MEDIDAS DE ASOCIACIÓN
# ==============================================================
# Secciones:
#   c.1) Variables categóricas derivadas
#   c.2) Tabla 2×2: CentralAir × PriceCat (nominales)
#   c.3) Tabla N×M: Neighborhood × PriceCat (nominales)
#   c.4) Medidas de asociación nominales (C, Phi, V, Q de Yule)
#   c.5) Tabla ordinal: QualCat × AgeCat + medidas ordinales
#   c.6) Tabla ordinal: OverallQual × KitchenQual + D de Somers
#   c.7) Tabla tridimensional y CMH
#   c.8) Tabla mixta nominal × ordinal
#   c.9) Resumen global
# ==============================================================

cat("\n", strrep("=", 65), "\n")
cat("PARTE 1.5 — TABLAS DE CONTINGENCIA Y MEDIDAS DE ASOCIACIÓN\n")

cat(strrep("=", 65), "\n")

# (DescTools y vcd ya se cargaron al inicio del script)


# ------------------------------------------------------------------
# FUNCIONES AUXILIARES: TEST DE INDEPENDENCIA
# ------------------------------------------------------------------
# Elección automática entre chi-cuadrado y Fisher (criterio de Cochran):
#   · al menos el 80 % de las frecuencias esperadas deben ser >= 5, y
#   · ninguna frecuencia esperada puede ser < 1.
# Si no se cumple → test exacto de Fisher (con p-valor por Monte Carlo
# en tablas mayores que 2×2, donde el cálculo exacto es inabordable).
# Antes se eliminan filas/columnas vacías (niveles sin observaciones),
# que darían frecuencias esperadas nulas.
# Referencia: ADAT_medidas_de_asociacion.pdf, sección 2.1
# ------------------------------------------------------------------
limpiar_tabla <- function(tabla) {
  tabla[rowSums(tabla) > 0, colSums(tabla) > 0, drop = FALSE]
}

elegir_test <- function(tabla, B = 10000) {
  tabla     <- limpiar_tabla(tabla)
  esperadas <- suppressWarnings(chisq.test(tabla, correct = FALSE)$expected)
  pct_ok    <- 100 * mean(esperadas >= 5)
  min_esp   <- min(esperadas)
  cumple    <- pct_ok >= 80 && min_esp >= 1

  if (cumple) {
    tst <- chisq.test(tabla, correct = FALSE)
    list(test = tst, metodo = "Chi-cuadrado de Pearson", cumple = TRUE,
         pct_ok = pct_ok, min_esp = min_esp, simulado = FALSE)
  } else {
    simular <- nrow(tabla) > 2 || ncol(tabla) > 2
    tst <- fisher.test(tabla, simulate.p.value = simular, B = B)
    list(test = tst,
         metodo = ifelse(simular, "Fisher exacto (Monte Carlo)", "Fisher exacto"),
         cumple = FALSE, pct_ok = pct_ok, min_esp = min_esp, simulado = simular)
  }
}

test_independencia <- function(tabla, nombre = "") {
  cat(sprintf("\n--- Test de independencia: %s ---\n", nombre))
  el <- elegir_test(tabla)
  cat(sprintf("  Celdas con frec. esperada >= 5: %.1f%% (mínimo 80%%) | Esperada mínima: %.2f (mínimo 1)\n",
              el$pct_ok, el$min_esp))
  if (el$cumple) {
    cat("  ✓ Condiciones cumplidas → Chi-cuadrado de Pearson.\n")
    cat(sprintf("  X² = %.2f,  gl = %d,  %s\n",
                el$test$statistic, el$test$parameter, fmt_p(el$test$p.value)))
  } else {
    cat("  ✗ Condiciones NO cumplidas → Test exacto de Fisher.\n")
    cat(sprintf("  %s%s\n", fmt_p(el$test$p.value),
                ifelse(el$simulado, "  (Monte Carlo, B = 10 000)", "")))
  }

  cat("  Conclusión: ")
  if (el$test$p.value < 0.05) {
    cat("Rechazamos H0 → Hay asociación significativa entre las variables.\n")
  } else {
    cat("No se rechaza H0 → No hay evidencia de asociación significativa.\n")
  }
  invisible(el$test)
}

extraer_test_asociacion <- function(tabla) {
  el <- elegir_test(tabla)
  tibble(
    Metodo             = el$metodo,
    Estadistico        = if (el$cumple) unname(el$test$statistic) else NA_real_,
    gl                 = if (el$cumple) unname(el$test$parameter) else NA_real_,
    p_valor            = el$test$p.value,
    Pct_esperadas_ge_5 = round(el$pct_ok, 1),
    Esperada_minima    = round(el$min_esp, 2)
  )
}

resumen_tabla_contingencia <- function(tabla, digits = 3) {
  list(
    absoluta = addmargins(tabla),
    relativa_conjunta = round(prop.table(tabla), digits),
    relativa_fila = round(prop.table(tabla, margin = 1), digits),
    relativa_columna = round(prop.table(tabla, margin = 2), digits)
  )
}

medidas_nominales <- function(tabla) {
  tabla  <- limpiar_tabla(tabla)
  salida <- tibble(
    Medida = c("C de Pearson", "V de Cramer", "V de Cramer (corregida de sesgo)"),
    Valor = c(
      as.numeric(DescTools::ContCoef(tabla)),
      as.numeric(DescTools::CramerV(tabla)),
      v_cramer(tabla, corregida = TRUE)
    )
  )
  
  if (all(dim(tabla) == c(2, 2))) {
    a <- tabla[1, 1]
    b <- tabla[1, 2]
    c_ <- tabla[2, 1]
    d <- tabla[2, 2]
    
    q_yule <- if ((a * d + b * c_) == 0) NA_real_ else (a * d - b * c_) / (a * d + b * c_)
    
    salida <- bind_rows(
      salida,
      tibble(
        Medida = c("Phi", "Q de Yule"),
        Valor = c(
          as.numeric(DescTools::Phi(tabla)),
          q_yule
        )
      )
    )
  }
  
  salida %>%
    mutate(Fuerza = interpretar_fuerza(Valor))
}

medidas_ordinales <- function(tabla) {
  tabla <- limpiar_tabla(tabla)  # elimina niveles vacíos sin alterar el orden
  gamma <- DescTools::GoodmanKruskalGamma(tabla, conf.level = 0.95)
  tau_b <- DescTools::KendallTauB(tabla, conf.level = 0.95)
  tau_c <- DescTools::StuartTauC(tabla, conf.level = 0.95)
  som_r <- DescTools::SomersDelta(tabla, direction = "row", conf.level = 0.95)
  som_c <- DescTools::SomersDelta(tabla, direction = "column", conf.level = 0.95)
  
  tibble(
    Medida = c(
      "Gamma de Goodman-Kruskal",
      "Tau-b de Kendall",
      "Tau-c de Stuart-Kendall",
      "D de Somers (R|C)",
      "D de Somers (C|R)"
    ),
    Valor = c(gamma[1], tau_b[1], tau_c[1], som_r[1], som_c[1]),
    LI95 = c(gamma[2], tau_b[2], tau_c[2], som_r[2], som_c[2]),
    LS95 = c(gamma[3], tau_b[3], tau_c[3], som_r[3], som_c[3])
  ) %>%
    mutate(Fuerza = interpretar_fuerza(Valor))
}

analizar_tabla_asociacion <- function(tabla, nombre, tipo = c("nominal", "ordinal", "mixta"), digits = 3) {
  tipo  <- match.arg(tipo)
  tabla <- limpiar_tabla(tabla)

  cat("\n", strrep("-", 55), "\n", sep = "")
  cat(sprintf("--- %s ---\n", nombre))
  cat(strrep("-", 55), "\n", sep = "")
  
  resumen_tab <- resumen_tabla_contingencia(tabla, digits = digits)
  cat("\nTabla con totales:\n"); print(resumen_tab$absoluta)
  cat("\nFrecuencias relativas conjuntas:\n"); print(resumen_tab$relativa_conjunta)
  cat("\nFrecuencias relativas por fila:\n"); print(resumen_tab$relativa_fila)
  cat("\nFrecuencias relativas por columna:\n"); print(resumen_tab$relativa_columna)
  
  test_tbl <- extraer_test_asociacion(tabla)
  cat("\nResumen del test de independencia:\n"); print(test_tbl)
  
  medidas_tbl <- switch(
    tipo,
    nominal = medidas_nominales(tabla),
    ordinal = medidas_ordinales(tabla),
    mixta = medidas_nominales(tabla)
  )
  
  cat("\nMedidas de asociación:\n"); print(medidas_tbl)
  
  invisible(list(
    tabla = tabla,
    resumen = resumen_tab,
    test = test_tbl,
    medidas = medidas_tbl
  ))
}



# ==============================================================
# c.1) CREACIÓN DE VARIABLES CATEGÓRICAS DERIVADAS
# ==============================================================

cat("\n--- c.1) Creación de variables categóricas para tablas de contingencia ---\n")

# Variable dicotómica de precio (como cat_wage en el PDF).
# Nota: dicotomizar una variable continua pierde información (todas las
# viviendas por encima de la mediana cuentan igual). Se usa aquí solo para
# ilustrar las técnicas de tablas de contingencia; para medir la
# asociación con el precio se usa el precio continuo (bloque 12, Kruskal-Wallis).
train$PriceCat <- factor(
  ifelse(train$SalePrice > median(train$SalePrice, na.rm = TRUE), "Alto", "Bajo"),
  levels = c("Bajo", "Alto")
)
cat(sprintf("Mediana de SalePrice: %s\n", scales::dollar(median(train$SalePrice, na.rm = TRUE))))
cat("Distribución de PriceCat:\n")
print(table(train$PriceCat))

# Variable de antigüedad categorizada (ordinal)
train$AgeCat <- cut(
  train$HouseAge,
  breaks = c(-Inf, 10, 25, 50, Inf),
  labels = c("Nueva (0-10)", "Reciente (11-25)", "Madura (26-50)", "Antigua (>50)"),
  ordered_result = TRUE
)

# Variable de superficie categorizada (ordinal)
train$SizeCat <- cut(
  train$GrLivArea,
  breaks = quantile(train$GrLivArea, probs = c(0, 0.33, 0.66, 1), na.rm = TRUE),
  labels = c("Pequeña", "Mediana", "Grande"),
  include.lowest = TRUE,
  ordered_result = TRUE
)

# Variable de calidad agrupada (ordinal)
train$QualCat <- cut(
  as.numeric(train$OverallQual),
  breaks = c(0, 4, 6, 8, 10),
  labels = c("Baja (1-4)", "Media (5-6)", "Alta (7-8)", "Excelente (9-10)"),
  ordered_result = TRUE
)

cat("\nDistribución de AgeCat:\n");  print(table(train$AgeCat))
cat("\nDistribución de SizeCat:\n"); print(table(train$SizeCat))
cat("\nDistribución de QualCat:\n"); print(table(train$QualCat))


# ==============================================================
# c.2) TABLA DE CONTINGENCIA 2×2: PriceCat × CentralAir
# ==============================================================
# Referencia PDF sección 1.1

cat("\n", strrep("-", 55), "\n")
cat("--- c.2) Tabla de contingencia 2×2: CentralAir × PriceCat ---\n")
cat(strrep("-", 55), "\n")

con_2x2 <- table(train$CentralAir, train$PriceCat)


res_2x2 <- analizar_tabla_asociacion(
  tabla = con_2x2,
  nombre = "c.2-c.3) CentralAir × PriceCat",
  tipo = "nominal"
)

# Gráfico de mosaico (PDF sección 1.1.3)
mosaicplot(con_2x2,
           main = "Gráfico de Mosaico: CentralAir × PriceCat",
           sub  = "House Prices — Ames, Iowa",
           color = c("#74ADD1", "#F46D43"),
           xlab = "Aire Central", ylab = "Categoría de Precio")


# ==============================================================
# c.3) TEST DE INDEPENDENCIA: CHI-CUADRADO Y FISHER
# ==============================================================
# Referencia PDF sección 2

cat("\n", strrep("-", 55), "\n")
cat("--- c.3) Test de independencia ---\n")
cat(strrep("-", 55), "\n")

chi_2x2 <- suppressWarnings(chisq.test(con_2x2, correct = FALSE))

cat("\nFrecuencias esperadas bajo independencia:\n")
print(round(chi_2x2$expected, 2))

test_independencia(con_2x2, "CentralAir × PriceCat")


# ==============================================================
# c.4) TABLA N×M: Neighborhood × PriceCat
# ==============================================================

cat("\n", strrep("-", 55), "\n")
cat("--- c.4) Tabla de contingencia N×M: Neighborhood × PriceCat ---\n")
cat(strrep("-", 55), "\n")

top8 <- train %>% dplyr::count(Neighborhood) %>% arrange(desc(n)) %>%
  slice_head(n = 8) %>% pull(Neighborhood)

con_NxM <- table(
  train$Neighborhood[train$Neighborhood %in% top8],
  train$PriceCat[train$Neighborhood %in% top8]
)
con_NxM <- limpiar_tabla(con_NxM)

res_NxM <- analizar_tabla_asociacion(
  tabla = con_NxM,
  nombre = "c.4-c.5) Neighborhood × PriceCat",
  tipo = "nominal"
)

mosaicplot(con_NxM,
           main = "Mosaico: Neighborhood (Top 8) × Categoría de Precio",
           color = c("#74ADD1", "#F46D43"), las = 2, cex.axis = 0.8)

test_independencia(con_NxM, "Neighborhood × PriceCat")


# ==============================================================
# c.5) MEDIDAS DE ASOCIACIÓN: ESCALA NOMINAL
# ==============================================================
# Referencia PDF secciones 3.1 a 3.4

cat("\n", strrep("-", 55), "\n")
cat("--- c.5) Medidas de asociación — Escala Nominal ---\n")
cat(strrep("-", 55), "\n")

# --- Tabla 2×2: CentralAir × PriceCat ---
cat("\n===== Medidas para la tabla 2×2: CentralAir × PriceCat =====\n")

# Funciones manuales (para comprobar las fórmulas del temario).
# IMPORTANTE: chisq.test() aplica por defecto la corrección de Yates en
# tablas 2×2; las medidas de asociación se definen con el chi-cuadrado SIN
# corregir, por eso se usa correct = FALSE (y así coinciden con DescTools).

# C de Pearson (PDF sección 3.1) — función manual
Contingency_C <- function(cont) {
  chi <- chisq.test(cont, correct = FALSE)
  n <- sum(cont)
  unname(sqrt(chi$statistic / (chi$statistic + n)))
}
C_2x2 <- Contingency_C(con_2x2)
cat(sprintf("\n   C de Pearson (manual)    = %.4f\n", C_2x2))
C_2x2_dt <- ContCoef(con_2x2)
cat(sprintf("   C de Pearson (DescTools) = %.4f\n", C_2x2_dt))

# Phi (PDF sección 3.2) — función manual
PhiCoef <- function(x) unname(sqrt(chisq.test(x, correct = FALSE)$statistic / sum(x)))
phi_2x2 <- PhiCoef(con_2x2)
cat(sprintf("   Phi (manual)            = %.4f\n", phi_2x2))
phi_2x2_dt <- Phi(con_2x2)
cat(sprintf("   Phi (DescTools)         = %.4f\n", phi_2x2_dt))

# V de Cramer (PDF sección 3.3)
V_Cramer <- function(x) unname(sqrt(chisq.test(x, correct = FALSE)$statistic / (sum(x) * (min(dim(x)) - 1))))
v_2x2 <- V_Cramer(con_2x2)
cat(sprintf("   V de Cramer (manual)    = %.4f\n", v_2x2))
v_2x2_dt <- CramerV(con_2x2)
cat(sprintf("   V de Cramer (DescTools) = %.4f\n", v_2x2_dt))

# Q de Yule (PDF sección 3.4) — Solo tablas 2×2
a <- con_2x2[1,1]; b <- con_2x2[1,2]; c_val <- con_2x2[2,1]; d <- con_2x2[2,2]
Q_Yule <- (a*d - b*c_val) / (a*d + b*c_val)
cat(sprintf("   Q de Yule               = %.4f\n", Q_Yule))
cat("   Interpretación Q de Yule: ")
absQ <- abs(Q_Yule)
if (absQ <= 0.25) { cat("Asociación muy débil.\n")
} else if (absQ <= 0.50) { cat("Asociación débil.\n")
} else if (absQ <= 0.75) { cat("Asociación moderada.\n")
} else { cat("Asociación fuerte.\n") }

cat("\n   Resumen con assocstats (paquete vcd):\n")
print(assocstats(con_2x2))

# --- Tabla N×M: Neighborhood × PriceCat ---
cat("\n===== Medidas para la tabla N×M: Neighborhood × PriceCat =====\n")
C_NxM <- ContCoef(con_NxM)
v_NxM <- CramerV(con_NxM)
cat(sprintf("\n   C de Pearson  = %.4f\n", C_NxM))
cat(sprintf("   V de Cramer   = %.4f\n", v_NxM))
cat("\n   Resumen con assocstats:\n"); print(assocstats(con_NxM))


# ==============================================================
# c.6) MEDIDAS DE ASOCIACIÓN: ESCALA ORDINAL
# ==============================================================
# Referencia PDF secciones 4.1 a 4.4

cat("\n", strrep("-", 55), "\n")
cat("--- c.6) Medidas de asociación — Escala Ordinal ---\n")
cat(strrep("-", 55), "\n")

# --- Tabla ordinal 1: QualCat × AgeCat ---
con_ord <- table(train$QualCat, train$AgeCat)
cat("\nTabla de contingencia ordinal: Calidad × Antigüedad\n")
print(addmargins(con_ord))

mosaicplot(con_ord,
           main = "Mosaico: Calidad General × Antigüedad de la vivienda",
           color = c("#2C7BB6", "#74ADD1", "#F46D43", "#D73027"), las = 2, cex.axis = 0.75)

res_ord <- analizar_tabla_asociacion(
  tabla = con_ord,
  nombre = "c.6) QualCat × AgeCat",
  tipo = "ordinal"
)

# droplevels(): KitchenQual tiene niveles definidos sin ninguna vivienda
# ("None", "Po"), que darían columnas vacías en la tabla.
tab_qual_kit <- table(droplevels(train$OverallQual), droplevels(train$KitchenQual))
res_qk <- analizar_tabla_asociacion(
  tabla = tab_qual_kit,
  nombre = "c.6) OverallQual × KitchenQual",
  tipo = "ordinal"
)


# Gráfico de barras apiladas proporcionales
df_qk <- as.data.frame(tab_qual_kit) %>% rename(Qual_cat = Var1, KitchenQual = Var2)
p_qk  <- ggplot(df_qk, aes(x = Qual_cat, y = Freq, fill = KitchenQual)) +
  geom_col(position = "fill") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_brewer(palette = "RdYlGn", direction = 1, name = "Calidad cocina") +
  labs(title    = "Calidad General vs Calidad de Cocina",
       subtitle = str_wrap("Distribución proporcional por categoría de calidad general", 90),
       x = "Calidad general (1-10)", y = "Proporción") + theme_hp
print(p_qk)


# ==============================================================
# c.7) TABLA TRIDIMENSIONAL Y TEST DE COCHRAN-MANTEL-HAENSZEL
# ==============================================================
# Referencia PDF sección 3.5

cat("\n", strrep("-", 55), "\n")
cat("--- c.7) Tabla tridimensional y Test Cochran-Mantel-Haenszel ---\n")
cat(strrep("-", 55), "\n")

con_3d <- xtabs(~ CentralAir + PriceCat + AgeCat, data = train)
cat("\nTabla tridimensional: CentralAir × PriceCat × AgeCat\n")
print(ftable(con_3d))

# El odds ratio común de Mantel-Haenszel solo resume bien la asociación
# si el odds ratio es parecido en todos los estratos. Se comprueba antes
# con el test de homogeneidad de Woolf (H0: odds ratios iguales).
woolf <- vcd::woolf_test(con_3d)
cat(sprintf("\nTest de homogeneidad de Woolf: X² = %.2f, gl = %d, %s\n",
            woolf$statistic, woolf$parameter, fmt_p(woolf$p.value)))
cat("   Odds ratio de cada estrato de antigüedad:\n")
print(round(vcd::oddsratio(con_3d, log = FALSE)$coefficients, 2))

cmh_test <- mantelhaen.test(con_3d)
cat(sprintf("\nTest Cochran-Mantel-Haenszel:\n"))
cat(sprintf("   M² = %.4f, gl = %d, %s\n",
            cmh_test$statistic, cmh_test$parameter, fmt_p(cmh_test$p.value)))
cat(sprintf("   Odds Ratio común estimado = %.4f  (IC 95%%: %.2f – %.2f)\n",
            cmh_test$estimate, cmh_test$conf.int[1], cmh_test$conf.int[2]))

cat("\n   H0: CentralAir y PriceCat son independientes dado AgeCat.\n")
cat("   Conclusión: ")
if (cmh_test$p.value < 0.05) {
  cat("Rechazamos H0 → La asociación entre CentralAir y PriceCat\n")
  cat("   persiste incluso controlando por la antigüedad de la vivienda.\n")
} else {
  cat("No rechazamos H0 → La asociación desaparece al controlar por antigüedad.\n")
}
if (woolf$p.value < 0.05) {
  cat("   Atención: los odds ratios difieren entre estratos (Woolf significativo), así que\n")
  cat("   el odds ratio común es un promedio que oculta diferencias: conviene interpretar\n")
  cat("   cada estrato por separado.\n")
}

# Tablas parciales por estrato
cat("\n   Tablas parciales por estrato de antigüedad:\n")
for (i in seq_len(dim(con_3d)[3])) {
  cat(sprintf("\n   --- %s ---\n", dimnames(con_3d)[[3]][i]))
  print(con_3d[, , i])
}


# ==============================================================
# c.8) TABLA MIXTA: BldgType × QualCat (nominal × ordinal)
# ==============================================================
# Referencia PDF sección 4.5

cat("\n", strrep("-", 55), "\n")
cat("--- c.8) Asociación Nominal × Ordinal: BldgType × Calidad ---\n")
cat(strrep("-", 55), "\n")

con_mixta <- table(train$BldgType, train$QualCat)
cat("\nTabla de contingencia:\n"); print(addmargins(con_mixta))

res_mixta <- analizar_tabla_asociacion(
  tabla = con_mixta,
  nombre = "c.8) BldgType × QualCat",
  tipo = "mixta"
)

mosaicplot(con_mixta,
           main = "Mosaico: Tipo de Edificio × Calidad General",
           color = c("#2C7BB6", "#74ADD1", "#FDAE61", "#D7191C"), las = 2, cex.axis = 0.7)

cat("\n   Nota: Al tener una variable nominal (BldgType), las medidas ordinales\n")
cat("   (Gamma, Tau-b, Tau-c) no son estrictamente apropiadas.\n")


# ==============================================================
# c.9) SISTEMATIZACIÓN MASIVA DE MEDIDAS DE ASOCIACIÓN
# ==============================================================
cat("\n", strrep("-", 65), "\n")
cat("--- c.9) Análisis sistemático de todas las variables categóricas ---\n")
cat(strrep("-", 65), "\n")

# A partir de aquí se compara la asociación de MUCHAS parejas de variables
# con números de categorías muy distintos, así que se usa la V de Cramér
# corregida de sesgo (función v_cramer() definida al inicio).
calcular_v_cramer <- function(tabla) v_cramer(tabla, corregida = TRUE)

vars_categoricas <- train %>%
  dplyr::select(where(is.factor)) %>%
  names() %>%
  setdiff("PriceCat")

asociaciones_masivas <- map_dfr(vars_categoricas, function(var) {
  tibble(Variable = var,
         V_Cramer = calcular_v_cramer(table(train[[var]], train$PriceCat)))
}) %>%
  drop_na() %>%
  arrange(desc(V_Cramer)) %>%
  mutate(Tipo_Asociacion = interpretar_fuerza(V_Cramer))

cat("\nTop 15 variables categóricas asociadas con PriceCat:\n")
print(head(asociaciones_masivas, 15))


# ==============================================================
# c.9.b) MATRIZ GLOBAL CATEGÓRICA × CATEGÓRICA
# ==============================================================

cat("\n", strrep("-", 65), "\n")
cat("--- c.9.b) Matriz global de asociación categórica × categórica ---\n")
cat(strrep("-", 65), "\n")

vars_cat_global <- train %>%
  dplyr::select(where(is.factor)) %>%
  names()

analizar_par_categorico <- function(v1, v2, data) {
  tabla <- limpiar_tabla(table(data[[v1]], data[[v2]]))

  if (nrow(tabla) < 2 || ncol(tabla) < 2) {
    return(tibble(Var1 = v1, Var2 = v2, V_Cramer = NA_real_, p_value = NA_real_,
                  Test = NA_character_, Niveles_1 = nrow(tabla), Niveles_2 = ncol(tabla)))
  }

  # Criterio de Cochran (igual que en elegir_test). Si no se cumple, el
  # p-valor del chi-cuadrado se obtiene por Monte Carlo (más rápido que
  # Fisher para ~1.000 parejas y válido con frecuencias esperadas bajas).
  chi_aux      <- suppressWarnings(chisq.test(tabla, correct = FALSE))
  condicion_ok <- mean(chi_aux$expected >= 5) >= 0.80 && min(chi_aux$expected) >= 1
  p_val <- if (condicion_ok) chi_aux$p.value else
    suppressWarnings(chisq.test(tabla, simulate.p.value = TRUE, B = 2000))$p.value

  tibble(
    Var1      = v1,
    Var2      = v2,
    V_Cramer  = calcular_v_cramer(tabla),
    p_value   = p_val,
    Test      = ifelse(condicion_ok, "Chi-cuadrado", "Chi-cuadrado Monte Carlo"),
    Niveles_1 = nrow(tabla),
    Niveles_2 = ncol(tabla)
  )
}

set.seed(123)  # p-valores Monte Carlo reproducibles
pares_cat_global <- combn(vars_cat_global, 2, simplify = FALSE)

asociaciones_cat_global <- purrr::map_dfr(
  pares_cat_global,
  ~ analizar_par_categorico(.x[1], .x[2], train)
) %>%
  drop_na(V_Cramer) %>%
  mutate(
    # Corrección por comparaciones múltiples (Benjamini-Hochberg): con
    # ~1.000 contrastes, al 5 % saldrían ~50 "significativos" por azar.
    p_ajustado  = p.adjust(p_value, method = "BH"),
    Dependencia = ifelse(!is.na(p_ajustado) & p_ajustado < 0.05, "Sí", "No"),
    Intensidad  = interpretar_fuerza(V_Cramer),
    Par         = paste(Var1, "×", Var2)
  ) %>%
  arrange(desc(V_Cramer))

cat("\nTop 20 asociaciones categórica × categórica:\n")
print(head(asociaciones_cat_global, 20))

# --------------------------------------------------------------
# Top interpretable: excluimos variables derivadas o casi
# deterministas para que la tabla de memoria no esté dominada
# por relaciones tautológicas.
# --------------------------------------------------------------

vars_auxiliares_no_memoria <- c(
  "PriceCat", "AgeCat", "SizeCat", "QualCat",
  "HasPool", "HasGarage", "HasFireplace", "HasBasement"
)

asociaciones_cat_global_interpretable <- asociaciones_cat_global %>%
  filter(
    !Var1 %in% vars_auxiliares_no_memoria,
    !Var2 %in% vars_auxiliares_no_memoria,
    V_Cramer < 0.999
  ) %>%
  arrange(desc(V_Cramer))

cat("\nTop 20 asociaciones categóricas interpretables, excluyendo variables derivadas/determinísticas:\n")
print(head(asociaciones_cat_global_interpretable, 20))

top8_global_memoria <- asociaciones_cat_global_interpretable %>%
  dplyr::select(Par, V_Cramer, p_value, p_ajustado, Intensidad, Test) %>%
  slice_head(n = 8)

cat("\nTop 8 interpretable para incluir en la memoria:\n")
print(top8_global_memoria)
cat("Nota: parte de estas asociaciones son estructurales. Por ejemplo, entre las\n")
cat("variables de garaje (o de sótano) el nivel 'None' coincide siempre (sin garaje),\n")
cat("lo que infla la asociación por construcción, no por una relación de mercado.\n")

# Gráfico Top 15 global
p_top15_cat_global <- asociaciones_cat_global_interpretable %>%
  slice_head(n = 15) %>%
  ggplot(aes(x = reorder(Par, V_Cramer), y = V_Cramer, fill = Intensidad)) +
  geom_col(width = 0.65, color = "black", alpha = 0.85) +
  geom_text(aes(label = sprintf("%.3f", V_Cramer)),
            hjust = -0.15, size = 3.4, fontface = "bold") +
  geom_hline(yintercept = 0.50, linetype = "solid", color = "gray25") +
  geom_hline(yintercept = 0.30, linetype = "dashed", color = "gray45") +
  geom_hline(yintercept = 0.10, linetype = "dotted", color = "gray60") +
  coord_flip() +
  scale_y_continuous(limits = c(0, 1),
                     expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "Top 15 asociaciones entre variables categóricas",
    subtitle = str_wrap("Barrido sistemático de todas las parejas categórica × categórica (V de Cramér corregida de sesgo)", 90),
    x = NULL,
    y = "V de Cramér (corregida)"
  ) +
  theme_hp +
  theme(legend.position = "bottom")

print(p_top15_cat_global)


# ==============================================================
# c.10) RECUPERACIÓN DEL GRÁFICO DE LAS 5 ASOCIACIONES CLAVE
# ==============================================================
cat("\n", strrep("-", 65), "\n")
cat("--- c.10) Comparación visual de los 5 pares clave ---\n")
cat(strrep("-", 65), "\n")

pares_especificos <- tibble(
  Par = c(
    "CentralAir × PriceCat",
    "Neighborhood × PriceCat",
    "QualCat × AgeCat",
    "OverallQual × KitchenQual",
    "BldgType × QualCat"
  ),
  Var1 = c("CentralAir", "Neighborhood", "QualCat", "OverallQual", "BldgType"),
  Var2 = c("PriceCat", "PriceCat", "AgeCat", "KitchenQual", "QualCat")
)

pares_especificos <- pares_especificos %>%
  mutate(
    Valor = map2_dbl(Var1, Var2, function(v1, v2) {
      if(v1 %in% names(train) & v2 %in% names(train)) {
        tabla <- table(train[[v1]], train[[v2]])
        calcular_v_cramer(tabla)
      } else {
        NA_real_
      }
    }),
    Tipo_Asociacion = interpretar_fuerza(Valor)
  ) %>% drop_na()

p_5_pares <- ggplot(pares_especificos, aes(x = reorder(Par, Valor), y = Valor, fill = Tipo_Asociacion)) +
  geom_col(width = 0.6, color = "black", alpha = 0.85) +
  geom_text(aes(label = sprintf("%.3f", Valor)), hjust = -0.2, size = 4, fontface = "bold") +
  geom_hline(yintercept = 0.50, linetype = "solid", color = "gray20") +
  geom_hline(yintercept = 0.30, linetype = "dashed", color = "gray40") +
  geom_hline(yintercept = 0.10, linetype = "dotted", color = "gray60") +
  coord_flip() +
  scale_fill_manual(values = c(
    "Fuerte" = "#D7191C", 
    "Moderada" = "#FDAE61", 
    "Débil" = "#74ADD1",
    "Insignificante" = "#E0E0E0"
  )) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)), limits = c(0, 1)) +
  labs(
    title = "Fuerza de asociación en los 5 pares clave (V de Cramér corregida)",
    subtitle = str_wrap("Umbrales: <0.1 Insignificante | <0.3 Débil | <0.5 Moderada | >0.5 Fuerte", 90),
    x = NULL, y = "Magnitud de la V de Cramer"
  ) +
  theme_hp +
  theme(legend.position = "bottom", axis.text.y = element_text(face = "bold", size = 10))

print(p_5_pares)

cat("\nTabla resumen exacta de los 5 pares clave para la memoria:\n")

tabla_5_pares_memoria <- pares_especificos %>%
  mutate(
    V_Cramer = round(Valor, 3),
    Intensidad = interpretar_fuerza(Valor)
  ) %>%
  dplyr::select(Par, V_Cramer, Intensidad)

print(tabla_5_pares_memoria)


# ==============================================================
# c.11) TOP 15 ASOCIACIONES: ANTIGÜEDAD, BARRIO Y CALIDAD
# ==============================================================
cat("\n", strrep("-", 65), "\n")
cat("--- c.11) Sistematización para Antigüedad, Barrio y Calidad ---\n")
cat(strrep("-", 65), "\n")

buscar_top15_asociaciones <- function(target_name, titulo_amigable) {
  if (!target_name %in% names(train)) {
    cat(sprintf("\n[!] La variable '%s' no se encuentra.\n", target_name))
    return(NULL)
  }
  
  vars_evaluar <- train %>%
    dplyr::select(where(~ is.factor(.) || is.character(.))) %>%
    names() %>%
    setdiff(c(target_name, "SalePrice", "Id", "PriceCat", "QualCat", "AgeCat")) 
  
  resultados <- map_dfr(vars_evaluar, function(var) {
    tabla <- table(train[[var]], train[[target_name]])
    v_val <- calcular_v_cramer(tabla)
    tibble(Variable = var, V_Cramer = v_val)
  }) %>%
    drop_na() %>%
    arrange(desc(V_Cramer)) %>%
    head(15) %>%
    mutate(
      Tipo_Asociacion = interpretar_fuerza(V_Cramer)
    )
  
  cat(sprintf("\n======================================================\n"))
  cat(sprintf(" TOP 15 VARIABLES ASOCIADAS CON: %s (%s)\n", titulo_amigable, target_name))
  cat(sprintf("======================================================\n"))
  print(resultados)
  
  return(resultados)
}

top15_edad <- buscar_top15_asociaciones("AgeCat", "Antigüedad de la vivienda")
top15_barrio <- buscar_top15_asociaciones("Neighborhood", "Barrio")
top15_calidad <- buscar_top15_asociaciones("OverallQual", "Calidad general")


# ==============================================================
# PARTE 2: ANÁLISIS MULTIVARIANTE
# Secciones:
#   d) Análisis de Componentes Principales (PCA)
#   e) Análisis de Correspondencias (CA simple y MCA)
#   f) Análisis Clúster (K-means y Jerárquico)
# ==============================================================

# (FactoMineR, factoextra, ggrepel, cluster y dendextend se cargaron al inicio)

# ------------------------------------------------------------------
# Transformación previa de variables muy asimétricas
# ------------------------------------------------------------------
# PCA y k-medias se basan en varianzas, covarianzas y distancias
# euclídeas, que están dominadas por los valores extremos. Como los
# atípicos se han conservado (son viviendas reales), se aplica log() a
# las superficies con asimetría fuerte (|asimetría| > 1).
# Solo a las que NO tienen ceros: en variables con muchos ceros
# estructurales (WoodDeckSF, FlrSF_2nd...) log(1 + x) abriría un hueco
# artificial entre el 0 y el resto, creando un "atípico" nuevo.
log_si_asimetrica <- function(df, candidatas, umbral = 1) {
  candidatas <- intersect(candidatas, names(df))
  asim  <- sapply(df[candidatas], moments::skewness)
  sin_0 <- sapply(df[candidatas], function(x) all(x > 0))
  a_log <- candidatas[abs(asim) > umbral & sin_0]
  df[a_log] <- lapply(df[a_log], log)
  attr(df, "vars_log") <- a_log
  df
}


# ################################################################
# ##   d) ANÁLISIS DE COMPONENTES PRINCIPALES (PCA)             ##
# ################################################################

cat("\n", strrep("=", 65), "\n")
cat("SECCIÓN d) — ANÁLISIS DE COMPONENTES PRINCIPALES (PCA)\n")
cat(strrep("=", 65), "\n")

# ------------------------------------------------------------------
# d.1) Selección y preparación de variables numéricas para PCA
# ------------------------------------------------------------------
# Nota: GrLivArea = FlrSF_1st + FlrSF_2nd + LowQualFinSF (exactamente, se
# comprobó en el PASO 11). Incluir las tres variables metería en el PCA una
# combinación lineal casi exacta que infla artificialmente el peso del
# "tamaño". Se elimina FlrSF_1st; FlrSF_2nd se conserva porque distingue
# viviendas de una y de dos plantas.
pca_vars <- c(
  "LotFrontage", "LotArea",     "GrLivArea",   "TotalBsmtSF",
  "FlrSF_2nd",   "GarageArea",  "WoodDeckSF",
  "OpenPorchSF", "TotalBaths",  "TotRmsAbvGrd", "Fireplaces",
  "HouseAge",    "RemodAge",    "BedroomAbvGr",  "KitchenAbvGr"
)
vars_superficie <- c("LotFrontage", "LotArea", "GrLivArea", "TotalBsmtSF",
                     "FlrSF_2nd", "GarageArea", "WoodDeckSF", "OpenPorchSF")

idx_pca   <- complete.cases(train[, pca_vars])
train_pca <- log_si_asimetrica(as.data.frame(train[idx_pca, pca_vars]), vars_superficie)
cat(sprintf("\nVariables transformadas con log() por asimetría fuerte: %s\n",
            paste(attr(train_pca, "vars_log"), collapse = ", ")))

cat(sprintf("\nVariables seleccionadas para PCA: %d\n", length(pca_vars)))
cat(sprintf("Observaciones válidas (sin NA)  : %d\n", nrow(train_pca)))

cat("\nMedias de las variables seleccionadas:\n")
print(round(apply(train_pca, 2, mean), 2))
cat("\nVarianzas de las variables seleccionadas:\n")
print(round(apply(train_pca, 2, var), 2))
cat("\nLas variables tienen escalas muy distintas → estandarizar (scale=TRUE).\n")


# ------------------------------------------------------------------
# d.2) Ejecución del PCA con prcomp
# ------------------------------------------------------------------
pca_out <- prcomp(train_pca, scale. = TRUE, center = TRUE)

cat("\nCargas (loadings) de las 4 primeras componentes principales:\n")
print(round(pca_out$rotation[, 1:4], 3))


# ------------------------------------------------------------------
# d.3) Varianza explicada y selección del número de componentes
# ------------------------------------------------------------------
pca_var  <- pca_out$sdev^2
pve      <- pca_var / sum(pca_var)
pve_acum <- cumsum(pve)

tabla_pve <- data.frame(
  CP            = paste0("PC", seq_along(pve)),
  Autovalor     = round(pca_var, 4),
  PVE           = round(pve * 100, 2),
  PVE_Acumulada = round(pve_acum * 100, 2)
)
cat("\n--- Varianza explicada por cada componente principal ---\n")
print(tabla_pve)

n_kaiser <- sum(pca_var > 1)
n_80     <- which(pve_acum >= 0.80)[1]
cat(sprintf("\nCriterio de Kaiser: retener %d componentes (autovalor > 1)\n", n_kaiser))
cat(sprintf("Criterio del 80%% de varianza: retener %d componentes (PVE acum. = %.1f%%)\n",
            n_80, pve_acum[n_80]*100))


# ------------------------------------------------------------------
# d.4) Scree Plot
# ------------------------------------------------------------------
p_scree <- fviz_eig(pca_out, addlabels = TRUE, ylim = c(0, ceiling(100 * max(pve) / 5) * 5 + 5),
                    barfill = "#2C7BB6", barcolor = "#2C7BB6",
                    linecolor = "#D7191C") +
  geom_hline(yintercept = 100/length(pca_vars), linetype = "dashed",
             color = "#1A9641", linewidth = 0.8) +
  labs(
    title    = "Scree Plot — Porcentaje de varianza explicada por CP",
    subtitle = str_wrap(sprintf("Kaiser: %d CPs | 80%% varianza: %d CPs", n_kaiser, n_80), 90),
    x = "Componente Principal", y = "% Varianza Explicada"
  ) + theme_hp
print(p_scree)

# PVE individual y acumulada (base R)
par(mfrow = c(1, 2))
plot(pve, type = "b", pch = 19, col = "#2C7BB6",
     xlab = "CP", ylab = "PVE", main = "PVE por componente", ylim = c(0, max(pve)+0.05))
abline(h = 1/length(pca_vars), col = "#1A9641", lty = 2)
plot(pve_acum, type = "b", pch = 19, col = "#D7191C",
     xlab = "CP", ylab = "PVE Acumulada", main = "PVE Acumulada", ylim = c(0, 1))
abline(h = 0.80, col = "#1A9641", lty = 2, lwd = 2)
par(mfrow = c(1, 1))


# ------------------------------------------------------------------
# d.5) Biplot: observaciones y variables en PC1-PC2
# ------------------------------------------------------------------
p_biplot <- fviz_pca_biplot(pca_out, repel = TRUE,
                            col.var = "#D7191C", col.ind = "#2C7BB6",
                            alpha.ind = 0.15, geom.ind = "point",
                            pointsize = 1.2, arrowsize = 0.8, labelsize = 3) +
  labs(
    title    = "Biplot PCA — Observaciones y Variables (PC1 vs PC2)",
    subtitle = str_wrap(sprintf("PC1 = %.1f%% + PC2 = %.1f%% → %.1f%% varianza explicada",
                       pve[1]*100, pve[2]*100, (pve[1]+pve[2])*100), 90)
  ) + theme_hp
print(p_biplot)
guardar_fig(p_biplot, "05_pca_biplot", ancho = 8, alto = 7)


# ------------------------------------------------------------------
# d.6) Individuos coloreados por OverallQual
# ------------------------------------------------------------------
qual_grupo <- factor(train$OverallQual[idx_pca], ordered = TRUE)

p_biplot_qual <- fviz_pca_ind(
  pca_out, geom = "point", habillage = qual_grupo,
  palette = viridis(10, option = "plasma"),
  pointsize = 1.5, alpha.ind = 0.5, addEllipses = FALSE
) +
  labs(title    = "PCA — Observaciones coloreadas por Calidad General",
       subtitle = str_wrap("OverallQual no interviene en el cálculo del PCA: solo se usa para colorear", 90),
       color    = "Calidad\nGeneral") + theme_hp
print(p_biplot_qual)


# ------------------------------------------------------------------
# d.7) Contribución de variables y círculo de correlaciones
# ------------------------------------------------------------------
p_contrib1 <- fviz_contrib(pca_out, choice = "var", axes = 1, top = 16,
                           fill = "#2C7BB6", color = "#2C7BB6") +
  labs(title = "Contribución de variables a PC1") + theme_hp + coord_flip()
p_contrib2 <- fviz_contrib(pca_out, choice = "var", axes = 2, top = 16,
                           fill = "#D7191C", color = "#D7191C") +
  labs(title = "Contribución de variables a PC2") + theme_hp + coord_flip()
grid.arrange(p_contrib1, p_contrib2, ncol = 2,
             top = "Contribución de las variables a las dos primeras CP")

p_var_pca <- fviz_pca_var(pca_out, col.var = "contrib",
                          gradient.cols = c("#FEE090", "#D7191C"),
                          repel = TRUE, labelsize = 3.5) +
  labs(title    = "Círculo de correlaciones — Variables en PC1-PC2",
       subtitle = str_wrap("Coloreado por contribución a las dos primeras CP", 90)) + theme_hp
print(p_var_pca)
guardar_fig(p_var_pca, "05b_pca_variables", ancho = 8, alto = 7)


# ------------------------------------------------------------------
# d.8) Correlación entre CP y SalePrice
# ------------------------------------------------------------------
scores_pca <- pca_out$x[, 1:n_kaiser]
precio_pca <- train$SalePrice[idx_pca]

# Spearman: SalePrice no es normal y la relación con las componentes no
# tiene por qué ser lineal.
cor_cp_precio <- cor(scores_pca, precio_pca, method = "spearman")
cat("\nCorrelación de Spearman de las componentes principales con SalePrice:\n")
print(round(cor_cp_precio, 4))

# Scatter PC1 vs SalePrice 
p_pc1_sp <- data.frame(PC1 = pca_out$x[, 1],
                       SalePrice = train$SalePrice[idx_pca],
                       OverallQual = qual_grupo) %>%
  ggplot(aes(x = PC1, y = SalePrice)) +
  # El color se asigna solo a los puntos: si se pusiera en ggplot(), la
  # recta se ajustaría por separado para cada nivel de calidad.
  geom_point(aes(color = OverallQual), alpha = 0.45, size = 1.5) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, color = "black",
              linewidth = 0.8, linetype = "dashed") +
  scale_y_continuous(labels = label_dollar()) +
  labs(title    = "Relación entre PC1 y SalePrice",
       subtitle = str_wrap(sprintf(paste0("rho de Spearman = %.2f. PC1 resume el tamaño de la vivienda ",
                                 "(el signo de una componente es arbitrario)"),
                          cor(pca_out$x[, 1], train$SalePrice[idx_pca], method = "spearman")), 90),
       x = "PC1", y = "SalePrice (USD)", color = "OverallQual") + theme_hp
print(p_pc1_sp)
guardar_fig(p_pc1_sp, "05c_pc1_precio")


# ------------------------------------------------------------------
# d.9) PCA con FactoMineR (análisis complementario)
# ------------------------------------------------------------------
pca_FM <- PCA(train_pca, scale.unit = TRUE, ncp = n_kaiser, graph = FALSE)

cat("\n--- Autovalores (FactoMineR) ---\n")
print(round(pca_FM$eig, 3))
cat("\n--- Coordenadas de las variables (2 primeras dim.) ---\n")
print(round(pca_FM$var$coord[, 1:2], 3))
cat("\n--- Calidad de representación (cos2) de las variables ---\n")
print(round(pca_FM$var$cos2[, 1:2], 3))



# ################################################################
# ##   e) ANÁLISIS DE CORRESPONDENCIAS                          ##
# ################################################################

cat("\n", strrep("=", 65), "\n")
cat("SECCIÓN e) — ANÁLISIS DE CORRESPONDENCIAS\n")
cat(strrep("=", 65), "\n")

# ==================================================================
# e.1) ANÁLISIS DE CORRESPONDENCIAS SIMPLES (CA)
# ==================================================================

cat("\n--- e.1) Análisis de Correspondencias Simples (CA) ---\n")

# --- e.1.1) Tabla 1: Neighborhood × Grupo de Calidad ---
top_neighs <- train %>% dplyr::count(Neighborhood) %>% arrange(desc(n)) %>%
  slice_head(n = 10) %>% pull(Neighborhood)

train_ca <- train %>%
  filter(Neighborhood %in% top_neighs) %>%
  mutate(
    QualGrupo = case_when(
      as.numeric(OverallQual) <= 4  ~ "Baja (1-4)",
      as.numeric(OverallQual) <= 7  ~ "Media (5-7)",
      TRUE                          ~ "Alta (8-10)"
    ),
    QualGrupo = factor(QualGrupo, levels = c("Baja (1-4)", "Media (5-7)", "Alta (8-10)"))
  )

tabla_cont_1 <- table(droplevels(train_ca$Neighborhood), train_ca$QualGrupo)
cat("\nTabla de contingencia: Neighborhood × Grupo de Calidad\n")
print(tabla_cont_1)

chi_test_1 <- test_independencia(tabla_cont_1, "Neighborhood × Grupo de Calidad")

res_ca1 <- CA(tabla_cont_1, graph = FALSE)
eig_ca1 <- get_eigenvalue(res_ca1)
cat("\n--- Autovalores del CA ---\n"); print(round(eig_ca1, 3))

# Tabla de diagnóstico para interpretar CA: coordenadas, contribuciones y cos2
ca1_row_diag <- tibble(
  Categoria = rownames(res_ca1$row$coord),
  Coord_Dim1 = res_ca1$row$coord[, 1],
  Coord_Dim2 = res_ca1$row$coord[, 2],
  Contrib_Dim1 = res_ca1$row$contrib[, 1],
  Contrib_Dim2 = res_ca1$row$contrib[, 2],
  Cos2_Dim1 = res_ca1$row$cos2[, 1],
  Cos2_Dim2 = res_ca1$row$cos2[, 2],
  Cos2_Plano = Cos2_Dim1 + Cos2_Dim2
) %>%
  arrange(desc(Contrib_Dim1 + Contrib_Dim2))

ca1_col_diag <- tibble(
  Categoria = rownames(res_ca1$col$coord),
  Coord_Dim1 = res_ca1$col$coord[, 1],
  Coord_Dim2 = res_ca1$col$coord[, 2],
  Contrib_Dim1 = res_ca1$col$contrib[, 1],
  Contrib_Dim2 = res_ca1$col$contrib[, 2],
  Cos2_Dim1 = res_ca1$col$cos2[, 1],
  Cos2_Dim2 = res_ca1$col$cos2[, 2],
  Cos2_Plano = Cos2_Dim1 + Cos2_Dim2
) %>%
  arrange(desc(Contrib_Dim1 + Contrib_Dim2))

cat("\nTop categorías-fila del CA por contribución total a Dim.1-2:\n")
print(head(ca1_row_diag, 8))

cat("\nCategorías-columna del CA: coordenadas, contribuciones y cos2:\n")
print(ca1_col_diag)
                       
p_scree_ca1 <- fviz_screeplot(res_ca1, addlabels = TRUE, ylim = c(0, 100)) +
  labs(title = "Scree Plot — CA: Neighborhood × Calidad",
       subtitle = str_wrap("% de inercia explicada por dimensión", 90)) + theme_hp
print(p_scree_ca1)

p_ca1_biplot <- fviz_ca_biplot(res_ca1, repel = TRUE,
                               col.row = "#2C7BB6", col.col = "#D7191C",
                               shape.row = 17, shape.col = 15, labelsize = 4) +
  labs(title    = "CA Biplot simétrico: Neighborhood × Grupo de Calidad",
       subtitle = str_wrap(sprintf("Dim.1 = %.1f%% + Dim.2 = %.1f%% → %.1f%% inercia explicada",
                          eig_ca1[1,2], eig_ca1[2,2], eig_ca1[2,3]), 90)) + theme_hp
print(p_ca1_biplot)

p_ca1_row <- fviz_contrib(res_ca1, choice = "row", axes = 1:2, top = 10, fill = "#2C7BB6") +
  labs(title = "Contribución de los barrios a Dim.1-2") + theme_hp
p_ca1_col <- fviz_contrib(res_ca1, choice = "col", axes = 1:2, fill = "#D7191C") +
  labs(title = "Contribución de los niveles de calidad a Dim.1-2") + theme_hp
grid.arrange(p_ca1_row, p_ca1_col, ncol = 2,
             top = "Contribuciones al Análisis de Correspondencias Simple")


# --- e.1.2) Tabla 2: BldgType × SaleCondition ---
cat("\n--- Segundo CA: BldgType × SaleCondition ---\n")
tabla_cont_2 <- table(train$BldgType, train$SaleCondition)
print(tabla_cont_2)

chi_test_2 <- test_independencia(tabla_cont_2, "BldgType × SaleCondition")

res_ca2 <- CA(tabla_cont_2, graph = FALSE)
p_ca2_biplot <- fviz_ca_biplot(res_ca2, repel = TRUE, map = "rowprincipal",
                               col.row = "#2C7BB6", col.col = "#D7191C", labelsize = 4) +
  labs(title    = "CA Biplot asimétrico: BldgType × SaleCondition",
       subtitle = str_wrap("Mapa de filas en coordenadas principales", 90)) + theme_hp
print(p_ca2_biplot)


# ==================================================================
# e.2) ANÁLISIS DE CORRESPONDENCIAS MÚLTIPLES (MCA)
# ==================================================================

cat("\n--- e.2) Análisis de Correspondencias Múltiples (MCA) ---\n")

mca_vars_activas   <- c("MSZoning", "BldgType", "HouseStyle", "Foundation",
                        "CentralAir", "GarageType", "SaleCondition")
mca_vars_quanti_sup <- c("SalePrice", "GrLivArea", "HouseAge")
mca_vars_quali_sup  <- c("OverallQual")

train_mca <- train %>%
  dplyr::select(all_of(c(mca_vars_activas, mca_vars_quali_sup, mca_vars_quanti_sup))) %>%
  drop_na()

idx_quali_sup  <- which(names(train_mca) %in% mca_vars_quali_sup)
idx_quanti_sup <- which(names(train_mca) %in% mca_vars_quanti_sup)

cat(sprintf("Variables activas: %d | Cuanti. sup.: %d | Cuali. sup.: %d | Obs.: %d\n",
            length(mca_vars_activas), length(mca_vars_quanti_sup),
            length(mca_vars_quali_sup), nrow(train_mca)))

res_mca <- MCA(train_mca, quali.sup = idx_quali_sup,
               quanti.sup = idx_quanti_sup, graph = FALSE, ncp = 5)

eig_mca <- get_eigenvalue(res_mca)
cat("\n--- Autovalores del MCA (primeras 10 dimensiones) ---\n")
print(round(head(eig_mca, 10), 3))

p_scree_mca <- fviz_screeplot(res_mca, addlabels = TRUE, ncp = 15, ylim = c(0, 20)) +
  labs(title = "Scree Plot — MCA: Variables categóricas de vivienda",
       subtitle = str_wrap("% de inercia explicada por dimensión", 90)) + theme_hp
print(p_scree_mca)

# Mapa de categorías activas
p_mca_var <- fviz_mca_var(res_mca, repel = TRUE, col.var = "contrib",
                          gradient.cols = c("#FEE090", "#FC8D59", "#D7191C"),
                          labelsize = 3, ggtheme = theme_hp) +
  labs(title = "MCA — Mapa de categorías (variables activas)",
       subtitle = str_wrap("Coloreado por contribución a las dos primeras dimensiones", 90))
print(p_mca_var)

# Individuos coloreados por OverallQual
p_mca_ind <- fviz_mca_ind(res_mca, geom = "point", habillage = idx_quali_sup,
                          addEllipses = TRUE, ellipse.level = 0.75,
                          pointsize = 1, alpha.ind = 0.3, ggtheme = theme_hp) +
  labs(title = "MCA — Individuos coloreados por Calidad General",
       subtitle = str_wrap("OverallQual como variable cualitativa suplementaria (elipses al 75%)", 90))
print(p_mca_ind)

# Biplot MCA
p_mca_biplot <- fviz_mca_biplot(res_mca, repel = TRUE, geom.ind = "point",
                                col.ind = "gray70", alpha.ind = 0.15,
                                col.var = "contrib",
                                gradient.cols = c("#FEE090", "#D7191C"),
                                labelsize = 3, ggtheme = theme_hp) +
  labs(title = "MCA — Biplot: individuos y categorías de variables",
       subtitle = str_wrap("Las categorías cercanas comparten perfiles similares", 90))
print(p_mca_biplot)

# Contribuciones por dimensión
p_mca_c1 <- fviz_contrib(res_mca, choice = "var", axes = 1, top = 15, fill = "#2C7BB6") +
  labs(title = "Contribución de categorías a Dim.1") + theme_hp
p_mca_c2 <- fviz_contrib(res_mca, choice = "var", axes = 2, top = 15, fill = "#D7191C") +
  labs(title = "Contribución de categorías a Dim.2") + theme_hp
grid.arrange(p_mca_c1, p_mca_c2, ncol = 2,
             top = "Contribuciones al Análisis de Correspondencias Múltiples")

# Descripción de dimensiones
desc_mca <- dimdesc(res_mca, axes = c(1, 2))
cat("\n--- Descripción de la Dimensión 1 del MCA ---\n"); print(desc_mca[[1]])
cat("\n--- Descripción de la Dimensión 2 del MCA ---\n"); print(desc_mca[[2]])

# Tabla de diagnóstico para interpretar MCA: coordenadas, contribuciones y cos2
mca_diag <- tibble(
  Categoria = rownames(res_mca$var$coord),
  Coord_Dim1 = res_mca$var$coord[, 1],
  Coord_Dim2 = res_mca$var$coord[, 2],
  Contrib_Dim1 = res_mca$var$contrib[, 1],
  Contrib_Dim2 = res_mca$var$contrib[, 2],
  Cos2_Dim1 = res_mca$var$cos2[, 1],
  Cos2_Dim2 = res_mca$var$cos2[, 2],
  Cos2_Plano = Cos2_Dim1 + Cos2_Dim2
) %>%
  mutate(Contrib_Total = Contrib_Dim1 + Contrib_Dim2) %>%
  arrange(desc(Contrib_Total))

cat("\nTop 12 categorías activas del MCA por contribución total a Dim.1-2:\n")
print(head(mca_diag, 12))

cat("\nCategorías mejor representadas en el plano Dim.1-Dim.2 del MCA:\n")
print(
  mca_diag %>%
    arrange(desc(Cos2_Plano)) %>%
    slice_head(n = 12)
)

# Variables cuantitativas suplementarias proyectadas
p_mca_quanti <- fviz_mca_var(res_mca, choice = "quanti.sup",
                             repel = TRUE, ggtheme = theme_hp) +
  labs(title = "MCA — Variables cuantitativas suplementarias",
       subtitle = str_wrap("Correlación de SalePrice, GrLivArea y HouseAge con las dimensiones", 90))
print(p_mca_quanti)



# ################################################################
# ##   f) ANÁLISIS CLÚSTER                                      ##
# ################################################################

cat("\n", strrep("=", 65), "\n")
cat("SECCIÓN f) — ANÁLISIS CLÚSTER\n")
cat(strrep("=", 65), "\n")

# ------------------------------------------------------------------
# f.0) Preparación de datos
# ------------------------------------------------------------------
clust_vars <- c("GrLivArea", "TotalBsmtSF", "GarageArea", "LotArea",
                "TotalBaths", "HouseAge", "TotRmsAbvGrd", "Fireplaces")

# --- Filtrado trazable de observaciones válidas (Punto 6) ---
mask_valid      <- complete.cases(train[, clust_vars])
idx_clust_valid <- which(mask_valid)
# Igual que en el PCA: log() de las superficies muy asimétricas y sin ceros
# (LotArea, sobre todo), para que unas pocas parcelas enormes no dominen
# las distancias euclídeas.
train_clust        <- log_si_asimetrica(as.data.frame(train[idx_clust_valid, clust_vars]),
                                        vars_superficie)
train_clust_scaled <- scale(train_clust)
cat(sprintf("\nVariables transformadas con log() para el clúster: %s\n",
            paste(attr(train_clust, "vars_log"), collapse = ", ")))

cat(sprintf("\nVariables para clustering: %d\n", length(clust_vars)))
cat(sprintf("Observaciones válidas para clustering: %d / %d (%.1f%%)\n",
            length(idx_clust_valid), nrow(train),
            100 * length(idx_clust_valid) / nrow(train)))


# ==================================================================
# f.1) K-MEANS: selección del número óptimo
# ==================================================================

cat("\n--- f.1) K-Means Clustering ---\n")

# Método del codo y silueta
set.seed(123)  # k-medias depende del punto de partida aleatorio
p_elbow <- fviz_nbclust(train_clust_scaled, kmeans, method = "wss",
                        k.max = 10, nstart = 50, iter.max = 50) +
  labs(title = "Método del codo — Suma de cuadrados intra-clúster (WSS)",
       subtitle = str_wrap("El 'codo' sugiere el número óptimo de clústeres", 90)) + theme_hp
print(p_elbow)

p_silhouette <- fviz_nbclust(train_clust_scaled, kmeans, method = "silhouette",
                             k.max = 10, nstart = 50, iter.max = 50) +
  labs(title = "Método de la silueta — Anchura media de silueta",
       subtitle = str_wrap("Mayor anchura = mejor separación entre clústeres", 90)) + theme_hp
print(p_silhouette)

# Selección data-driven de K
dist_clust <- dist(train_clust_scaled)
sil_prom <- sapply(2:8, function(k) {
  km_tmp <- kmeans(train_clust_scaled, centers = k, nstart = 50, iter.max = 50)
  mean(silhouette(km_tmp$cluster, dist_clust)[, 3])
})
k_opt <- (2:8)[which.max(sil_prom)]
cat("\nAnchura media de silueta por K:\n")
print(tibble(K = 2:8, Silueta = round(sil_prom, 3)))
cat(sprintf("K óptimo (silueta máxima): K = %d\n", k_opt))


# ------------------------------------------------------------------
# f.2) Comparación K=3, K=4, K=5 
# ------------------------------------------------------------------
# Selección reproducible (Punto 6: semilla antes de cualquier kmeans)
set.seed(123)
km2 <- kmeans(train_clust_scaled, centers = 2, nstart = 50)
km3 <- kmeans(train_clust_scaled, centers = 3, nstart = 50)
km4 <- kmeans(train_clust_scaled, centers = 4, nstart = 50)
km5 <- kmeans(train_clust_scaled, centers = 5, nstart = 50)

cat("\n--- Resultados K-Means ---\n")
cat(sprintf("K=3: BSS/TSS = %.1f%%\n", km3$betweenss/km3$totss*100))
cat(sprintf("K=4: BSS/TSS = %.1f%%\n", km4$betweenss/km4$totss*100))
cat(sprintf("K=5: BSS/TSS = %.1f%%\n", km5$betweenss/km5$totss*100))

# --- Comparación explícita K=2 (óptimo silueta) vs K=4 (elegido) — Punto 5 ---
sil2 <- mean(silhouette(km2$cluster, dist_clust)[, 3])
sil4 <- mean(silhouette(km4$cluster, dist_clust)[, 3])
cat(sprintf("\n--- Comparación K=2 vs K=4 ---\n"))
cat(sprintf("K=2 | Silhouette: %.3f | BSS/TSS: %.1f%%\n",
            sil2, km2$betweenss/km2$totss*100))
cat(sprintf("K=4 | Silhouette: %.3f | BSS/TSS: %.1f%%\n",
            sil4, km4$betweenss/km4$totss*100))
cat("Decisión: K = 4 por interpretabilidad (segmentos de vivienda con perfil claro),\n")
cat("asumiendo una silueta menor que con K = 2. Ojo: BSS/TSS no sirve para elegir K,\n")
cat("porque siempre aumenta al añadir clústeres; la silueta y el codo sí penalizan K altos.\n")

# Visualización comparativa
p_km3 <- fviz_cluster(km3, data = train_clust_scaled,
                      geom = "point", pointsize = 1, alpha = 0.4,
                      ellipse.type = "convex",
                      palette = c("#2C7BB6", "#D7191C", "#1A9641"),
                      ggtheme = theme_hp) +
  labs(title = "K = 3", subtitle = str_wrap(sprintf("BSS/TSS = %.1f%%", km3$betweenss/km3$totss*100), 90))

p_km4 <- fviz_cluster(km4, data = train_clust_scaled,
                      geom = "point", pointsize = 1, alpha = 0.4,
                      ellipse.type = "convex",
                      palette = c("#2C7BB6", "#D7191C", "#1A9641", "#FDAE61"),
                      ggtheme = theme_hp) +
  labs(title = "K = 4", subtitle = str_wrap(sprintf("BSS/TSS = %.1f%%", km4$betweenss/km4$totss*100), 90))

p_km5 <- fviz_cluster(km5, data = train_clust_scaled,
                      geom = "point", pointsize = 1, alpha = 0.4,
                      ellipse.type = "convex", ggtheme = theme_hp) +
  labs(title = "K = 5", subtitle = str_wrap(sprintf("BSS/TSS = %.1f%%", km5$betweenss/km5$totss*100), 90))

grid.arrange(p_km3, p_km4, p_km5, ncol = 3,
             top = "Comparación de agrupamientos K-Means (K = 3, 4, 5)")

# Elegimos K = 4 (ver justificación anterior)
km_final <- km4

# Gráfico de silueta para K final
sil_km <- silhouette(km_final$cluster, dist_clust)
p_sil <- fviz_silhouette(sil_km, palette = c("#2C7BB6", "#D7191C", "#1A9641", "#FDAE61")) +
  labs(title    = sprintf("Gráfico de silueta — K-Means (K = %d)", length(km_final$size)),
       subtitle = str_wrap(sprintf("Anchura media de silueta: %.3f", mean(sil_km[, 3])), 90)) + theme_hp
print(p_sil)


# ==================================================================
# f.3) CLÚSTER JERÁRQUICO
# ==================================================================
# Se comparan los cuatro métodos: completo, promedio, individual y centroide.
# La selección se realiza mediante el coeficiente cofenético, que mide
# la correlación entre las distancias originales y las reconstruidas
# a partir del dendrograma (valores cercanos a 1 = mejor fidelidad).
# ==================================================================

cat("\n--- f.3) Clúster Jerárquico ---\n")

# ------------------------------------------------------------------
# Preparación: matrices de distancia
# ------------------------------------------------------------------
# El método "centroid" de hclust requiere distancias euclídeas AL
# CUADRADO como input. Por eso se construye una matriz
# específica para él, mientras que los otros tres enlaces usan la
# distancia euclídea estándar.

# Muestra reducida para dendrogramas legibles
set.seed(123)
n_sample     <- 200
idx_sample   <- sample(nrow(train_clust_scaled), n_sample)
clust_sample <- train_clust_scaled[idx_sample, ]
dist_eucl    <- dist(clust_sample, method = "euclidean")
dist_eucl_sq <- dist_eucl^2

# ------------------------------------------------------------------
# Ajuste de los cuatro métodos de enlace
# ------------------------------------------------------------------
hc_complete <- hclust(dist_eucl,    method = "complete")
hc_average  <- hclust(dist_eucl,    method = "average")
hc_single   <- hclust(dist_eucl,    method = "single")
hc_centroid <- hclust(dist_eucl_sq, method = "centroid")

# ------------------------------------------------------------------
# Visualización comparativa de los cuatro dendrogramas
# ------------------------------------------------------------------
par(mfrow = c(2, 2))
plot(hc_complete, labels = FALSE, hang = -1, cex = 0.5,
     main = "Vinculación Completa",   xlab = "", sub = "")
plot(hc_average,  labels = FALSE, hang = -1, cex = 0.5,
     main = "Vinculación Promedio",   xlab = "", sub = "")
plot(hc_single,   labels = FALSE, hang = -1, cex = 0.5,
     main = "Vinculación Individual", xlab = "", sub = "")
plot(hc_centroid, labels = FALSE, hang = -1, cex = 0.5,
     main = "Vinculación Centroide",  xlab = "", sub = "")
par(mfrow = c(1, 1))

# ------------------------------------------------------------------
# Coeficiente cofenético: correlación entre distancias originales
# y distancias reconstruidas desde el dendrograma
# ------------------------------------------------------------------
# Importante: para centroid, la comparación se hace contra la matriz
# de distancias al cuadrado (que es la que realmente se usó).
coph_complete <- cor(cophenetic(hc_complete), dist_eucl)
coph_average  <- cor(cophenetic(hc_average),  dist_eucl)
coph_single   <- cor(cophenetic(hc_single),   dist_eucl)
coph_centroid <- cor(cophenetic(hc_centroid), dist_eucl_sq)

cat("\nCoeficientes cofenéticos (correlación dist. original ↔ dist. cofenética):\n")
cat(sprintf("  Completa   : %.4f\n", coph_complete))
cat(sprintf("  Promedio   : %.4f\n", coph_average))
cat(sprintf("  Individual : %.4f\n", coph_single))
cat(sprintf("  Centroide  : %.4f\n", coph_centroid))

metodos_coph <- c(Completa   = coph_complete,
                  Promedio   = coph_average,
                  Individual = coph_single,
                  Centroide  = coph_centroid)

# ------------------------------------------------------------------
# Diagnóstico de inversiones en el método del centroide
# ------------------------------------------------------------------
# El temario advierte que centroid puede producir inversiones:
# fusiones que ocurren a una altura MENOR que la de fusiones previas,
# lo que rompe la interpretación del dendrograma.

inversiones_centroid <- sum(diff(hc_centroid$height) < 0)
cat(sprintf("\nInversiones detectadas en el dendrograma de centroide: %d\n",
            inversiones_centroid))
if (inversiones_centroid > 0) {
  cat("   → Confirma la advertencia teórica del temario: el método\n")
  cat("     de centroide produce fusiones a alturas decrecientes,\n")
  cat("     dificultando la interpretación jerárquica del árbol.\n")
}

# ------------------------------------------------------------------
# Selección del método final
# ------------------------------------------------------------------
# Los apuntes (cluster_2.pdf) descartan:
#   - Individual (single) por el efecto de encadenamiento (chaining)
#   - Centroide por las inversiones en el dendrograma
#
# Limitación del coeficiente cofenético como criterio de elección: mide
# lo bien que el ÁRBOL COMPLETO reproduce las distancias, no la calidad
# de la PARTICIÓN en K grupos, y favorece sistemáticamente a la
# vinculación promedio. En estos datos, el corte en K = 4 de promedio
# deja casi todas las viviendas en un solo grupo y separa unos pocos
# atípicos: un resultado inservible como segmentación.
#
# Por eso se elige entre completa, promedio y Ward (Ward.D2, criterio de
# mínima varianza intra-grupo, el mismo objetivo que k-medias) según la
# CALIDAD DE LA PARTICIÓN en K = 4 sobre la muestra completa:
#   1. Se descartan las particiones degeneradas (algún grupo con < 2 %
#      de las viviendas).
#   2. Entre las restantes, se elige la de mayor silueta media.
K_hc <- 4

candidatos_hc <- c(Completa = "complete", Promedio = "average", Ward = "ward.D2")

eval_hc <- purrr::map_dfr(names(candidatos_hc), function(nm) {
  hc  <- fastcluster::hclust(dist_clust, method = candidatos_hc[[nm]])
  cl  <- cutree(hc, k = K_hc)
  tibble(
    Metodo          = nm,
    Silueta         = mean(silhouette(cl, dist_clust)[, 3]),
    Pct_grupo_menor = 100 * min(table(cl)) / length(cl),
    Tamanos         = paste(sort(as.integer(table(cl)), decreasing = TRUE), collapse = " / ")
  )
}) %>%
  mutate(Degenerada = Pct_grupo_menor < 2)

cat("\nCalidad de la partición en K = 4 (muestra completa):\n")
print(eval_hc %>% mutate(Silueta = round(Silueta, 3), Pct_grupo_menor = round(Pct_grupo_menor, 1)))

mejor_metodo  <- eval_hc %>% filter(!Degenerada) %>% slice_max(Silueta, n = 1) %>% pull(Metodo)
if (length(mejor_metodo) == 0) mejor_metodo <- "Ward"   # todas degeneradas: Ward es el más equilibrado
metodo_hclust <- candidatos_hc[[mejor_metodo]]

cat(sprintf("\nMétodo seleccionado: %s (silueta = %.3f, partición no degenerada)\n",
            mejor_metodo, eval_hc$Silueta[eval_hc$Metodo == mejor_metodo]))
cat("     · Individual descartado por crear clústeres en cadena elongados\n")
cat("     · Centroide descartado por inversiones en el dendrograma\n")
cat("     · Completa / promedio / Ward comparados por la calidad de la partición en K = 4\n")

# Árbol del método elegido sobre la submuestra (para el dendrograma)
hc_final <- hclust(dist_eucl, method = metodo_hclust)

# ------------------------------------------------------------------
# Ejecución sobre la muestra completa con fastcluster
# ------------------------------------------------------------------
hc_full       <- fastcluster::hclust(dist_clust, method = metodo_hclust)
clust_hc_full <- cutree(hc_full, k = K_hc)

cat(sprintf("\nDistribución en clústeres jerárquicos (muestra completa, K = %d):\n", K_hc))
print(table(clust_hc_full))

# ------------------------------------------------------------------
# Dendrograma final con corte en K = 4
# ------------------------------------------------------------------
dend_final <- as.dendrogram(hc_final)
dend_final <- color_branches(dend_final, k = 4,
                             col = c("#2C7BB6", "#D7191C", "#1A9641", "#FDAE61"))
par(mar = c(2, 4, 3, 1))
plot(dend_final,
     main = sprintf("Dendrograma — Método %s (n = %d, K = 4)",
                    mejor_metodo, n_sample),
     ylab = "Altura (distancia)", leaflab = "none")
cutree_height <- mean(c(sort(hc_final$height, decreasing = TRUE)[3],
                        sort(hc_final$height, decreasing = TRUE)[4]))
abline(h = cutree_height, col = "gray40", lty = 2, lwd = 1.5)
text(10, cutree_height + 0.5, "Corte K = 4", col = "gray40", cex = 0.9)
par(mar = c(5, 4, 4, 2) + 0.1)

# Partición sobre la submuestra (para el gráfico en plano PCA)
clust_hc <- cutree(hc_final, k = 4)

# ------------------------------------------------------------------
# Comparación K-Means vs Jerárquico (sobre muestra completa)
# ------------------------------------------------------------------
ari <- mclust::adjustedRandIndex(km_final$cluster, clust_hc_full)
cat(sprintf("\nÍndice de Rand ajustado (K-Means vs Jerárquico %s): %.3f\n",
            mejor_metodo, ari))
cat("Tabla cruzada de particiones (K-Means vs Jerárquico):\n")
print(table(KMeans = km_final$cluster, Jerarquico = clust_hc_full))

# ------------------------------------------------------------------
# Visualización en el plano PCA
# ------------------------------------------------------------------
p_hc_pca <- fviz_cluster(list(data = clust_sample, cluster = clust_hc),
                         geom = "point", pointsize = 1.5, alpha = 0.5,
                         ellipse.type = "convex",
                         palette = c("#2C7BB6", "#D7191C", "#1A9641", "#FDAE61"),
                         ggtheme = theme_hp) +
  labs(title    = sprintf("Clúster Jerárquico (%s, K = 4) — Proyección en plano PCA",
                          mejor_metodo),
       subtitle = str_wrap(sprintf("Muestra de %d observaciones | Distancia euclídea", n_sample), 90))
print(p_hc_pca)

# ==================================================================
# f.4) PERFILADO Y COMPARACIÓN DE CLÚSTERES
# ==================================================================

cat("\n--- f.4) Perfilado de clústeres (K-Means, K=4) ---\n")

train$Cluster_KM <- NA
train$Cluster_KM[idx_clust_valid] <- km_final$cluster
train$Cluster_KM <- factor(train$Cluster_KM)

# Test de integridad — Punto 6
stopifnot(sum(!is.na(train$Cluster_KM)) == length(km_final$cluster))

# Estadísticos descriptivos por clúster
perfil_clust <- train %>%
  filter(!is.na(Cluster_KM)) %>%
  group_by(Cluster_KM) %>%
  summarise(
    N              = n(),
    Precio_Med     = round(median(SalePrice)),
    Precio_Mean    = round(mean(SalePrice)),
    GrLivArea_Med  = round(median(GrLivArea)),
    TotalBsmtSF_Med = round(median(TotalBsmtSF)),
    GarageArea_Med = round(median(GarageArea)),
    LotArea_Med    = round(median(LotArea)),
    HouseAge_Med   = round(median(HouseAge)),
    TotalBaths_Med = round(median(TotalBaths), 1),
    .groups = "drop"
  )
cat("\nPerfil de cada clúster (medianas):\n"); print(perfil_clust)

# Boxplot: SalePrice por clúster + Kruskal-Wallis.
# El precio NO se usó para formar los clústeres, así que esta comparación
# es una validación externa: ¿los segmentos físicos tienen precios distintos?
kw_clust <- kw_resumen(train$SalePrice, train$Cluster_KM)
p_clust_price <- train %>%
  filter(!is.na(Cluster_KM)) %>%
  ggplot(aes(x = Cluster_KM, y = SalePrice, fill = Cluster_KM)) +
  geom_boxplot(outlier.alpha = 0.3, alpha = 0.7) +
  scale_y_continuous(labels = label_dollar()) +
  scale_fill_manual(values = c("#2C7BB6", "#D7191C", "#1A9641", "#FDAE61")) +
  labs(title = "Distribución del precio de venta por clúster (K-Means, K=4)",
       subtitle = str_wrap(sprintf(paste0("Kruskal-Wallis: %s, eta2_H = %.2f (%s). El precio no se usó ",
                                 "para formar los clústeres"),
                          fmt_p(kw_clust$p_valor), kw_clust$eta2_H, kw_clust$Efecto), 90),
       x = "Clúster", y = "Precio de venta (USD)") +
  theme_hp + theme(legend.position = "none")
print(p_clust_price)
guardar_fig(p_clust_price, "06_clusters_precio")

# Heatmap de centroides estandarizados
centroides_df <- as.data.frame(km_final$centers)
centroides_df$Cluster <- paste0("C", 1:4)
centroides_long <- centroides_df %>%
  pivot_longer(cols = -Cluster, names_to = "Variable", values_to = "Valor_Z")

p_heatmap <- ggplot(centroides_long,
                    aes(x = Variable, y = Cluster, fill = Valor_Z)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = round(Valor_Z, 2)), size = 3.5, fontface = "bold") +
  scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C",
                       midpoint = 0, name = "Z-Score") +
  labs(title = "Heatmap de centroides estandarizados (K-Means, K=4)",
       subtitle = str_wrap(sprintf("Rojo = por encima de la media; Azul = por debajo. En escala log: %s",
                          paste(attr(train_clust, "vars_log"), collapse = ", ")), 90),
       x = NULL, y = "Clúster") +
  theme_hp + theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
                   panel.grid = element_blank())
print(p_heatmap)
guardar_fig(p_heatmap, "07_clusters_perfil")

# Distribución de OverallQual por clúster
p_clust_qual <- train %>%
  filter(!is.na(Cluster_KM)) %>%
  ggplot(aes(x = Cluster_KM, fill = OverallQual)) +
  geom_bar(position = "fill", alpha = 0.85) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_viridis_d(option = "plasma", name = "Calidad\nGeneral") +
  labs(title = "Composición de calidad general por clúster",
       x = "Clúster", y = "Proporción") + theme_hp
print(p_clust_qual)

# Tabla cruzada: Clúster × OverallQual con Chi-cuadrado
tabla_clust_qual <- table(train$Cluster_KM[!is.na(train$Cluster_KM)],
                          train$OverallQual[!is.na(train$Cluster_KM)])
cat("\nTabla cruzada: Clúster K-Means × Calidad General\n")
print(tabla_clust_qual)

chi_clust <- test_independencia(tabla_clust_qual, "Clúster K-Means × Calidad General")
v_clust_qual <- v_cramer(tabla_clust_qual, corregida = TRUE)
cat(sprintf("V de Cramér (corregida) Clúster × Calidad = %.2f (%s)\n",
            v_clust_qual, interpretar_fuerza(v_clust_qual)))


# ==============================================================
# RESUMEN FINAL
# ==============================================================
cat("\n", strrep("=", 65), "\n")
cat("✓ ANÁLISIS COMPLETO FINALIZADO CON ÉXITO.\n")
cat(strrep("=", 65), "\n")
cat("\nResumen de resultados:\n")
cat(sprintf("  Preprocesado : %d obs. | %d variables\n", nrow(train), ncol(train)))
cat(sprintf("  PCA          : Kaiser = %d CPs | 80%% varianza = %d CPs\n", n_kaiser, n_80))
cat(sprintf("  CA simple    : Neighborhood × Calidad, test de independencia %s\n",
            fmt_p(chi_test_1$p.value)))
cat(sprintf("  MCA          : %d variables categóricas activas\n", length(mca_vars_activas)))
cat(sprintf("  K-Means      : K = 4 | BSS/TSS = %.1f%%\n", km_final$betweenss/km_final$totss*100))
cat(sprintf("  Jerárquico   : Método = %s | silueta (K = %d) = %.3f | ARI con K-Means = %.2f\n",
            mejor_metodo, K_hc, eval_hc$Silueta[eval_hc$Metodo == mejor_metodo], ari))
cat(strrep("=", 65), "\n")

