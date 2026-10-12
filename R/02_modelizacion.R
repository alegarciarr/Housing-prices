# ==============================================================
# 02 — MODELIZACIÓN PREDICTIVA DEL PRECIO DE VENTA
# House Prices – Advanced Regression Techniques (Ames, Iowa)
# ==============================================================
#
# Este script parte de los datos ya preprocesados por
# "01_preprocesado_EDA_multivariante.R" (archivo data/train_preprocesado.rds).
#
# OBJETIVO: predecir SalePrice y entender qué lo determina.
#
# ESTRUCTURA
#   M.0  Paquetes y funciones auxiliares
#   M.1  Variable respuesta: por qué log(SalePrice)
#   M.2  Preparación de predictores y partición entrenamiento / test
#   M.3  Regresión lineal múltiple (modelo interpretable) y diagnosis
#   M.4  Regresión penalizada: Ridge, Lasso y Elastic Net
#   M.5  Reducción de dimensión: PCR y PLS
#   M.6  Análisis factorial + regresión sobre los factores
#   M.7  Modelo aditivo generalizado (GAM): efectos no lineales
#   M.8  Random Forest y Gradient Boosting
#   M.9  Comparación de modelos por validación cruzada
#   M.10 Evaluación final en el conjunto de test
#
# PRINCIPIOS DE RIGOR QUE SE SIGUEN
#   1. Separación estricta entrenamiento / test. El test (20 %) se aparta
#      al principio y solo se usa UNA vez, al final. Todas las decisiones
#      (variables, hiperparámetros, número de factores...) se toman con
#      el conjunto de entrenamiento.
#   2. Lo que se "aprende" de los datos (escalado, puntuaciones
#      factoriales, nº de componentes, penalización...) se ajusta DENTRO
#      de cada partición de la validación cruzada, para que el error
#      estimado sea honesto. Excepciones, por coste de cálculo: mtry del
#      Random Forest, nº de árboles del GBM y nº de factores se eligen una
#      vez con todo el entrenamiento (la VC puede ser algo optimista para
#      esos modelos; el test final no tiene ese sesgo).
#   3. Todos los modelos se evalúan con las MISMAS particiones de
#      validación cruzada, lo que permite compararlos por parejas.
#   4. La inferencia (p-valores, intervalos) solo se hace en los modelos
#      que la admiten (MCO, regresión sobre factores y GAM), comprobando
#      supuestos y con errores estándar robustos si no se cumplen. En
#      Lasso, PLS o árboles no hay p-valores válidos: solo se miden por su
#      error de predicción.
# ==============================================================


# ==============================================================
# M.0 PAQUETES Y FUNCIONES AUXILIARES
# ==============================================================
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")

pacman::p_load(
  tidyverse, scales, gridExtra, viridis,
  glmnet, pls, psych, GPArotation, mgcv, ranger, gbm,
  lmtest, sandwich
)
# Se usan con paquete::función, sin cargarlos (evita conflictos de nombres)
for (pkg in c("car", "MASS")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

theme_hp <- theme_minimal(base_size = 11) +
  theme(
    plot.title    = element_text(face = "bold", size = 13, hjust = 0),
    plot.subtitle = element_text(color = "grey40", size = 10),
    axis.title    = element_text(size = 10),
    legend.title  = element_text(face = "bold", size = 9),
    strip.text    = element_text(face = "bold")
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

fmt_p <- function(p) {
  ifelse(is.na(p), "p = NA",
         ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))
}

# Métricas (sobre log(SalePrice) salvo que se indique lo contrario)
rmse <- function(obs, pred) sqrt(mean((obs - pred)^2))
r2   <- function(obs, pred) 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)

# Elimina columnas sin variabilidad (pueden aparecer al subdividir los datos)
columnas_con_varianza <- function(X) {
  colnames(X)[apply(X, 2, function(x) var(x) > 0)]
}

set.seed(2026)


# ==============================================================
# M.1 VARIABLE RESPUESTA: POR QUÉ log(SalePrice)
# ==============================================================
archivo_datos <- file.path(dir_datos, "train_preprocesado.rds")
if (!file.exists(archivo_datos)) {
  stop("No se encuentra ", archivo_datos, ". Ejecuta antes ",
       "R/01_preprocesado_EDA_multivariante.R (genera ese archivo).")
}
datos <- readRDS(archivo_datos)

cat(strrep("=", 65), "\n")
cat("M.1 — VARIABLE RESPUESTA\n")
cat(strrep("=", 65), "\n")

# Tres razones para modelizar log(SalePrice) en lugar del precio:
#   1. El lambda óptimo de Box-Cox es ≈ 0 (ver EDA): el log es casi la
#      transformación óptima y no requiere estimar ningún parámetro.
#   2. Estabiliza la varianza: en euros/dólares, el error crece con el
#      precio (una casa de 500.000 $ "admite" errores mayores que una de
#      100.000 $). En logaritmos, los errores son relativos (porcentuales).
#   3. Interpretación: un coeficiente b equivale a un efecto de
#      (exp(b) - 1) × 100 % sobre el precio.
#   (Además, la métrica oficial de Kaggle es el RMSE de log(SalePrice).)
#
# Comprobación gráfica: residuos de una regresión simple con el precio
# original frente a la versión en logaritmos.
mod_bruto <- lm(SalePrice ~ GrLivArea, data = datos)
mod_log   <- lm(log(SalePrice) ~ log(GrLivArea), data = datos)

bp_bruto <- lmtest::bptest(mod_bruto)
bp_log   <- lmtest::bptest(mod_log)

df_resid <- bind_rows(
  tibble(Modelo = "Precio ~ superficie (escala original)",
         Ajustado = fitted(mod_bruto), Residuo = resid(mod_bruto) / sd(resid(mod_bruto))),
  tibble(Modelo = "log(Precio) ~ log(superficie)",
         Ajustado = fitted(mod_log), Residuo = resid(mod_log) / sd(resid(mod_log)))
)

p_por_que_log <- ggplot(df_resid, aes(Ajustado, Residuo)) +
  geom_point(alpha = 0.3, size = 1, color = "#2C7BB6") +
  geom_hline(yintercept = 0, color = "grey30") +
  geom_smooth(aes(y = abs(Residuo)), method = "loess", formula = y ~ x,
              se = FALSE, color = "#D7191C", linewidth = 1) +
  facet_wrap(~ Modelo, scales = "free_x") +
  labs(
    title    = "Por qué se modeliza log(SalePrice): estabilización de la varianza",
    subtitle = str_wrap(sprintf(paste0("Línea roja = tamaño medio del residuo. Escala original: crece con el precio ",
                              "(Breusch-Pagan = %.0f, %s). En logaritmos se reduce mucho (BP = %.0f, %s)"),
                       bp_bruto$statistic, fmt_p(bp_bruto$p.value),
                       bp_log$statistic, fmt_p(bp_log$p.value)), 80),
    x = "Valor ajustado", y = "Residuo estandarizado"
  ) + theme_hp
print(p_por_que_log)
guardar_fig(p_por_que_log, "08_por_que_log")

cat(sprintf("Breusch-Pagan (escala original): BP = %.1f, %s\n", bp_bruto$statistic, fmt_p(bp_bruto$p.value)))
cat(sprintf("Breusch-Pagan (logaritmos)     : BP = %.1f, %s\n", bp_log$statistic, fmt_p(bp_log$p.value)))
cat("Con logaritmos la heterocedasticidad se reduce mucho (aunque puede no desaparecer del todo:\n")
cat("por eso en el modelo lineal se usarán errores estándar robustos).\n")


# ==============================================================
# M.2 PREPARACIÓN DE PREDICTORES Y PARTICIÓN
# ==============================================================
cat("\n", strrep("=", 65), "\n")
cat("M.2 — PREPARACIÓN DE PREDICTORES Y PARTICIÓN ENTRENAMIENTO / TEST\n")
cat(strrep("=", 65), "\n")

# --- M.2.1 Variables que NO pueden ser predictores ---
# · Id: identificador sin significado.
# · SalePrice y SalePrice_BC: son la respuesta (fuga de información).
# · Copias auxiliares (z-scores, dummies ya creadas, contador de atípicos).
datos_mod <- datos %>%
  mutate(y = log(SalePrice)) %>%
  dplyr::select(-Id, -SalePrice, -SalePrice_BC, -N_atipicos,
                -ends_with("_z"),
                -starts_with("Neighborhood_"), -starts_with("BldgType_"),
                -starts_with("SaleCondition_"))

# --- M.2.2 Escalas ordinales de calidad -> puntuación numérica ---
# None = 0, Po = 1, Fa = 2, TA = 3, Gd = 4, Ex = 5. Respeta el orden y
# permite interpretar "un nivel más de calidad", con 1 parámetro en vez
# de 5. OverallQual y OverallCond pasan a su valor 1-10.
vars_calidad <- c("ExterQual", "ExterCond", "BsmtQual", "BsmtCond", "HeatingQC",
                  "KitchenQual", "FireplaceQu", "GarageQual", "GarageCond")
datos_mod <- datos_mod %>%
  mutate(
    across(all_of(intersect(vars_calidad, names(.))), ~ as.integer(.x) - 1L),
    OverallQual          = as.integer(as.character(OverallQual)),
    OverallCond          = as.integer(as.character(OverallCond)),
    LotFrontage_imputada = as.integer(LotFrontage_imputada)
  )

# --- M.2.3 Logaritmo de superficies asimétricas sin ceros ---
# En un modelo log-log el coeficiente es una ELASTICIDAD (+1 % de
# superficie -> +b % de precio) y se reduce el peso de los valores
# extremos (que se conservaron en el preprocesado).
vars_log <- c("GrLivArea", "LotArea", "LotFrontage", "FlrSF_1st", "TotalSF")
datos_mod <- datos_mod %>%
  mutate(across(all_of(vars_log), log, .names = "log_{.col}")) %>%
  dplyr::select(-all_of(vars_log))

# --- M.2.4 Categorías poco frecuentes ---
# Niveles con menos de 15 viviendas se agrupan en "Otros": con tan pocos
# casos su coeficiente sería muy inestable y, al partir los datos, podrían
# no aparecer en el entrenamiento. Solo se usa la frecuencia de los
# predictores (no el precio), por lo que no hay fuga de información.
vars_nominales <- names(datos_mod)[sapply(datos_mod, is.factor)]
datos_mod <- datos_mod %>%
  mutate(across(all_of(vars_nominales),
                ~ forcats::fct_lump_min(factor(.x, ordered = FALSE), min = 15,
                                        other_level = "Otros")))
# Variables que quedan con un solo nivel no aportan nada
un_nivel <- names(datos_mod)[sapply(datos_mod, function(x) is.factor(x) && nlevels(x) < 2)]
datos_mod <- datos_mod %>% dplyr::select(-all_of(un_nivel))

stopifnot(!anyNA(datos_mod))
cat(sprintf("Predictores disponibles: %d (%d numéricos, %d categóricos)\n",
            ncol(datos_mod) - 1,
            sum(sapply(datos_mod %>% dplyr::select(-y), is.numeric)),
            sum(sapply(datos_mod, is.factor))))

# --- M.2.5 Partición estratificada 80 / 20 ---
# Estratificada por quintiles del precio: así entrenamiento y test tienen
# la misma distribución de precios (incluidas las casas caras, que son
# las más difíciles de predecir).
quintil  <- cut(datos_mod$y, quantile(datos_mod$y, 0:5 / 5), include.lowest = TRUE)
idx_test <- unlist(lapply(split(seq_len(nrow(datos_mod)), quintil),
                          function(ix) sample(ix, round(0.2 * length(ix)))))

train <- datos_mod[-idx_test, ]
test  <- datos_mod[idx_test, ]
cat(sprintf("Entrenamiento: %d viviendas | Test: %d viviendas (se aparta hasta M.10)\n",
            nrow(train), nrow(test)))

p_particion <- bind_rows(tibble(Conjunto = "Entrenamiento", y = train$y),
                         tibble(Conjunto = "Test", y = test$y)) %>%
  ggplot(aes(x = y, fill = Conjunto)) +
  geom_density(alpha = 0.45) +
  scale_fill_manual(values = c("Entrenamiento" = "#2C7BB6", "Test" = "#D7191C")) +
  labs(title    = "Partición estratificada: el precio se distribuye igual en ambos conjuntos",
       subtitle = str_wrap(sprintf("Kolmogorov-Smirnov (entrenamiento vs test): %s",
                          fmt_p(suppressWarnings(ks.test(train$y, test$y))$p.value)), 80),
       x = "log(SalePrice)", y = "Densidad") +
  theme_hp + theme(legend.position = "bottom")
print(p_particion)

# --- M.2.6 Particiones de validación cruzada (comunes a todos los modelos) ---
# 10 particiones, también estratificadas por precio.
K <- 10
quintil_tr <- cut(train$y, quantile(train$y, 0:5 / 5), include.lowest = TRUE)
fold_id <- integer(nrow(train))
for (q in levels(quintil_tr)) {
  ix <- which(quintil_tr == q)
  fold_id[ix] <- sample(rep(seq_len(K), length.out = length(ix)))
}

# --- M.2.7 Matriz de diseño (para glmnet, PCR y PLS) ---
# Las variables categóricas se convierten en indicadoras. Se construye una
# sola vez con todos los datos para que train y test tengan las mismas
# columnas (solo se usan los niveles de los predictores, no el precio).
X_todo  <- model.matrix(y ~ ., data = datos_mod)[, -1]
X_train <- X_todo[-idx_test, ]
X_test  <- X_todo[idx_test, ]
cat(sprintf("Matriz de diseño: %d columnas (tras convertir categorías en indicadoras)\n",
            ncol(X_todo)))


# ==============================================================
# M.3 REGRESIÓN LINEAL MÚLTIPLE (MODELO INTERPRETABLE)
# ==============================================================
cat("\n", strrep("=", 65), "\n")
cat("M.3 — REGRESIÓN LINEAL MÚLTIPLE\n")
cat(strrep("=", 65), "\n")

# --- M.3.1 Selección de variables guiada por el EDA ---
# No se meten las ~80 variables: con tantas, el modelo lineal sería
# inestable e ininterpretable (para eso están Lasso y compañía en M.4).
# Se eligen las variables más asociadas con el precio en el EDA (Spearman
# y Kruskal-Wallis), evitando redundancias exactas:
#   · Tamaño:    log_GrLivArea (vivienda), TotalBsmtSF (sótano), GarageCars, log_LotArea (parcela)
#   · Calidad:   OverallQual, KitchenQual, OverallCond
#   · Edad:      HouseAge, RemodAge
#   · Equipamiento: TotalBaths, Fireplaces, CentralAir
#   · Ubicación: Neighborhood, MSZoning
#   · Tipo de venta: SaleCondition
# Se excluyen TotalSF y QualSF porque son combinaciones de otras variables
# incluidas (colinealidad), y GarageArea por ser casi equivalente a GarageCars.
# TotalBsmtSF se expresa en cientos de pies² para que el coeficiente sea legible.
train <- train %>% mutate(Bsmt_100 = TotalBsmtSF / 100)
test  <- test  %>% mutate(Bsmt_100 = TotalBsmtSF / 100)

formula_mco <- y ~ OverallQual + log_GrLivArea + Bsmt_100 + GarageCars +
  TotalBaths + HouseAge + RemodAge + Fireplaces + KitchenQual +
  log_LotArea + OverallCond + CentralAir + MSZoning + SaleCondition + Neighborhood

mco <- lm(formula_mco, data = train)

# --- M.3.2 Multicolinealidad: VIF ---
# GVIF^(1/(2·gl)) permite comparar variables con distinto nº de parámetros
# (las categóricas). Equivale a la raíz del VIF clásico: umbral habitual
# sqrt(5) ≈ 2,24 (preocupante) y sqrt(10) ≈ 3,16 (grave).
vif_tab <- car::vif(mco)
vif_df <- tibble(
  Variable = rownames(vif_tab),
  GVIF_aj  = vif_tab[, "GVIF^(1/(2*Df))"]
) %>% arrange(desc(GVIF_aj))

cat("\nMulticolinealidad (GVIF ajustado):\n")
print(vif_df %>% mutate(GVIF_aj = round(GVIF_aj, 2)), n = Inf)

p_vif <- ggplot(vif_df, aes(x = reorder(Variable, GVIF_aj), y = GVIF_aj)) +
  geom_col(fill = "#2C7BB6", alpha = 0.85) +
  geom_hline(yintercept = sqrt(5), linetype = "dashed", color = "#FDAE61") +
  geom_hline(yintercept = sqrt(10), linetype = "dashed", color = "#D7191C") +
  coord_flip() +
  labs(title    = "Multicolinealidad del modelo lineal (GVIF ajustado)",
       subtitle = str_wrap("Naranja: VIF = 5 (vigilar). Rojo: VIF = 10 (grave). Todas las variables quedan por debajo", 80),
       x = NULL, y = "GVIF^(1/(2·gl))") + theme_hp
print(p_vif)

# --- M.3.3 Diagnosis de los supuestos ---
diag_mco <- tibble(
  Ajustado  = fitted(mco),
  Residuo   = rstandard(mco),
  Leverage  = hatvalues(mco),
  Cook      = cooks.distance(mco)
)
n_tr <- nrow(train)
umbral_cook <- 4 / n_tr

p_d1 <- ggplot(diag_mco, aes(Ajustado, Residuo)) +
  geom_point(alpha = 0.35, size = 1, color = "#2C7BB6") +
  geom_hline(yintercept = 0) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, color = "#D7191C") +
  labs(title = "Residuos vs ajustados", subtitle = str_wrap("Linealidad: la curva roja debe ser plana", 80),
       x = "Ajustado", y = "Residuo estandarizado") + theme_hp
p_d2 <- ggplot(diag_mco, aes(sample = Residuo)) +
  stat_qq(alpha = 0.35, size = 1, color = "#2C7BB6") + stat_qq_line(color = "#D7191C") +
  labs(title = "QQ-plot de los residuos", subtitle = str_wrap("Normalidad: los puntos deben seguir la recta", 80),
       x = "Cuantiles teóricos", y = "Cuantiles muestrales") + theme_hp
p_d3 <- ggplot(diag_mco, aes(Ajustado, sqrt(abs(Residuo)))) +
  geom_point(alpha = 0.35, size = 1, color = "#2C7BB6") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, color = "#D7191C") +
  labs(title = "Escala-localización", subtitle = str_wrap("Homocedasticidad: la curva debe ser plana", 80),
       x = "Ajustado", y = "raíz de |residuo estandarizado|") + theme_hp
p_d4 <- ggplot(diag_mco, aes(Leverage, Residuo, size = Cook)) +
  geom_point(alpha = 0.35, color = "#2C7BB6") +
  geom_point(data = filter(diag_mco, Cook > umbral_cook), color = "#D7191C", alpha = 0.7) +
  scale_size_continuous(range = c(0.5, 4), guide = "none") +
  labs(title = "Influencia (distancia de Cook)",
       subtitle = str_wrap(sprintf("Rojo: Cook > 4/n (%d viviendas)", sum(diag_mco$Cook > umbral_cook)), 80),
       x = "Leverage (apalancamiento)", y = "Residuo estandarizado") + theme_hp
grid.arrange(p_d1, p_d2, p_d3, p_d4, ncol = 2,
             top = "Diagnosis del modelo lineal múltiple (conjunto de entrenamiento)")

# Contrastes formales
bp_mco    <- lmtest::bptest(mco)                       # homocedasticidad
reset_mco <- lmtest::resettest(mco, power = 2:3)        # forma funcional
cat("\nContrastes de diagnosis:\n")
cat(sprintf("  Breusch-Pagan (H0: varianza constante)    : BP = %.1f, %s\n",
            bp_mco$statistic, fmt_p(bp_mco$p.value)))
cat(sprintf("  RESET de Ramsey (H0: forma funcional bien) : F = %.2f, %s\n",
            reset_mco$statistic, fmt_p(reset_mco$p.value)))
cat(sprintf("  Viviendas influyentes (Cook > 4/n)         : %d de %d (Cook máximo = %.3f)\n",
            sum(diag_mco$Cook > umbral_cook), n_tr, max(diag_mco$Cook)))
cat("Lectura:\n")
cat("  · Las colas del QQ-plot son más pesadas que las de la normal (algunas ventas\n")
cat("    muy por encima o por debajo de lo esperado). Con n > 1.000, el teorema central\n")
cat("    del límite mantiene la validez aproximada de la inferencia sobre los coeficientes.\n")
if (bp_mco$p.value < 0.05) {
  cat("  · Hay heterocedasticidad: se usan errores estándar ROBUSTOS (HC3) para todos\n")
  cat("    los intervalos y p-valores. Los coeficientes no cambian; solo su precisión.\n")
}
if (reset_mco$p.value < 0.05) {
  cat("  · RESET significativo: hay no linealidades que el modelo lineal no recoge.\n")
  cat("    Se exploran en M.7 con un modelo aditivo (GAM).\n")
}

# Gráficos de componente + residuo: ¿es lineal el efecto de cada variable?
car::crPlots(mco, terms = ~ log_GrLivArea + HouseAge + Bsmt_100 + OverallQual,
             layout = c(2, 2), main = "Componente + residuo: ¿efecto lineal?",
             col = adjustcolor("#2C7BB6", 0.3), col.lines = c("#D7191C", "#1A9641"))

# --- M.3.4 Coeficientes con errores estándar robustos ---
ct_rob <- lmtest::coeftest(mco, vcov. = sandwich::vcovHC(mco, type = "HC3"))
ci_rob <- lmtest::coefci(mco, vcov. = sandwich::vcovHC(mco, type = "HC3"))

coef_df <- tibble(
  Termino  = rownames(ct_rob),
  b        = ct_rob[, 1],
  EE_rob   = ct_rob[, 2],
  p_valor  = ct_rob[, 4],
  Efecto_pct = 100 * (exp(b) - 1),
  LI_pct   = 100 * (exp(ci_rob[, 1]) - 1),
  LS_pct   = 100 * (exp(ci_rob[, 2]) - 1)
) %>% filter(Termino != "(Intercept)")

cat(sprintf("\nR² = %.3f | R² ajustado = %.3f | Error típico residual = %.3f (en log)\n",
            summary(mco)$r.squared, summary(mco)$adj.r.squared, summary(mco)$sigma))
cat("\nCoeficientes (variables no de barrio) con EE robustos HC3.\n")
cat("Efecto_pct = cambio % del precio por +1 unidad de la variable (manteniendo el resto fijo).\n")
cat("Para log_GrLivArea y log_LotArea, b es una elasticidad: +1 % de superficie -> +b % de precio.\n")
print(coef_df %>% filter(!str_detect(Termino, "^Neighborhood")) %>%
        mutate(across(c(b, EE_rob), ~ round(.x, 4)), p_valor = signif(p_valor, 3),
               across(ends_with("pct"), ~ round(.x, 1))), n = Inf)

# Gráfico de efectos (forest plot) — variables continuas y ordinales
efectos_plot <- coef_df %>%
  filter(!str_detect(Termino, "^(Neighborhood|MSZoning|SaleCondition|CentralAir)"),
         !str_detect(Termino, "^log_")) %>%
  mutate(Etiqueta = recode(Termino,
                           OverallQual = "Calidad general (+1 punto)",
                           Bsmt_100    = "Sótano (+100 sq ft)",
                           GarageCars  = "Garaje (+1 plaza)",
                           TotalBaths  = "Baños (+1)",
                           HouseAge    = "Antigüedad (+1 año)",
                           RemodAge    = "Años desde reforma (+1)",
                           Fireplaces  = "Chimeneas (+1)",
                           KitchenQual = "Calidad cocina (+1 nivel)",
                           OverallCond = "Estado general (+1 punto)"))

p_efectos <- ggplot(efectos_plot, aes(x = Efecto_pct, y = reorder(Etiqueta, Efecto_pct))) +
  geom_vline(xintercept = 0, color = "grey40") +
  geom_errorbarh(aes(xmin = LI_pct, xmax = LS_pct), height = 0.25, color = "#2C7BB6") +
  geom_point(size = 3, color = "#D7191C") +
  labs(title    = "Efecto de cada variable sobre el precio (modelo lineal)",
       subtitle = str_wrap("Cambio % del precio por +1 unidad, manteniendo el resto constante. IC 95 % con EE robustos (HC3)", 80),
       x = "Efecto sobre el precio (%)", y = NULL) + theme_hp
print(p_efectos)
guardar_fig(p_efectos, "10_efectos_mco")

elasticidades <- coef_df %>% filter(str_detect(Termino, "^log_"))
cat("\nElasticidades:\n")
for (i in seq_len(nrow(elasticidades))) {
  cat(sprintf("  %s: +1 %% de superficie -> %+.2f %% de precio (IC 95 %%: %.2f a %.2f)\n",
              elasticidades$Termino[i], elasticidades$b[i],
              ci_rob[elasticidades$Termino[i], 1], ci_rob[elasticidades$Termino[i], 2]))
}

# Efecto del barrio (respecto al barrio de referencia)
ref_barrio <- levels(train$Neighborhood)[1]
efecto_barrio <- coef_df %>%
  filter(str_detect(Termino, "^Neighborhood")) %>%
  mutate(Barrio = str_remove(Termino, "^Neighborhood"))

p_barrio <- ggplot(efecto_barrio, aes(x = Efecto_pct, y = reorder(Barrio, Efecto_pct))) +
  geom_vline(xintercept = 0, color = "grey40") +
  geom_errorbarh(aes(xmin = LI_pct, xmax = LS_pct), height = 0.25, color = "grey50") +
  geom_point(aes(color = Efecto_pct > 0), size = 2.5) +
  scale_color_manual(values = c(`TRUE` = "#2C7BB6", `FALSE` = "#D7191C"), guide = "none") +
  labs(title    = "Prima de ubicación: efecto del barrio a igualdad de características",
       subtitle = str_wrap(sprintf(paste0("Diferencia %% respecto a %s (referencia), controlando tamaño, calidad, ",
                                 "edad, etc. IC 95 %% robustos"), ref_barrio), 80),
       x = "Diferencia de precio (%)", y = NULL) + theme_hp
print(p_barrio)
guardar_fig(p_barrio, "11_prima_barrio", alto = 7)
cat("Lectura: a diferencia del EDA (precio medio por barrio), aquí el efecto del barrio\n")
cat("es NETO: ya descuenta que en unos barrios las casas son más grandes o de más calidad.\n")


# ==============================================================
# DEFINICIÓN DE LOS MODELOS PARA LA VALIDACIÓN CRUZADA
# ==============================================================
# Cada modelo se define con dos funciones:
#   ajustar(d, X)       -> ajusta el modelo con los datos de entrenamiento
#   predecir(m, d, X)   -> predice log(SalePrice) para datos nuevos
# donde d es el data.frame y X la matriz de diseño de esas viviendas.
# Cualquier ajuste interno (penalización, nº de componentes, factores...)
# se hace dentro de ajustar(), solo con los datos que recibe.
modelos <- list()

modelos[["Media (referencia)"]] <- list(
  ajustar  = function(d, X) mean(d$y),
  predecir = function(m, d, X) rep(m, nrow(d))
)

modelos[["MCO (variables del EDA)"]] <- list(
  ajustar  = function(d, X) lm(formula_mco, data = d),
  predecir = function(m, d, X) suppressWarnings(predict(m, newdata = d))
)


# ==============================================================
# M.4 REGRESIÓN PENALIZADA: RIDGE, LASSO Y ELASTIC NET
# ==============================================================
cat("\n", strrep("=", 65), "\n")
cat("M.4 — REGRESIÓN PENALIZADA (Ridge, Lasso, Elastic Net)\n")
cat(strrep("=", 65), "\n")

# Idea: usar TODOS los predictores (más de 200 columnas) y controlar el
# sobreajuste penalizando el tamaño de los coeficientes:
#   · Ridge (alpha = 0): penalización L2. Encoge todos los coeficientes,
#     ninguno a cero. Muy bueno con predictores correlacionados.
#   · Lasso (alpha = 1): penalización L1. Lleva coeficientes exactamente a
#     cero, es decir, SELECCIONA variables.
#   · Elastic Net (alpha = 0,5): mezcla de ambas.
# La intensidad de la penalización (lambda) se elige por validación
# cruzada. glmnet estandariza internamente las variables.
ajustar_glmnet <- function(alpha) {
  function(d, X) {
    cols <- columnas_con_varianza(X)
    cv   <- cv.glmnet(X[, cols], d$y, alpha = alpha, nfolds = 5)
    list(cv = cv, cols = cols)
  }
}
predecir_glmnet <- function(m, d, X) {
  as.numeric(predict(m$cv, newx = X[, m$cols, drop = FALSE], s = "lambda.min"))
}

modelos[["Ridge"]]             <- list(ajustar = ajustar_glmnet(0),   predecir = predecir_glmnet)
modelos[["Lasso"]]             <- list(ajustar = ajustar_glmnet(1),   predecir = predecir_glmnet)
modelos[["Elastic Net (0,5)"]] <- list(ajustar = ajustar_glmnet(0.5), predecir = predecir_glmnet)

# Ajuste ilustrativo del Lasso en todo el entrenamiento (para interpretar)
cv_lasso <- cv.glmnet(X_train, train$y, alpha = 1, foldid = fold_id)

par(mfrow = c(1, 2))
plot(cv_lasso, main = "")
title("Lasso: error de VC según lambda", line = 2.5, cex.main = 0.95)
plot(cv_lasso$glmnet.fit, xvar = "lambda", label = FALSE)
abline(v = log(c(cv_lasso$lambda.min, cv_lasso$lambda.1se)), lty = 2, col = c("#D7191C", "#1A9641"))
title("Lasso: trayectoria de los coeficientes", line = 2.5, cex.main = 0.95)
par(mfrow = c(1, 1))

coef_lasso <- coef(cv_lasso, s = "lambda.min")
coef_lasso_df <- tibble(Variable = rownames(coef_lasso), Coef = as.numeric(coef_lasso)) %>%
  filter(Variable != "(Intercept)", Coef != 0)
n_sel_min <- nrow(coef_lasso_df)
n_sel_1se <- sum(coef(cv_lasso, s = "lambda.1se")[-1] != 0)

cat(sprintf("Lasso con lambda.min: %d de %d variables con coeficiente distinto de 0\n",
            n_sel_min, ncol(X_train)))
cat(sprintf("Lasso con lambda.1se: %d variables (modelo más simple con error a menos de 1 EE del mínimo)\n",
            n_sel_1se))
cat("Lectura del gráfico: a la izquierda (lambda pequeño) casi todas las variables entran;\n")
cat("al aumentar lambda se van anulando. La línea roja marca el lambda de menor error.\n")

# Los coeficientes del Lasso están en las unidades originales de cada
# variable; para compararlos entre sí se multiplican por la desviación
# típica de la variable (efecto de +1 desviación típica).
sd_X <- apply(X_train, 2, sd)
p_lasso_coef <- coef_lasso_df %>%
  mutate(Coef_std = Coef * sd_X[Variable]) %>%
  slice_max(abs(Coef_std), n = 20) %>%
  ggplot(aes(x = Coef_std, y = reorder(Variable, abs(Coef_std)), fill = Coef_std > 0)) +
  geom_col(alpha = 0.85) +
  scale_fill_manual(values = c(`TRUE` = "#2C7BB6", `FALSE` = "#D7191C"), guide = "none") +
  labs(title    = "Lasso: las 20 variables con más peso",
       subtitle = str_wrap("Coeficiente × desviación típica: efecto en log(precio) de +1 desviación típica", 80),
       x = "Coeficiente estandarizado", y = NULL) + theme_hp
print(p_lasso_coef)


# ==============================================================
# M.5 REDUCCIÓN DE DIMENSIÓN: PCR Y PLS
# ==============================================================
cat("\n", strrep("=", 65), "\n")
cat("M.5 — REGRESIÓN SOBRE COMPONENTES: PCR y PLS\n")
cat(strrep("=", 65), "\n")

# Otra forma de manejar muchos predictores correlacionados: resumirlos en
# pocas componentes y hacer la regresión sobre ellas.
#   · PCR: componentes principales de X (las de mayor varianza de los
#     PREDICTORES). No mira el precio al construirlas: nada garantiza que
#     las primeras sean las más útiles para predecirlo.
#   · PLS (mínimos cuadrados parciales): construye las componentes buscando
#     máxima covarianza con el PRECIO. Suele necesitar muchas menos.
# Nº de componentes: el menor cuyo error de VC está a menos de 1 desviación
# típica del mínimo (regla "onesigma"), para no sobreajustar.
# Estandarización: se hace FUERA de pls, con la media y la desviación típica
# de los datos de ajuste. Si se deja a pls (scale = TRUE), cada subdivisión
# interna de su VC reestandariza y una indicadora rara (p. ej. un barrio con
# pocas ventas) puede quedar sin ningún 1 -> desviación típica 0 -> error.
# Solo se usan las indicadoras con al menos 10 casos (las demás aportan una
# varianza mínima y son inestables entre particiones).
ajustar_pls <- function(funcion) {
  function(d, X) {
    cols <- colnames(X)[apply(X, 2, function(x) var(x) > 0 &&
                                (length(unique(x)) > 2 || min(table(x)) >= 10))]
    med  <- colMeans(X[, cols]); des <- apply(X[, cols], 2, sd)
    df   <- data.frame(y = d$y, X = I(scale(X[, cols], med, des)))
    m    <- funcion(y ~ X, data = df, ncomp = min(60, length(cols)), scale = FALSE,
                    validation = "CV", segments = 5)
    nc   <- max(1, selectNcomp(m, method = "onesigma"))
    list(m = m, cols = cols, med = med, des = des, nc = nc)
  }
}
predecir_pls <- function(m, d, X) {
  Xn <- scale(X[, m$cols, drop = FALSE], m$med, m$des)
  as.numeric(predict(m$m, newdata = data.frame(X = I(Xn)), ncomp = m$nc))
}

modelos[["PCR"]] <- list(ajustar = ajustar_pls(pls::pcr),  predecir = predecir_pls)
modelos[["PLS"]] <- list(ajustar = ajustar_pls(pls::plsr), predecir = predecir_pls)

# Ajuste ilustrativo en todo el entrenamiento: error según nº de componentes
pcr_ilus <- ajustar_pls(pls::pcr)(train, X_train)
pls_ilus <- ajustar_pls(pls::plsr)(train, X_train)

curva_comp <- bind_rows(
  tibble(Metodo = "PCR", Componentes = 0:pcr_ilus$m$ncomp,
         RMSE = as.numeric(RMSEP(pcr_ilus$m, estimate = "CV")$val)),
  tibble(Metodo = "PLS", Componentes = 0:pls_ilus$m$ncomp,
         RMSE = as.numeric(RMSEP(pls_ilus$m, estimate = "CV")$val))
)
elegidos <- tibble(Metodo = c("PCR", "PLS"), Componentes = c(pcr_ilus$nc, pls_ilus$nc)) %>%
  left_join(curva_comp, by = c("Metodo", "Componentes"))

p_pcr_pls <- ggplot(curva_comp, aes(Componentes, RMSE, color = Metodo)) +
  geom_line(linewidth = 1) +
  geom_point(data = elegidos, size = 4) +
  scale_color_manual(values = c("PCR" = "#2C7BB6", "PLS" = "#D7191C")) +
  coord_cartesian(ylim = c(0.1, 0.25)) +
  labs(title    = "PCR vs PLS: error de validación cruzada según el nº de componentes",
       subtitle = str_wrap(sprintf(paste0("Puntos: nº elegido (regla de 1 desv. típica). PCR = %d componentes, PLS = %d. ",
                                 "PLS llega antes al mínimo porque usa el precio al construirlas"),
                          pcr_ilus$nc, pls_ilus$nc), 80),
       x = "Número de componentes", y = "RMSE de VC (log)", color = NULL) +
  theme_hp + theme(legend.position = "bottom")
print(p_pcr_pls)


# ==============================================================
# M.6 ANÁLISIS FACTORIAL + REGRESIÓN SOBRE LOS FACTORES
# ==============================================================
cat("\n", strrep("=", 65), "\n")
cat("M.6 — ANÁLISIS FACTORIAL EXPLORATORIO Y REGRESIÓN SOBRE FACTORES\n")
cat(strrep("=", 65), "\n")

# Idea: muchas variables numéricas miden en realidad unas pocas dimensiones
# latentes (tamaño, calidad, antigüedad...). El análisis factorial las
# identifica; después se usa cada factor como predictor. El resultado es un
# modelo con pocos coeficientes y fácil de explicar.
#
# Diferencia con el PCA: el PCA resume TODA la varianza; el análisis
# factorial modela solo la varianza COMÚN entre variables (separa la parte
# específica de cada una) y busca factores interpretables (rotación).
#
# Decisiones:
#   · Correlaciones: las variables son asimétricas y con muchos ceros, así
#     que se pasan a "puntuaciones normales" basadas en rangos (cada valor
#     se sustituye por el cuantil normal de su rango). Es la versión
#     "Spearman" del análisis factorial y permite calcular las
#     puntuaciones de viviendas nuevas de forma coherente.
#   · Extracción por mínimos residuos (minres), que no supone normalidad.
#   · Rotación oblicua (oblimin): permite que los factores estén
#     correlacionados (las casas grandes suelen ser también de más calidad).
vars_fa <- c("log_GrLivArea", "TotalBsmtSF", "FlrSF_2nd", "GarageArea", "GarageCars",
             "TotRmsAbvGrd", "BedroomAbvGr", "FullBath", "HalfBath", "Fireplaces",
             "OverallQual", "ExterQual", "KitchenQual", "BsmtQual", "HeatingQC",
             "FireplaceQu", "HouseAge", "RemodAge", "log_LotArea", "log_LotFrontage",
             "MasVnrArea", "WoodDeckSF", "OpenPorchSF", "OverallCond")

# Transformación a puntuaciones normales aprendida en los datos de ajuste
ajustar_normal_scores <- function(df) {
  lapply(df, function(x) {
    n <- length(x)
    u <- sort(unique(x))
    p <- (findInterval(u, sort(x), left.open = TRUE) +
            (tabulate(match(x, u), nbins = length(u)) + 1) / 2) / (n + 1)
    approxfun(u, qnorm(p), rule = 2)   # fuera del rango observado: valor extremo
  })
}
aplicar_normal_scores <- function(trans, df) {
  as.data.frame(mapply(function(f, x) f(x), trans, df[names(trans)]))
}

# --- M.6.1 Idoneidad de los datos para el análisis factorial ---
ns_train <- ajustar_normal_scores(train[vars_fa])
Z_train  <- aplicar_normal_scores(ns_train, train)
R_train  <- cor(Z_train)

kmo      <- psych::KMO(R_train)
bartlett <- psych::cortest.bartlett(R_train, n = nrow(train))

cat(sprintf("KMO global = %.2f (> 0,8 'meritorio'; < 0,5 inaceptable)\n", kmo$MSA))
cat(sprintf("Test de esfericidad de Bartlett: X² = %.0f, gl = %d, %s\n",
            bartlett$chisq, bartlett$df, fmt_p(bartlett$p.value)))
cat("Lectura: Bartlett rechaza que las variables estén incorreladas y el KMO indica que\n")
cat("comparten suficiente varianza común: tiene sentido buscar factores.\n")

# Variables con MSA individual < 0,5 no comparten varianza con las demás
p_kmo <- tibble(Variable = names(kmo$MSAi), MSA = kmo$MSAi) %>%
  ggplot(aes(x = MSA, y = reorder(Variable, MSA), fill = MSA >= 0.5)) +
  geom_col(alpha = 0.85) +
  geom_vline(xintercept = c(0.5, 0.8), linetype = "dashed", color = c("#D7191C", "grey40")) +
  scale_fill_manual(values = c(`TRUE` = "#2C7BB6", `FALSE` = "#D7191C"), guide = "none") +
  labs(title    = "Adecuación muestral de cada variable (MSA de Kaiser-Meyer-Olkin)",
       subtitle = str_wrap(sprintf("KMO global = %.2f. Rojo: MSA < 0,5 (se excluyen del análisis factorial)", kmo$MSA), 80),
       x = "MSA", y = NULL) + theme_hp
print(p_kmo)

vars_fa <- names(kmo$MSAi)[kmo$MSAi >= 0.5]
cat(sprintf("Variables retenidas para el análisis factorial: %d\n", length(vars_fa)))

# --- M.6.2 Número de factores: análisis paralelo ---
# Se retienen los factores cuyo autovalor supera al obtenido con datos
# aleatorios del mismo tamaño (más fiable que la regla de Kaiser).
ns_train <- ajustar_normal_scores(train[vars_fa])
Z_train  <- aplicar_normal_scores(ns_train, train)
# Criterio: percentil 95 de los autovalores simulados (más exigente que la
# media) y 100 simulaciones con semilla fija para que el resultado sea estable.
set.seed(2026)
pa <- psych::fa.parallel(Z_train, fm = "minres", fa = "fa", n.iter = 100, quant = 0.95,
                         main = "Análisis paralelo: nº de factores a retener", plot = TRUE)
n_factores <- pa$nfact
cat(sprintf("Análisis paralelo: se retienen %d factores\n", n_factores))
cat(sprintf(paste0("  Último factor retenido: autovalor observado %.3f frente a %.3f simulado; ",
                   "siguiente: %.3f frente a %.3f.\n"),
            pa$fa.values[n_factores], pa$fa.sim[n_factores],
            pa$fa.values[n_factores + 1], pa$fa.sim[n_factores + 1]))
cat("  Si el margen del último factor es pequeño, la decisión es frontera: se mantiene\n")
cat("  solo si el factor es interpretable (ver cargas).\n")

# --- M.6.3 Extracción, rotación e interpretación ---
fa_train <- psych::fa(Z_train, nfactors = n_factores, fm = "minres", rotate = "oblimin")

cargas <- unclass(fa_train$loadings)
colnames(cargas) <- paste0("F", seq_len(ncol(cargas)))

cat("\nCargas factoriales (matriz de patrones, |carga| < 0,30 ocultas):\n")
print(round(ifelse(abs(cargas) < 0.30, NA, cargas), 2))
cat(sprintf("\nVarianza común explicada por los %d factores: %.1f %%\n",
            n_factores, 100 * sum(fa_train$Vaccounted["Proportion Var", ])))
cat("\nCorrelación entre factores (rotación oblicua):\n")
phi <- fa_train$Phi
dimnames(phi) <- list(colnames(cargas), colnames(cargas))   # MR1, MR2... -> F1, F2...
print(round(phi, 2))

# Variables que definen cada factor: |carga| >= 0,30, ordenadas, con signo.
# Signo (-): la variable va en sentido contrario al factor.
definicion_factor <- apply(cargas, 2, function(l) {
  l <- l[abs(l) >= 0.30]
  l <- l[order(-abs(l))]
  paste0(names(l), " (", ifelse(l > 0, "+", "-"), ")", collapse = ", ")
})
# Etiqueta corta para los gráficos: las 2 variables con más carga
nombre_factor <- apply(cargas, 2, function(l) {
  paste(names(sort(abs(l), decreasing = TRUE))[1:2], collapse = " + ")
})
cat("\nVariables que definen cada factor (|carga| >= 0,30):\n")
for (f in names(definicion_factor)) cat(sprintf("  %s: %s\n", f, definicion_factor[f]))
# Interpretación de la solución obtenida (datos de Kaggle, semilla 2026: 6 factores).
# Si cambian los datos o el nº de factores, hay que revisarla a la vista de las cargas.
if (n_factores == 6) {
  nombre_factor <- c(F1 = "Calidad y modernidad", F2 = "Tamaño habitable", F3 = "Garaje",
                     F4 = "Chimeneas", F5 = "Dos plantas (vs. sótano)", F6 = "Parcela")
  cat("\nInterpretación:\n")
  cat("  F1 calidad y modernidad: buenos acabados y casa nueva o reformada hace poco\n")
  cat("     (la antigüedad y los años desde la reforma cargan en negativo).\n")
  cat("  F2 tamaño habitable: superficie, habitaciones y dormitorios.\n")
  cat("  F3 garaje: plazas y superficie.\n")
  cat("  F4 chimeneas: número y calidad.\n")
  cat("  F5 diseño en dos plantas: segunda planta y medios baños, frente a un sótano grande\n")
  cat("     (las casas de una planta compensan con más sótano).\n")
  cat("  F6 parcela: superficie y fachada del terreno.\n")
}

p_cargas <- as.data.frame(cargas) %>%
  rownames_to_column("Variable") %>%
  pivot_longer(-Variable, names_to = "Factor", values_to = "Carga") %>%
  ggplot(aes(x = Factor, y = Variable, fill = Carga)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(abs(Carga) >= 0.30, sprintf("%.2f", Carga), "")), size = 3) +
  scale_fill_gradient2(low = "#D7191C", mid = "white", high = "#2C7BB6", midpoint = 0,
                       limits = c(-1, 1)) +
  labs(title    = "Análisis factorial: cargas de cada variable en cada factor",
       subtitle = str_wrap("Rotación oblimin. Solo se rotulan las cargas con |carga| >= 0,30", 80),
       x = NULL, y = NULL) + theme_hp
print(p_cargas)
guardar_fig(p_cargas, "12_factorial_cargas", ancho = 8, alto = 7)

cat("\nComunalidades (proporción de la varianza de cada variable explicada por los factores):\n")
print(sort(round(fa_train$communality, 2)))

# --- M.6.4 Regresión sobre los factores ---
# Puntuaciones factoriales por el método de regresión (Thurstone). Los
# pesos se aprenden con los datos de ajuste y se aplican a las viviendas
# nuevas. Se añade el barrio, que no es numérico y no entra en los factores.
ajustar_fa_reg <- function(d, X) {
  ns  <- ajustar_normal_scores(d[vars_fa])
  Z   <- aplicar_normal_scores(ns, d)
  med <- colMeans(Z); des <- apply(Z, 2, sd)
  fa  <- psych::fa(Z, nfactors = n_factores, fm = "minres", rotate = "oblimin")
  W   <- fa$weights
  sc  <- as.data.frame(scale(Z, med, des) %*% W)
  colnames(sc) <- paste0("F", seq_len(ncol(sc)))
  m   <- lm(d$y ~ ., data = cbind(sc, Neighborhood = d$Neighborhood))
  list(ns = ns, med = med, des = des, W = W, m = m)
}
predecir_fa_reg <- function(m, d, X) {
  Z  <- aplicar_normal_scores(m$ns, d)
  sc <- as.data.frame(scale(Z, m$med, m$des) %*% m$W)
  colnames(sc) <- paste0("F", seq_len(ncol(sc)))
  suppressWarnings(as.numeric(predict(m$m, newdata = cbind(sc, Neighborhood = d$Neighborhood))))
}
modelos[["Factorial + barrio"]] <- list(ajustar = ajustar_fa_reg, predecir = predecir_fa_reg)

fa_reg_ilus <- ajustar_fa_reg(train, X_train)
# EE robustos HC3, como en MCO (misma heterocedasticidad)
coef_fa <- lmtest::coeftest(fa_reg_ilus$m, vcov. = sandwich::vcovHC(fa_reg_ilus$m, type = "HC3"))
coef_fa <- coef_fa[str_detect(rownames(coef_fa), "^F\\d"), , drop = FALSE]

cat(sprintf("\nRegresión sobre %d factores + barrio: R² = %.3f (MCO con 15 variables: R² = %.3f)\n",
            n_factores, summary(fa_reg_ilus$m)$r.squared, summary(mco)$r.squared))

p_fa_coef <- tibble(Factor = rownames(coef_fa), b = coef_fa[, 1], ee = coef_fa[, 2]) %>%
  mutate(Etiqueta = paste0(Factor, ": ", nombre_factor[Factor]),
         Efecto   = 100 * (exp(b) - 1),
         LI = 100 * (exp(b - 1.96 * ee) - 1), LS = 100 * (exp(b + 1.96 * ee) - 1)) %>%
  ggplot(aes(x = Efecto, y = reorder(Etiqueta, Efecto))) +
  geom_vline(xintercept = 0, color = "grey40") +
  geom_errorbarh(aes(xmin = LI, xmax = LS), height = 0.2, color = "#2C7BB6") +
  geom_point(size = 3, color = "#D7191C") +
  labs(title    = "Regresión sobre factores: efecto de cada factor",
       subtitle = str_wrap("Cambio % del precio (a igualdad de barrio y del resto de factores). IC 95 % con EE robustos HC3", 80),
       x = "Efecto sobre el precio (%)", y = NULL) + theme_hp
print(p_fa_coef)
guardar_fig(p_fa_coef, "12b_factorial_efectos")


# ==============================================================
# M.7 MODELO ADITIVO GENERALIZADO (GAM): EFECTOS NO LINEALES
# ==============================================================
cat("\n", strrep("=", 65), "\n")
cat("M.7 — MODELO ADITIVO GENERALIZADO (GAM)\n")
cat(strrep("=", 65), "\n")

# Mismas variables que el MCO, pero las numéricas principales entran como
# funciones suaves s(·) estimadas a partir de los datos, en vez de rectas.
# La suavidad se elige por REML (penaliza curvas demasiado onduladas).
# Así se comprueba si las no linealidades que detectó el test RESET
# mejoran la predicción.
formula_gam <- y ~ s(OverallQual, k = 6) + s(log_GrLivArea) + s(Bsmt_100) + s(HouseAge) +
  s(RemodAge) + s(log_LotArea) + GarageCars + TotalBaths + Fireplaces + KitchenQual +
  OverallCond + CentralAir + MSZoning + SaleCondition + Neighborhood

modelos[["GAM"]] <- list(
  ajustar  = function(d, X) mgcv::gam(formula_gam, data = d, method = "REML"),
  predecir = function(m, d, X) as.numeric(predict(m, newdata = d))
)

gam_ilus <- mgcv::gam(formula_gam, data = train, method = "REML")
tabla_suaves <- summary(gam_ilus)$s.table
cat("\nTérminos suaves (edf = grados de libertad efectivos; edf ≈ 1 significa efecto lineal):\n")
print(round(tabla_suaves, 3))
cat(sprintf("R² ajustado del GAM = %.3f (MCO: %.3f)\n",
            summary(gam_ilus)$r.sq, summary(mco)$adj.r.squared))

dibujar_gam <- function() {
  etiquetas <- c("Calidad general (1-10)", "log(superficie habitable)", "Sótano (cientos de sq ft)",
                 "Antigüedad (años)", "Años desde la reforma", "log(superficie de parcela)")
  op <- par(mfrow = c(2, 3), mar = c(4.2, 4.2, 1.5, 1), oma = c(0, 0, 2.5, 0))
  for (i in seq_along(etiquetas)) {
    plot(gam_ilus, select = i, shade = TRUE, shade.col = "#BDD7E7", seWithMean = TRUE,
         xlab = etiquetas[i], ylab = "Efecto en log(precio)")
    abline(h = 0, lty = 3, col = "grey50")
  }
  title("GAM: efecto parcial de cada variable sobre log(precio) (banda = IC 95 %)",
        outer = TRUE, line = 0.8)
  par(op)
}
dibujar_gam()
if (GUARDAR_FIGURAS) {
  dir.create(dir_figuras, showWarnings = FALSE)
  png(file.path(dir_figuras, "13_gam_no_linealidad.png"), width = 1650, height = 1000, res = 150)
  dibujar_gam()
  dev.off()
}
cat("Lectura: cada panel muestra cómo cambia log(precio) con la variable, a igualdad del\n")
cat("resto (banda = IC 95 %). Recta = efecto lineal; curva = efecto no lineal.\n")
edf    <- tabla_suaves[, "edf"]
p_suav <- tabla_suaves[, "p-value"]
nombres_s <- gsub("^s\\((.*)\\)$", "\\1", rownames(tabla_suaves))
cat(sprintf("  · Prácticamente lineales (edf < 1,5): %s\n",
            paste(nombres_s[edf < 1.5 & p_suav < 0.05], collapse = ", ")))
cat(sprintf("  · No lineales (edf >= 1,5): %s\n",
            paste(nombres_s[edf >= 1.5 & p_suav < 0.05], collapse = ", ")))
if (any(p_suav >= 0.05)) {
  cat(sprintf("  · Sin efecto significativo (p >= 0,05) una vez controlado el resto: %s\n",
              paste(nombres_s[p_suav >= 0.05], collapse = ", ")))
}
cat("Las curvas convexas en calidad y superficie indican que cada punto de calidad o cada\n")
cat("pie cuadrado extra vale proporcionalmente más en la gama alta: es la no linealidad que\n")
cat("detectó el test RESET.\n")


# ==============================================================
# M.8 RANDOM FOREST Y GRADIENT BOOSTING
# ==============================================================
cat("\n", strrep("=", 65), "\n")
cat("M.8 — MÉTODOS DE ÁRBOLES: RANDOM FOREST Y GRADIENT BOOSTING\n")
cat(strrep("=", 65), "\n")

# Modelos no paramétricos que captan automáticamente no linealidades e
# interacciones. A cambio, son "cajas negras" (se interpretan con la
# importancia de las variables) y no permiten inferencia clásica.
# Los hiperparámetros se ajustan UNA vez con el entrenamiento y se dejan
# fijos en la validación cruzada (ligero optimismo, ver M.9).
predictores_df <- function(d) d %>% dplyr::select(-any_of(c("Bsmt_100")))

# --- Random Forest: mtry (nº de variables candidatas en cada corte) por error OOB ---
p_pred <- ncol(predictores_df(train)) - 1
grid_mtry <- unique(round(c(sqrt(p_pred), p_pred / 5, p_pred / 3, p_pred / 2)))
oob <- sapply(grid_mtry, function(m) {
  ranger::ranger(y ~ ., data = predictores_df(train), num.trees = 500, mtry = m,
                 min.node.size = 5, respect.unordered.factors = "order",
                 seed = 2026)$prediction.error
})
mtry_opt <- grid_mtry[which.min(oob)]
cat(sprintf("Random Forest: mtry elegido = %d (RMSE OOB = %.4f)\n", mtry_opt, sqrt(min(oob))))

p_mtry <- tibble(mtry = grid_mtry, RMSE_OOB = sqrt(oob)) %>%
  ggplot(aes(mtry, RMSE_OOB)) +
  geom_line(color = "#2C7BB6") + geom_point(size = 3, color = "#2C7BB6") +
  geom_point(data = ~ slice_min(.x, RMSE_OOB), color = "#D7191C", size = 4) +
  labs(title = "Random Forest: elección de mtry por error fuera de la bolsa (OOB)",
       subtitle = str_wrap("Cada árbol se evalúa con las viviendas que no usó: estimación del error sin datos extra", 80),
       x = "mtry (variables candidatas por corte)", y = "RMSE OOB (log)") + theme_hp

modelos[["Random Forest"]] <- list(
  ajustar  = function(d, X) ranger::ranger(y ~ ., data = predictores_df(d), num.trees = 500,
                                           mtry = mtry_opt, min.node.size = 5,
                                           respect.unordered.factors = "order", seed = 2026),
  predecir = function(m, d, X) predict(m, data = predictores_df(d))$predictions
)

rf_ilus <- ranger::ranger(y ~ ., data = predictores_df(train), num.trees = 500, mtry = mtry_opt,
                          min.node.size = 5, respect.unordered.factors = "order",
                          importance = "permutation", seed = 2026)

p_rf_imp <- tibble(Variable = names(rf_ilus$variable.importance),
                   Importancia = rf_ilus$variable.importance) %>%
  slice_max(Importancia, n = 15) %>%
  ggplot(aes(Importancia, reorder(Variable, Importancia))) +
  geom_col(fill = "#1A9641", alpha = 0.85) +
  labs(title    = "Random Forest: importancia por permutación (top 15)",
       subtitle = str_wrap("Aumento del error cuando se desordena la variable (cuánto la necesita el modelo)", 80),
       x = "Aumento del error cuadrático medio", y = NULL) + theme_hp
print(p_mtry)
print(p_rf_imp)

# --- Gradient Boosting: nº de árboles por validación cruzada interna ---
# Árboles pequeños (profundidad 4) añadidos secuencialmente, cada uno
# corrigiendo los errores de los anteriores. Tasa de aprendizaje pequeña
# (0,02) y submuestreo (80 %) para reducir el sobreajuste.
gbm_cv <- gbm::gbm(y ~ ., data = predictores_df(train), distribution = "gaussian",
                   n.trees = 4000, interaction.depth = 4, shrinkage = 0.02,
                   n.minobsinnode = 10, bag.fraction = 0.8, cv.folds = 5, verbose = FALSE)
n_arboles <- gbm::gbm.perf(gbm_cv, method = "cv", plot.it = FALSE)
cat(sprintf("Gradient Boosting: nº de árboles elegido por VC = %d\n", n_arboles))

p_gbm_curva <- tibble(Arboles = seq_along(gbm_cv$cv.error),
                      Entrenamiento = sqrt(gbm_cv$train.error),
                      `Validación cruzada` = sqrt(gbm_cv$cv.error)) %>%
  pivot_longer(-Arboles, names_to = "Error", values_to = "RMSE") %>%
  ggplot(aes(Arboles, RMSE, color = Error)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = n_arboles, linetype = "dashed") +
  scale_color_manual(values = c("Entrenamiento" = "grey50", "Validación cruzada" = "#D7191C")) +
  coord_cartesian(ylim = c(0, 0.3)) +
  labs(title    = "Gradient Boosting: error según el número de árboles",
       subtitle = str_wrap(sprintf(paste0("El error de entrenamiento sigue bajando (sobreajuste), el de VC se estabiliza: ",
                                 "se eligen %d árboles"), n_arboles), 80),
       x = "Número de árboles", y = "RMSE (log)", color = NULL) +
  theme_hp + theme(legend.position = "bottom")
print(p_gbm_curva)

modelos[["Gradient Boosting"]] <- list(
  ajustar  = function(d, X) gbm::gbm(y ~ ., data = predictores_df(d), distribution = "gaussian",
                                     n.trees = n_arboles, interaction.depth = 4, shrinkage = 0.02,
                                     n.minobsinnode = 10, bag.fraction = 0.8, verbose = FALSE),
  predecir = function(m, d, X) predict(m, newdata = predictores_df(d), n.trees = n_arboles)
)

gbm_ilus <- modelos[["Gradient Boosting"]]$ajustar(train, X_train)
p_gbm_imp <- summary(gbm_ilus, plotit = FALSE) %>%
  as_tibble() %>% slice_max(rel.inf, n = 15) %>%
  ggplot(aes(rel.inf, reorder(var, rel.inf))) +
  geom_col(fill = "#FDAE61", alpha = 0.9) +
  labs(title    = "Gradient Boosting: influencia relativa (top 15)",
       subtitle = str_wrap("% de la reducción total del error atribuible a cortes en cada variable", 80),
       x = "Influencia relativa (%)", y = NULL) + theme_hp
print(p_gbm_imp)
guardar_fig(p_gbm_imp, "15_importancia_gbm")


# ==============================================================
# M.9 COMPARACIÓN DE MODELOS POR VALIDACIÓN CRUZADA
# ==============================================================
cat("\n", strrep("=", 65), "\n")
cat("M.9 — COMPARACIÓN DE MODELOS (validación cruzada de 10 particiones)\n")
cat(strrep("=", 65), "\n")

# Cada modelo se ajusta 10 veces, cada vez sin una de las particiones, y
# se evalúa en la partición excluida. Las particiones son las mismas para
# todos los modelos, así que las diferencias entre modelos se comparan
# partición a partición (comparación pareada).
predicciones_cv <- list()
for (nombre in names(modelos)) {
  cat(sprintf("  Validando: %s\n", nombre))
  pred <- numeric(nrow(train))
  for (k in seq_len(K)) {
    en_k  <- fold_id == k
    ajuste <- modelos[[nombre]]$ajustar(train[!en_k, ], X_train[!en_k, ])
    pred[en_k] <- modelos[[nombre]]$predecir(ajuste, train[en_k, ], X_train[en_k, , drop = FALSE])
  }
  predicciones_cv[[nombre]] <- pred
}

# Modelo combinado: media de las predicciones de un modelo lineal penalizado
# y uno de árboles. Sus errores son poco correlacionados, así que al
# promediarlos suelen compensarse.
predicciones_cv[["Combinado (Lasso + GBM)"]] <-
  (predicciones_cv[["Lasso"]] + predicciones_cv[["Gradient Boosting"]]) / 2

res_cv <- purrr::map_dfr(names(predicciones_cv), function(nombre) {
  tibble(Modelo = nombre, Fold = seq_len(K),
         RMSE = sapply(seq_len(K), function(k)
           rmse(train$y[fold_id == k], predicciones_cv[[nombre]][fold_id == k])),
         R2   = sapply(seq_len(K), function(k)
           r2(train$y[fold_id == k], predicciones_cv[[nombre]][fold_id == k])))
})

resumen_cv <- res_cv %>%
  group_by(Modelo) %>%
  summarise(RMSE_medio = mean(RMSE), EE = sd(RMSE) / sqrt(K), R2_medio = mean(R2),
            .groups = "drop") %>%
  arrange(RMSE_medio)

mejor_cv <- resumen_cv$Modelo[1]

# Contraste pareado frente al mejor modelo, con la corrección de Nadeau y
# Bengio (2003): en validación cruzada los conjuntos de entrenamiento se
# solapan, las particiones NO son independientes y el t-test ordinario
# exagera la significación. La corrección infla la varianza por el factor
# (1/K + n_test/n_train).
nb_test <- function(d) {
  K_  <- length(d)
  var_c <- (1 / K_ + (1 / K_) / (1 - 1 / K_)) * var(d)
  t   <- mean(d) / sqrt(var_c)
  2 * pt(-abs(t), df = K_ - 1)
}
resumen_cv <- resumen_cv %>%
  mutate(p_vs_mejor = sapply(Modelo, function(m) {
    if (m == mejor_cv) return(NA_real_)
    d <- res_cv$RMSE[res_cv$Modelo == m] - res_cv$RMSE[res_cv$Modelo == mejor_cv]
    nb_test(d)
  }))

cat("\nResultados de la validación cruzada (RMSE sobre log(SalePrice)):\n")
cat("p_vs_mejor: contraste pareado corregido (Nadeau-Bengio) frente al mejor modelo.\n")
print(resumen_cv %>% mutate(across(c(RMSE_medio, EE, R2_medio), ~ round(.x, 4)),
                            p_vs_mejor = signif(p_vs_mejor, 3)), n = Inf)
cat(sprintf("\nMejor modelo en VC: %s\n", mejor_cv))
rmse_mejor <- resumen_cv$RMSE_medio[1]
cat(sprintf(paste0("Interpretación: un RMSE de %.3f en log equivale a errores típicos de\n",
                   "aproximadamente ±%.0f %% sobre el precio (exp(%.3f) - 1).\n"),
            rmse_mejor, 100 * (exp(rmse_mejor) - 1), rmse_mejor))
cat("Lectura de p_vs_mejor: p > 0,05 -> no hay evidencia de que ese modelo sea peor que el\n")
cat("mejor; con 10 particiones, diferencias pequeñas no son distinguibles del azar.\n")
cat("Nota: en Random Forest y GBM los hiperparámetros se eligieron con todo el\n")
cat("entrenamiento, lo que puede dar una VC ligeramente optimista; el test final (M.10)\n")
cat("no tiene ese sesgo.\n")

# Gráfico: RMSE de cada partición (gris) y media ± 1 EE (rojo)
grafico_cv <- function(modelos_incluidos, titulo) {
  niveles <- rev(resumen_cv$Modelo[resumen_cv$Modelo %in% modelos_incluidos])
  por_fold <- res_cv %>% filter(Modelo %in% modelos_incluidos) %>%
    mutate(Modelo = factor(Modelo, levels = niveles))
  medias <- resumen_cv %>% filter(Modelo %in% modelos_incluidos) %>%
    mutate(Modelo = factor(Modelo, levels = niveles),
           Significativo = ifelse(is.na(p_vs_mejor), "Mejor modelo",
                                  ifelse(p_vs_mejor < 0.05, "Peor que el mejor (p < 0,05)",
                                         "Sin diferencia significativa")))
  ggplot(por_fold, aes(x = RMSE, y = Modelo)) +
    geom_point(alpha = 0.4, color = "grey40", size = 1.5) +
    geom_errorbarh(data = medias, aes(y = Modelo, xmin = RMSE_medio - EE, xmax = RMSE_medio + EE,
                                      color = Significativo),
                   inherit.aes = FALSE, height = 0.3, linewidth = 1) +
    geom_point(data = medias, aes(x = RMSE_medio, color = Significativo), size = 3) +
    scale_color_manual(values = c("Mejor modelo" = "#1A9641",
                                  "Sin diferencia significativa" = "#2C7BB6",
                                  "Peor que el mejor (p < 0,05)" = "#D7191C")) +
    labs(title    = titulo,
         subtitle = str_wrap(paste0("Gris: RMSE en cada una de las 10 particiones. Color: media ± 1 error estándar y ",
                           "contraste de Nadeau-Bengio frente al mejor. De mejor (arriba) a peor"), 80),
         x = "RMSE (log SalePrice)", y = NULL, color = NULL) +
    theme_hp + theme(legend.position = "bottom")
}
print(grafico_cv(resumen_cv$Modelo, "Comparación de modelos: error de validación cruzada"))
# Sin el modelo de referencia, para ver las diferencias entre los buenos
p_cv_zoom <- grafico_cv(setdiff(resumen_cv$Modelo, "Media (referencia)"),
                        "Comparación de modelos (sin el modelo de referencia)")
print(p_cv_zoom)
guardar_fig(p_cv_zoom, "09_comparacion_modelos", alto = 6.5)


# ==============================================================
# M.10 EVALUACIÓN FINAL EN EL CONJUNTO DE TEST
# ==============================================================
cat("\n", strrep("=", 65), "\n")
cat("M.10 — EVALUACIÓN FINAL EN TEST (se usa por primera y única vez)\n")
cat(strrep("=", 65), "\n")

# Cada modelo se reajusta con TODO el entrenamiento y se evalúa en el test.
# Para pasar a dólares, exp(predicción) estima la MEDIANA del precio, no la
# media; se corrige con el factor de "smearing" de Duan (media de
# exp(residuos) del entrenamiento), que no supone normalidad.
pred_test <- list()
smearing  <- list()
for (nombre in names(modelos)) {
  ajuste <- modelos[[nombre]]$ajustar(train, X_train)
  pred_test[[nombre]] <- modelos[[nombre]]$predecir(ajuste, test, X_test)
  res_tr <- train$y - modelos[[nombre]]$predecir(ajuste, train, X_train)
  smearing[[nombre]] <- mean(exp(res_tr))
}
pred_test[["Combinado (Lasso + GBM)"]] <- (pred_test[["Lasso"]] + pred_test[["Gradient Boosting"]]) / 2
smearing[["Combinado (Lasso + GBM)"]]  <- (smearing[["Lasso"]] + smearing[["Gradient Boosting"]]) / 2

precio_test <- exp(test$y)
res_test <- purrr::map_dfr(names(pred_test), function(nombre) {
  p_dolares <- exp(pred_test[[nombre]]) * smearing[[nombre]]
  tibble(
    Modelo       = nombre,
    RMSE_log     = rmse(test$y, pred_test[[nombre]]),
    R2_log       = r2(test$y, pred_test[[nombre]]),
    MAE_dolares  = mean(abs(precio_test - p_dolares)),
    MAPE_pct     = 100 * mean(abs(precio_test - p_dolares) / precio_test)
  )
}) %>%
  left_join(resumen_cv %>% dplyr::select(Modelo, RMSE_VC = RMSE_medio), by = "Modelo") %>%
  arrange(RMSE_log)

cat("\nResultados en el conjunto de test:\n")
print(res_test %>% mutate(across(c(RMSE_log, R2_log, RMSE_VC), ~ round(.x, 4)),
                          MAE_dolares = dollar(round(MAE_dolares)),
                          MAPE_pct = round(MAPE_pct, 1)), n = Inf)
mejor_test <- res_test$Modelo[1]

# Intervalo de confianza bootstrap del RMSE de test del mejor modelo
B <- 2000
boot_rmse <- replicate(B, {
  i <- sample(length(test$y), replace = TRUE)
  rmse(test$y[i], pred_test[[mejor_test]][i])
})
ic_rmse <- quantile(boot_rmse, c(0.025, 0.975))
cat(sprintf("\nMejor modelo en test: %s | RMSE = %.4f (IC 95%% bootstrap: %.4f - %.4f)\n",
            mejor_test, res_test$RMSE_log[1], ic_rmse[1], ic_rmse[2]))
cat(sprintf("Error absoluto medio: %s (%.1f %% del precio)\n",
            dollar(round(res_test$MAE_dolares[1])), res_test$MAPE_pct[1]))
rmse_vc_mejor <- res_test$RMSE_VC[1]
if (rmse_vc_mejor >= ic_rmse[1] && rmse_vc_mejor <= ic_rmse[2]) {
  cat(sprintf(paste0("El RMSE de VC (%.3f) está dentro del IC del test: la diferencia entre VC y test\n",
                     "es compatible con el azar de qué viviendas cayeron en el test (solo %d).\n"),
              rmse_vc_mejor, nrow(test)))
} else {
  cat(sprintf(paste0("El RMSE de VC (%.3f) queda fuera del IC del test: la VC fue optimista\n",
                     "(posible sobreajuste en la selección de modelos).\n"), rmse_vc_mejor))
}
cat(sprintf("Correlación de Spearman entre el ranking de VC y el de test: %.2f\n",
            cor(res_test$RMSE_log, res_test$RMSE_VC, method = "spearman")))

# Predicho vs observado
df_test <- tibble(Observado = precio_test,
                  Predicho  = exp(pred_test[[mejor_test]]) * smearing[[mejor_test]]) %>%
  mutate(Error_pct = 100 * (Predicho - Observado) / Observado)

p_pred_obs <- ggplot(df_test, aes(Observado, Predicho)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey30") +
  geom_point(alpha = 0.5, color = "#2C7BB6") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, color = "#D7191C") +
  scale_x_continuous(labels = label_dollar()) + scale_y_continuous(labels = label_dollar()) +
  labs(title    = sprintf("Test: precio predicho vs real (%s)", mejor_test),
       subtitle = str_wrap(sprintf("RMSE (log) = %.3f [IC 95%%: %.3f - %.3f] | MAE = %s. Línea discontinua: predicción perfecta",
                          res_test$RMSE_log[1], ic_rmse[1], ic_rmse[2],
                          dollar(round(res_test$MAE_dolares[1]))), 80),
       x = "Precio real (USD)", y = "Precio predicho (USD)") + theme_hp

# ¿Dónde se equivoca más? Error % por tramo de precio
p_err_tramo <- df_test %>%
  mutate(Tramo = cut(Observado, quantile(Observado, 0:5 / 5), include.lowest = TRUE,
                     labels = c("Q1 (más baratas)", "Q2", "Q3", "Q4", "Q5 (más caras)"))) %>%
  ggplot(aes(Tramo, Error_pct)) +
  geom_hline(yintercept = 0, color = "grey40") +
  geom_boxplot(fill = "#74ADD1", alpha = 0.7, outlier.alpha = 0.5) +
  labs(title    = "Error de predicción según el tramo de precio",
       subtitle = str_wrap("Error % = (predicho - real) / real. Por encima de 0: el modelo sobrevalora", 80),
       x = "Quintil del precio real", y = "Error (%)") + theme_hp

print(p_pred_obs)
guardar_fig(p_pred_obs, "14_predicho_vs_real", ancho = 8, alto = 6.5)
print(p_err_tramo)

p_boot <- ggplot(tibble(RMSE = boot_rmse), aes(RMSE)) +
  geom_histogram(bins = 40, fill = "#2C7BB6", alpha = 0.8, color = "white") +
  geom_vline(xintercept = ic_rmse, linetype = "dashed", color = "#D7191C") +
  geom_vline(xintercept = res_test$RMSE_log[1], color = "black") +
  labs(title    = sprintf("Incertidumbre del error de test (%s): bootstrap", mejor_test),
       subtitle = str_wrap(sprintf(paste0("%d remuestreos del conjunto de test. Línea negra: RMSE observado; ",
                                 "discontinuas: IC 95 %%. Con solo %d viviendas de test, el error tiene incertidumbre"),
                          B, nrow(test)), 80),
       x = "RMSE (log)", y = "Frecuencia") + theme_hp
print(p_boot)


# ==============================================================
# CONCLUSIONES
# ==============================================================
cat("\n", strrep("=", 65), "\n")
cat("CONCLUSIONES\n")
cat(strrep("=", 65), "\n")
mco_test <- res_test %>% filter(Modelo == "MCO (variables del EDA)")
fa_test  <- res_test %>% filter(Modelo == "Factorial + barrio")
sin_dif  <- resumen_cv$Modelo[!is.na(resumen_cv$p_vs_mejor) & resumen_cv$p_vs_mejor >= 0.05]
cat(sprintf("1. Precisión: el mejor modelo en test (%s) predice el precio con un error\n", mejor_test))
cat(sprintf("   típico de ~%.0f %% (RMSE log = %.3f) y un error absoluto medio de %s.\n",
            100 * (exp(res_test$RMSE_log[1]) - 1), res_test$RMSE_log[1],
            dollar(round(res_test$MAE_dolares[1]))))
cat(sprintf("   En VC, el mejor fue %s; %s\n", mejor_cv,
            if (length(sin_dif) > 0) paste0("no se distingue estadísticamente de: ",
                                            paste(sin_dif, collapse = ", "), ".")
            else "todos los demás son significativamente peores."))
cat(sprintf("2. Los modelos penalizados ganan al MCO de 15 variables (RMSE test %.3f frente a %.3f):\n",
            res_test$RMSE_log[1], mco_test$RMSE_log))
cat("   aprovechan muchas más variables sin sobreajustar. El MCO sigue siendo el modelo\n")
cat("   para EXPLICAR: inferencia válida (EE robustos, IC) y efectos en % fáciles de leer.\n")
cat("3. Los determinantes principales coinciden en todos los enfoques (coeficientes del MCO,\n")
cat("   Lasso, factores, importancia en árboles): calidad general, superficie habitable,\n")
cat("   barrio, sótano, garaje y antigüedad.\n")
cat(sprintf("4. El análisis factorial resume %d variables en %d factores interpretables. Predice\n",
            length(vars_fa), n_factores))
cat(sprintf("   peor (RMSE test %.3f) porque los factores solo recogen la varianza COMÚN y se\n",
            fa_test$RMSE_log))
cat("   pierde la parte específica de cada variable que también importa para el precio;\n")
cat("   su valor está en la interpretación, no en la predicción.\n")
cat("5. Árboles: Gradient Boosting queda cerca de los lineales y Random Forest más lejos,\n")
cat("   porque la relación de log(precio) con las variables es casi aditiva y lineal\n")
cat("   (justo lo que los modelos lineales capturan mejor).\n")
cat("6. Elección práctica: para explicar, el MCO (o el GAM si interesan las no\n")
cat("   linealidades); para predecir, el modelo con menor error en VC y test.\n")
cat(strrep("=", 65), "\n")
