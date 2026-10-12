<h1 align="center">Housing Prices · Ames, Iowa</h1>

<p align="center">
  <b>Qué determina el precio de una vivienda y cómo predecirlo</b><br>
  Análisis estadístico y modelos predictivos en R sobre 1.458 ventas reales (2006-2010)
</p>

<p align="center">
  <img src="https://img.shields.io/badge/R-%E2%89%A54.1-276DC3?logo=r&logoColor=white" alt="R">
  <img src="https://img.shields.io/badge/modelos-11-2C7BB6" alt="11 modelos">
  <img src="https://img.shields.io/badge/error%20medio-7.9%25-1A9641" alt="Error medio 7,9 %">
  <img src="https://img.shields.io/badge/datos-Kaggle-20BEFF?logo=kaggle&logoColor=white" alt="Kaggle">
</p>

<table>
<tr>
<td width="50%"><img src="figures/14_predicho_vs_real.png"></td>
<td width="50%"><img src="figures/09_comparacion_modelos.png"></td>
</tr>
<tr>
<td align="center"><sub>Precio predicho frente a real en viviendas que el modelo no había visto</sub></td>
<td align="center"><sub>Error de los 11 modelos en validación cruzada</sub></td>
</tr>
</table>

## El proyecto

Una vivienda es un conjunto de características: metros, calidad de construcción, antigüedad, barrio, garaje… Este proyecto cuantifica **cuánto pesa cada una en el precio** y construye modelos que **estiman el valor de una casa** a partir de ellas.

El trabajo combina dos enfoques:

- **Estadística clásica:** contrastes, tablas de contingencia, componentes principales, análisis de correspondencias y clústeres, para entender los datos.
- **Modelado predictivo:** desde una regresión lineal interpretable hasta Gradient Boosting, comparados con un protocolo de validación riguroso.

| | |
|:--|:--|
| **12.911 $** | error medio del mejor modelo (Elastic Net) en viviendas nuevas, un **7,9 %** del precio |
| **×2** | lo que cuesta una casa de calidad 8 frente a una de calidad 5 (mediana de 270.000 $ frente a 133.000 $) |
| **+6 %** | aumento del precio por cada punto extra de calidad, a igualdad del resto de características |
| **4** | segmentos de mercado identificados sin usar el precio: económico, antiguas amplias, estándar moderno y premium |

## Hallazgos principales

### 1. Calidad, tamaño y barrio explican casi todo el precio

<table>
<tr>
<td width="50%"><img src="figures/02_precio_por_calidad.png"></td>
<td width="50%"><img src="figures/04_correlaciones_spearman.png"></td>
</tr>
</table>

- **Calidad general.** Es la variable que más se relaciona con el precio (correlación 0,81), y el precio crece cada vez más deprisa con ella.
- **Calidad × superficie.** Combinar ambas mejora la relación hasta 0,90.
- **Antigüedad.** Es la única relación fuerte negativa (−0,65).
- **Barrio.** El precio mediano va de unos 90.000 $ a más de 300.000 $ según la zona ([gráfico](figures/03_precio_por_barrio.png)).

### 2. El mercado se divide en cuatro segmentos

Al agrupar las viviendas solo por sus características físicas, sin decirle al algoritmo cuánto costaron, aparecen cuatro perfiles con precios muy distintos:

<table>
<tr>
<td width="55%">

| Segmento | Casas | Precio mediano |
|:--|--:|--:|
| Económico: pequeñas y antiguas | 444 | 119.500 $ |
| Antiguas amplias: las más viejas, pero grandes | 267 | 155.000 $ |
| Estándar moderno: nuevas, tamaño medio | 438 | 180.750 $ |
| Premium: grandes, nuevas y equipadas | 309 | 268.000 $ |

</td>
<td width="45%"><img src="figures/07_clusters_perfil.png"></td>
</tr>
</table>

<sub>En el mapa de calor, las filas C1 a C4 corresponden, en este orden, a los segmentos económico, premium, estándar moderno y antiguas amplias. Rojo: por encima de la media. Azul: por debajo.</sub>

### 3. Lo que vale cada característica

Según la regresión lineal, con intervalos de confianza robustos, y manteniendo todo lo demás igual:

<table>
<tr>
<td width="45%">

| Característica | Precio |
|:--|--:|
| Aire acondicionado central | **+7,2 %** |
| +1 punto de calidad (1-10) | **+6,0 %** |
| +1 baño | **+5,4 %** |
| +1 punto de conservación | **+5,2 %** |
| +1 plaza de garaje | **+4,9 %** |
| +10 % de superficie habitable | **+3,1 %** |
| +1 año de antigüedad | **−0,3 %** |

</td>
<td width="55%"><img src="figures/10_efectos_mco.png"></td>
</tr>
</table>

- **Efectos que se aceleran.** El modelo aditivo (GAM) muestra que la calidad y la superficie **valen proporcionalmente más en la gama alta**. La antigüedad resta de forma continua hasta los 70-80 años y luego se estabiliza ([gráfico](figures/13_gam_no_linealidad.png)).
- **El barrio, descontada la vivienda.** Los barrios caros lo son, sobre todo, porque sus casas son más grandes y mejores. Descontado eso, la prima de ubicación pura queda entre −10 % y +15 %, y en muchos barrios no es estadísticamente distinta de cero ([gráfico](figures/11_prima_barrio.png)).

### 4. Los modelos lineales regularizados predicen mejor que los complejos

| Modelo | RMSE (log) | Error medio | Error % |
|:--|:--:|--:|--:|
| **Elastic Net** | **0,117** | **12.911 $** | **7,9 %** |
| Lasso | 0,118 | 12.837 $ | 8,0 % |
| Lasso + Gradient Boosting | 0,118 | 13.200 $ | 7,9 % |
| Ridge | 0,122 | 14.297 $ | 8,5 % |
| Regresión lineal (15 variables) | 0,126 | 16.037 $ | 9,1 % |
| Gradient Boosting | 0,126 | 14.756 $ | 8,6 % |
| Random Forest | 0,139 | 16.055 $ | 9,4 % |
| *Referencia: predecir la media* | *0,420* | *59.897 $* | *37,2 %* |

<details>
<summary>Ver los 11 modelos</summary>

| Modelo | RMSE (log) | Error medio | Error % |
|:--|:--:|--:|--:|
| Elastic Net | 0,117 | 12.911 $ | 7,9 % |
| Lasso | 0,118 | 12.837 $ | 8,0 % |
| Lasso + Gradient Boosting | 0,118 | 13.200 $ | 7,9 % |
| Ridge | 0,122 | 14.297 $ | 8,5 % |
| GAM | 0,125 | 15.423 $ | 9,0 % |
| Regresión lineal (15 variables) | 0,126 | 16.037 $ | 9,1 % |
| Gradient Boosting | 0,126 | 14.756 $ | 8,6 % |
| PLS | 0,134 | 15.280 $ | 9,4 % |
| Random Forest | 0,139 | 16.055 $ | 9,4 % |
| PCR | 0,144 | 17.678 $ | 10,5 % |
| Análisis factorial + barrio | 0,157 | 20.490 $ | 11,9 % |

</details>

<sub>Métricas en el conjunto de test: 292 viviendas apartadas desde el principio. Un RMSE de 0,117 en logaritmos equivale a un error típico de ±12 %.</sub>

- **Por qué ganan los lineales.** Una vez expresado el precio en logaritmos, su relación con las características es casi lineal. Por eso los árboles (Random Forest, Gradient Boosting) no aportan ventaja frente a Lasso o Elastic Net, que usan las más de 200 variables y frenan sus coeficientes para no sobreajustar.
- **Análisis factorial.** Resume la vivienda en 6 dimensiones legibles: calidad y modernidad, tamaño, garaje, chimeneas, distribución y parcela. Predice peor, pero explica bien: la dimensión "calidad y modernidad" por sí sola mueve el precio en torno a un 25 % por cada desviación típica ([gráfico](figures/12b_factorial_efectos.png)).

## Enfoque

```mermaid
flowchart LR
    A["Datos crudos<br>1.460 × 81"] --> B["Limpieza<br>e imputación"]
    B --> C["Análisis<br>exploratorio"]
    C --> D["Análisis<br>multivariante"]
    B --> E["Partición<br>80 % / 20 %"]
    E --> F["11 modelos<br>validación cruzada"]
    F --> G["Evaluación final<br>en test"]
```

Algunas decisiones que marcan la diferencia:

- **Valores vacíos que no son datos perdidos.** Si una casa no tiene piscina, el campo "calidad de la piscina" está vacío. Se recodifican como "no tiene" en lugar de imputarlos.
- **Imputación validada.** El único dato realmente perdido (el frente de parcela) se imputa con las 10 viviendas más parecidas. Este método se eligió porque comete un 24 % menos de error que usar la mediana del barrio, y nunca usa el precio.
- **Los valores extremos se conservan.** Son casas reales: las anormalmente grandes se venden a 381.000 $ de mediana, frente a 162.000 $ del resto.
- **Contrastes adecuados a datos asimétricos.** Spearman, Kruskal-Wallis y Mann-Whitney en lugar de Pearson, ANOVA o t de Student, que suponen normalidad.
- **Evaluación honesta.** El conjunto de test se aparta antes de tomar ninguna decisión. Todo ajuste ocurre dentro de la validación cruzada, y las diferencias entre modelos se contrastan estadísticamente (corrección de Nadeau-Bengio).

<details>
<summary><b>Técnicas utilizadas, en una línea cada una</b></summary>

<br>

| Técnica | Para qué sirve |
|:--|:--|
| Correlación de Spearman | Medir si dos variables suben o bajan juntas, sin que los valores extremos distorsionen |
| Kruskal-Wallis / Mann-Whitney | Comprobar si el precio difiere entre grupos (barrios, calidades…) |
| Tablas de contingencia (χ², V de Cramér, CMH) | Medir la asociación entre variables categóricas, también controlando por una tercera |
| Componentes principales (PCA) | Resumir 15 variables numéricas en pocas dimensiones: la primera es el tamaño (correlación 0,87 con el precio) |
| Análisis de correspondencias | Mapa de qué categorías aparecen juntas, por ejemplo barrio y nivel de calidad |
| k-medias y clúster jerárquico (Ward) | Agrupar viviendas parecidas para encontrar segmentos de mercado |
| Regresión lineal con errores robustos | Medir el efecto de cada variable en %, con intervalos de confianza fiables |
| Ridge, Lasso, Elastic Net | Regresiones que usan muchas variables a la vez sin sobreajustar |
| PCR, PLS, análisis factorial | Predecir a partir de unas pocas dimensiones resumen |
| GAM | Permitir que cada efecto sea una curva y no una recta |
| Random Forest, Gradient Boosting | Combinar cientos de árboles de decisión |

</details>

## Reproducir el análisis

```r
# 1. Descarga train.csv de Kaggle y guárdalo en data/
#    https://www.kaggle.com/competitions/house-prices-advanced-regression-techniques/data
# 2. Fija como directorio de trabajo la carpeta del proyecto
setwd("ruta/a/Housing-prices")

# 3. Ejecuta en orden (los paquetes se instalan solos)
source("R/01_preprocesado_EDA_multivariante.R", encoding = "UTF-8")  # ~3 min
source("R/02_modelizacion.R",                   encoding = "UTF-8")  # ~5-8 min
```

```
Housing-prices/
├── R/
│   ├── 01_preprocesado_EDA_multivariante.R   limpieza, exploración y análisis multivariante
│   └── 02_modelizacion.R                     11 modelos, validación y evaluación final
├── data/                                     train.csv (no incluido) y datos procesados
└── figures/                                  gráficos generados por el código
```

- Las semillas aleatorias están fijadas, así que los resultados son reproducibles.
- Cada resultado se imprime en la consola junto a su interpretación.

**Herramientas:** `tidyverse` · `glmnet` · `mgcv` · `ranger` · `gbm` · `psych` · `FactoMineR` · `sandwich`

## Limitaciones

- **Mercado concreto.** Los datos son de una sola ciudad y un periodo concreto (2006-2010).
- **Asociación, no causalidad.** Los efectos describen cómo se relacionan los precios con cada característica; no son el resultado garantizado de reformar una casa.
- **Selección de variables de la regresión lineal.** Las 15 variables se eligieron durante la exploración de todos los datos, así que su error puede ser algo optimista.
- **Test pequeño.** Con 292 viviendas, el error de test tiene incertidumbre: IC 95 % del RMSE de 0,095 a 0,142.

<details>
<summary><b>Glosario para lectores no técnicos</b></summary>

<br>

| Término | Significado |
|:--|:--|
| Mediana | Valor central: la mitad de las casas vale menos y la otra mitad más. Se ve menos afectada por casas muy caras que la media |
| Correlación | Número entre −1 y 1: si dos variables suben juntas (+), en sentido contrario (−) o no se relacionan (0) |
| p-valor | Probabilidad de ver un resultado así si no hubiera ningún efecto real. Si es menor que 0,05, el efecto se considera significativo |
| Intervalo de confianza | Rango de valores plausibles para un efecto |
| Sobreajuste | Un modelo que memoriza los datos de entrenamiento y falla con datos nuevos |
| Validación cruzada | Entrenar y evaluar varias veces con particiones distintas de los datos para estimar el error real |
| RMSE | Tamaño típico del error de predicción |
| Logaritmo del precio | Transformación que convierte diferencias absolutas en relativas (%) |

</details>

---

<sub>Proyecto académico · Alejandro García Arredondo · Grado en Matemáticas y Ciencia de Datos · Universidad Complutense de Madrid</sub>
