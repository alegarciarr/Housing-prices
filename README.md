# ¿Qué determina el precio de una vivienda? Análisis y predicción en R

Análisis estadístico de **1.458 viviendas vendidas en Ames (Iowa, EE. UU.) entre 2006 y 2010**. El trabajo tiene dos objetivos:

1. **Entender** qué características explican el precio de venta.
2. **Predecir** el precio de una vivienda a partir de sus características.

## Resultados en 30 segundos

- **Calidad, tamaño y barrio** explican la mayor parte del precio. Una vivienda de calidad 8 (sobre 10) se vende por el doble que una de calidad 5: mediana de 270.000 $ frente a 133.000 $.
- El mejor modelo (**Elastic Net**) predice el precio de viviendas que no ha visto con un **error medio de unos 12.900 $**, alrededor del 8 % del precio.
- A igualdad del resto de características:
  - cada punto extra de calidad suma **un 6 %** al precio;
  - cada 10 % más de superficie habitable suma **un 3 %**;
  - cada año de antigüedad resta **un 0,3 %**.
- Las viviendas se agrupan en **4 segmentos** de mercado: económicas, estándar modernas, antiguas amplias y premium.

<p align="center"><img src="figures/14_predicho_vs_real.png" width="560"></p>

*Cada punto es una vivienda que el modelo no usó para aprender. Cuanto más cerca de la diagonal, mejor la predicción.*

---

## Índice

1. [Datos](#datos)
2. [Cómo ejecutar el código](#cómo-ejecutar-el-código)
3. [Estructura del repositorio](#estructura-del-repositorio)
4. [Métodos](#métodos)
5. [Resultados](#resultados)
6. [Limitaciones](#limitaciones)
7. [Glosario](#glosario)

---

## Datos

| | |
|---|---|
| **Fuente** | [Kaggle: House Prices – Advanced Regression Techniques](https://www.kaggle.com/competitions/house-prices-advanced-regression-techniques) (archivo `train.csv`) |
| **Tamaño** | 1.460 viviendas y 81 variables: superficie, calidad, año de construcción, barrio, garaje, sótano… |
| **Variable a explicar** | `SalePrice`, el precio de venta en dólares |
| **Tras la limpieza** | 1.458 viviendas. Se eliminan 2 ventas anómalas: casas enormes vendidas a precio de saldo, según recomienda el autor del conjunto de datos |

## Cómo ejecutar el código

**Requisitos:** R (versión 4.1 o superior). RStudio es opcional. Los paquetes se instalan solos la primera vez gracias a `pacman`.

1. Descarga `train.csv` de Kaggle (requiere una cuenta gratuita) y guárdalo en la carpeta `data/`.
2. Abre R con la **carpeta raíz del proyecto** como directorio de trabajo, por ejemplo con `setwd("ruta/a/Housing-prices")`.
3. Ejecuta los scripts **en orden**:

```r
source("R/01_preprocesado_EDA_multivariante.R", encoding = "UTF-8")  # ~3 min
source("R/02_modelizacion.R",                   encoding = "UTF-8")  # ~5-8 min
```

| Script | Qué hace | Genera |
|---|---|---|
| `01_preprocesado_EDA_multivariante.R` | Limpieza, análisis exploratorio, tablas de contingencia, componentes principales, correspondencias y clústeres | `data/train_preprocesado.rds` y figuras |
| `02_modelizacion.R` | Ajusta y compara 11 modelos de predicción | Tabla de resultados y figuras |

- Los resultados se imprimen en la consola, cada uno con su interpretación.
- Las figuras principales se guardan en `figures/`. Para no guardarlas, pon `GUARDAR_FIGURAS <- FALSE` al principio de cada script.
- Las semillas aleatorias están fijadas, así que los resultados son reproducibles.

## Estructura del repositorio

```
Housing-prices/
├── README.md
├── R/
│   ├── 01_preprocesado_EDA_multivariante.R
│   └── 02_modelizacion.R
├── data/          ← aquí va train.csv (no se incluye, ver Datos)
└── figures/       ← gráficos que genera el código
```

## Métodos

### 1. Preparación de los datos

| Paso | Qué se hace | Por qué |
|---|---|---|
| Valores "vacíos" | Un vacío en "calidad de la piscina" significa *no tiene piscina*: se recodifica como "None" o 0 | No son datos perdidos, son información |
| Datos realmente perdidos | El frente de parcela (`LotFrontage`, 259 casos) se imputa con las 10 viviendas más parecidas (k-NN) | Se comprobó que comete un 24 % menos de error que usar la mediana del barrio. El precio no se usa para imputar |
| Valores extremos | Se detectan con un método que tiene en cuenta la asimetría (boxplot ajustado), pero **no se eliminan** | Son casas reales: las anormalmente grandes se venden a 381.000 $ de mediana, frente a 162.000 $ del resto |
| Variables nuevas | Antigüedad, total de baños, superficie total, calidad × superficie… | Resumen mejor la vivienda que las variables originales |
| Variables casi constantes | Se eliminan 7 en las que el 95 % de las casas tiene el mismo valor | No aportan información |
| Coherencia | Se verifican 8 reglas lógicas, por ejemplo "construida antes de venderse" | 0 incumplimientos |

### 2. Análisis exploratorio y multivariante (script 01)

| Técnica | En pocas palabras |
|---|---|
| Correlación de **Spearman** | Mide si dos variables suben o bajan juntas. Se usa en lugar de Pearson porque los precios son muy asimétricos y Pearson es sensible a valores extremos |
| Contrastes **Kruskal-Wallis / Mann-Whitney** | Comprueban si el precio difiere entre grupos (barrios, calidades…) sin suponer que los datos siguen una distribución normal |
| **Tablas de contingencia** (χ², V de Cramér, CMH) | Miden la asociación entre variables categóricas. Por ejemplo: ¿el aire acondicionado sigue asociado al precio alto si se compara entre casas de la misma antigüedad? |
| **Componentes principales (PCA)** | Resume 15 variables numéricas en unas pocas dimensiones |
| **Análisis de correspondencias** | Representa en un mapa qué categorías aparecen juntas, por ejemplo barrio y nivel de calidad |
| **Clústeres** (k-medias y jerárquico) | Agrupa viviendas parecidas sin usar el precio, para ver si aparecen segmentos de mercado |

### 3. Predicción (script 02)

**Diseño para evaluar con honestidad:**

- **Escala logarítmica.** Se modeliza el *logaritmo* del precio. Así un error de 10.000 $ pesa distinto en una casa de 100.000 $ que en una de 500.000 $, y los efectos se leen en %.
- **Test apartado.** El 20 % de las viviendas se aparta al principio (*test*) y solo se usa al final, para medir el error real.
- **Validación cruzada.** Con el 80 % restante, cada modelo se entrena y evalúa 10 veces sobre particiones distintas, las mismas para todos.
- **Diferencias con significado.** Se contrasta estadísticamente si un modelo es mejor que otro o si la diferencia puede deberse al azar.

**Modelos comparados:**

| Familia | Modelos | Idea |
|---|---|---|
| Lineal | Regresión múltiple (MCO) con 15 variables | El modelo más interpretable: da el efecto en % de cada variable, con intervalos de confianza |
| Lineal penalizado | Ridge, Lasso, Elastic Net | Usan todas las variables (más de 200), pero "frenan" los coeficientes para no sobreajustar |
| Reducción de dimensión | PCR, PLS, **análisis factorial** | Resumen las variables en pocos factores (tamaño, calidad, garaje…) y predicen con ellos |
| No lineal | GAM | Permite que el efecto de cada variable sea una curva y no una recta |
| Árboles | Random Forest, Gradient Boosting | Combinan cientos de árboles de decisión; captan interacciones automáticamente |
| Combinado | Media de Lasso y Gradient Boosting | Promedia un modelo lineal y uno de árboles |

## Resultados

### ¿Qué determina el precio?

**Calidad.** Es el factor más fuerte (correlación 0,81) y el precio crece de forma acelerada con ella.

<p align="center"><img src="figures/02_precio_por_calidad.png" width="680"></p>

**Barrio.** El precio mediano va de unos 90.000 $ a más de 300.000 $ según la zona.

<p align="center"><img src="figures/03_precio_por_barrio.png" width="620"></p>

**Variables más relacionadas con el precio:**

- Calidad × superficie (0,90), superficie total (0,82) y calidad general (0,81).
- La **antigüedad** es la única relación fuerte negativa (−0,65).

<p align="center"><img src="figures/04_correlaciones_spearman.png" width="620"></p>

**Otros hallazgos:**

- **Equipamiento.** Tener garaje, sótano o chimenea se asocia a precios claramente más altos.
- **Aire acondicionado.** Comparando casas de la misma antigüedad, las que lo tienen multiplican por **4,6** la probabilidad (en *odds*) de estar en la mitad cara del mercado (IC 95 %: 1,8 a 11,6).
- **Mes de venta.** Influye en *cuántas* casas se venden (el pico es de mayo a julio), pero **no en el precio**.

### Estructura de los datos

**Componentes principales.** La primera componente resume el **tamaño** de la vivienda y por sí sola acompaña muy de cerca al precio (correlación 0,87). La segunda recoge la **antigüedad**.

<p align="center"><img src="figures/05c_pc1_precio.png" width="620"></p>

**Segmentos de mercado.** Los clústeres se formaron sin usar el precio, y aun así separan precios muy distintos:

| Segmento | Viviendas | Perfil | Precio mediano |
|---|---|---|---|
| Económico | 444 | Pequeñas y antiguas | 119.500 $ |
| Antiguas amplias | 267 | Las más antiguas, pero grandes y con chimenea | 155.000 $ |
| Estándar moderno | 438 | Nuevas, tamaño medio, más baños | 180.750 $ |
| Premium | 309 | Grandes, nuevas y bien equipadas | 268.000 $ |

<p align="center"><img src="figures/07_clusters_perfil.png" width="620"></p>

*Rojo: por encima de la media. Azul: por debajo. Las filas C1 a C4 corresponden, en este orden, a los segmentos económico, premium, estándar moderno y antiguas amplias.*

### ¿Qué modelo predice mejor?

| Modelo | Error típico* | Error medio en $ | Error medio en % |
|---|---|---|---|
| **Elastic Net** | **0,117** | **12.911 $** | **7,9 %** |
| Lasso | 0,118 | 12.837 $ | 8,0 % |
| Combinado (Lasso + Gradient Boosting) | 0,118 | 13.200 $ | 7,9 % |
| Ridge | 0,122 | 14.297 $ | 8,5 % |
| GAM | 0,125 | 15.423 $ | 9,0 % |
| Regresión múltiple (MCO) | 0,126 | 16.037 $ | 9,1 % |
| Gradient Boosting | 0,126 | 14.756 $ | 8,6 % |
| PLS | 0,134 | 15.280 $ | 9,4 % |
| Random Forest | 0,139 | 16.055 $ | 9,4 % |
| PCR | 0,144 | 17.678 $ | 10,5 % |
| Análisis factorial + barrio | 0,157 | 20.490 $ | 11,9 % |
| *Referencia: predecir siempre el precio medio* | *0,420* | *59.897 $* | *37,2 %* |

<sub>\*RMSE en escala logarítmica, calculado en el conjunto de test (292 viviendas). Un valor de 0,117 equivale a un error típico de aproximadamente ±12 % del precio.</sub>

<p align="center"><img src="figures/09_comparacion_modelos.png" width="680"></p>

*Error de cada modelo en las 10 particiones de validación cruzada. Verde: mejor modelo. Azul: no se distingue estadísticamente del mejor. Rojo: significativamente peor.*

**Lectura:**

- **Lineales penalizados.** Ganan Elastic Net y Lasso, que aprovechan muchas variables sin sobreajustar. El modelo combinado no aporta mejora.
- **Árboles.** No superan a los lineales: una vez en logaritmos, la relación entre precio y características es casi lineal y aditiva.
- **Análisis factorial.** Es el que peor predice entre los modelos reales, porque al resumir pierde detalle. Su valor está en la interpretación (ver abajo).
- **Validación cruzada frente a test.** Coinciden: el error de validación (0,104) cae dentro del intervalo de confianza del test, y el orden de los modelos se mantiene.

### ¿Cuánto vale cada característica?

**Efectos en el modelo lineal.** Muestra cuánto cambia el precio, en %, al mejorar una característica y dejar todo lo demás igual:

<p align="center"><img src="figures/10_efectos_mco.png" width="620"></p>

| Característica | Efecto sobre el precio |
|---|---|
| +1 punto de calidad general (escala 1-10) | **+6,0 %** |
| +1 baño | +5,4 % |
| +1 punto de estado de conservación | +5,2 % |
| +1 plaza de garaje | +4,9 % |
| Aire acondicionado central | +7,2 % |
| +10 % de superficie habitable | +3,1 % |
| +1 año de antigüedad | −0,3 % |

**El barrio a igualdad de vivienda.** Los barrios caros lo son, en gran parte, porque sus casas son más grandes y de mejor calidad. Descontado eso, la "prima de ubicación" pura de la mayoría de barrios está entre −10 % y +15 %, y en muchos casos no es estadísticamente distinta de cero.

**Efectos no lineales (GAM).** El valor de la calidad y de la superficie **se acelera** en la gama alta. La antigüedad resta sobre todo en los primeros 60-80 años y luego se estabiliza.

<p align="center"><img src="figures/13_gam_no_linealidad.png" width="680"></p>

**Análisis factorial.** Las variables numéricas se resumen en 6 "dimensiones" de la vivienda. La que más pesa en el precio es **calidad y modernidad**: cada desviación típica de este factor suma alrededor de un 25 % al precio.

<p align="center"><img src="figures/12b_factorial_efectos.png" width="620"></p>

## Limitaciones

- **Un solo mercado y periodo.** Ames entre 2006 y 2010; las cifras no se pueden trasladar a otras ciudades ni años.
- **Asociación, no causalidad.** "+6 % por punto de calidad" describe cómo se relacionan los precios con la calidad, no lo que ganaría quien reforme su casa.
- **Selección de variables del modelo lineal.** Las 15 variables se eligieron mirando todos los datos, incluido el test, así que su error puede ser algo optimista.
- **Test pequeño.** Con 292 viviendas, el error de test tiene incertidumbre: IC 95 % del RMSE de 0,095 a 0,142.

## Glosario

| Término | Significado |
|---|---|
| **Mediana** | Valor central: la mitad de las casas vale menos y la otra mitad más. Se ve menos afectada por casas muy caras que la media |
| **Correlación** | Número entre −1 y 1 que indica si dos variables suben juntas (+), en sentido contrario (−) o no se relacionan (0) |
| **p-valor** | Probabilidad de observar un resultado así si no hubiera ningún efecto real. Si es menor que 0,05, el efecto se considera significativo |
| **Intervalo de confianza (IC 95 %)** | Rango de valores plausibles para un efecto, dada la incertidumbre de la muestra |
| **Sobreajuste** | Un modelo que "memoriza" los datos de entrenamiento y falla con datos nuevos |
| **Validación cruzada** | Entrenar y evaluar varias veces con particiones distintas de los datos para estimar el error real |
| **RMSE** | Raíz del error cuadrático medio: el tamaño típico del error de predicción |
| **Logaritmo del precio** | Transformación que convierte diferencias absolutas en relativas (%) y reduce la influencia de las casas muy caras |

---

*Proyecto académico del Grado en Matemáticas y Ciencia de Datos, Universidad Complutense de Madrid.*
