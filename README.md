# Título: Modelos Avanzados de Identificación Causal

Descripción: Este proyecto es un ejercicio práctico de econometría avanzada diseñado para aplicar y comparar metodologías de inferencia causal bajo condiciones controladas. Se utiliza un conjunto de datos sintético (simulado) para evaluar la eficacia de distintos estimadores ante intervenciones de política pública.

El objetivo es demostrar la implementación técnica e interpretación de:

Diferencias en Diferencias (DiD): Para evaluar efectos temporales entre grupos de tratamiento y control.

Variables Instrumentales (IV): Para corregir endogeneidad mediante estimadores en dos etapas.

Regresión Discontinua (RDD): Para la identificación de efectos locales alrededor de un umbral de asignación.

Propensity Score Matching (PSM): Para reducir el sesgo de selección mediante emparejamiento por covariables.

Metodología: Se generó una base de datos con N=1000 observaciones simulando variables macroeconómicas (PIB, desempleo, estabilidad política) y de intervención. Se contrastaron estimaciones "a mano" (cálculo directo de medias) con modelos de regresión formal.

## Herramientas: R, Tidyverse, AER (Applied Econometrics with R), MatchIt, lmtest.

## -------------------------------------------------------------------------
## PROYECTO: Modelos Avanzados para Identificación Causal
## AUTOR: José César RomerO Galván
## DESCRIPCIÓN: Implementación de DiD, IV, RDD y Matching con datos simulados.
## -------------------------------------------------------------------------

# 1. CONFIGURACIÓN DEL ENTORNO ---------------------------------------------

# Configuración regional y notación
Sys.setlocale("LC_ALL", "es_ES.UTF-8")
options(scipen = 999) # Desactivar notación científica

# Carga de paquetería
# Se verifica si 'pacman' está instalado; si no, se instala.
if (!require("pacman")) install.packages("pacman")

# AER: Econometría aplicada (Variables Instrumentales)
# MatchIt: Preprocesamiento para Matching
# lmtest/sandwich: Inferencia robusta
pacman::p_load(AER, MatchIt, lmtest, tidyverse, tidyr, sandwich)

# 2. GENERACIÓN DE DATOS SIMULADOS ----------------------------------------

# Semilla para reproducibilidad
set.seed(1992) 

# Parámetros de la simulación
n <- 1000

# Creación del Data Frame base
data <- data.frame(
  id = 1:n,
  year = rep(2015:2024, each = n/10),
  country = sample(LETTERS[1:5], n, replace = TRUE),
  gdp = rnorm(n, mean = 10000, sd = 2000),
  unemployment_rate = rnorm(n, mean = 5, sd = 2),
  political_stability = rnorm(n, mean = 0.5, sd = 0.1),
  policy_treatment = sample(0:1, n, replace = TRUE),
  instrument_variable = rnorm(n, mean = 2, sd = 1), # Instrumento exógeno
  running_variable = rnorm(n, mean = 50, sd = 10)   # Variable de asignación (RDD)
)

# Ingenieria de variables y Efectos de Tratamiento
# Se construye la variable 'outcome' inducida por una función lineal de las covariables
# y un efecto de tratamiento verdadero de aproximadamente 500 unidades.
data <- data %>%
  mutate(
    # Dummy post-intervención (>= 2020)
    post_treatment = ifelse(year >= 2020, 1, 0),
    
    # Término de interacción (Tratamiento * Tiempo) para DiD
    interaction = policy_treatment * post_treatment,
    
    # Variable de resultado (Outcome) con ruido aleatorio
    outcome = 10000 + gdp * 0.5 - unemployment_rate * 200 + political_stability * 1000 + 
      policy_treatment * 500 * post_treatment + rnorm(nrow(data), mean = 0, sd = 500)
  )

# Resumen estadístico de las variables generadas
summary(data)

# 3. METODOLOGÍA 1: DIFERENCIAS EN DIFERENCIAS (DiD) -----------------------

# --- 3.1 Estimación Manual ("A patita") ---
# El estimador DiD se define como: (T_post - T_pre) - (C_post - C_pre)

# Medias por grupo y periodo
mean_treated_pre <- mean(data$outcome[data$policy_treatment == 1 & data$post_treatment == 0])
mean_treated_post <- mean(data$outcome[data$policy_treatment == 1 & data$post_treatment == 1])
mean_control_pre <- mean(data$outcome[data$policy_treatment == 0 & data$post_treatment == 0])
mean_control_post <- mean(data$outcome[data$policy_treatment == 0 & data$post_treatment == 1])

# Diferencias simples
diff_treated <- mean_treated_post - mean_treated_pre
diff_control <- mean_control_post - mean_control_pre

# Estimador DiD
did_effect <- diff_treated - diff_control

cat("--- Resultados DiD Manual ---\n")
cat("Diferencia Tratados:", round(diff_treated, 2), "\n")
cat("Diferencia Control:", round(diff_control, 2), "\n")
cat("Efecto Causal Estimado (DiD):", round(did_effect, 2), "\n")


# --- 3.2 Visualización de Tendencias Paralelas ---

summary_did <- data.frame(
  Group = rep(c("Tratamiento", "Control"), each = 2),
  Period = rep(c("Pre-2020", "Post-2020"), 2),
  Outcome = c(mean_treated_pre, mean_treated_post, mean_control_pre, mean_control_post)
)

ggplot(summary_did, aes(x = Period, y = Outcome, color = Group, group = Group)) +
  geom_line(linewidth = 1.2) + 
  geom_point(size = 4) +
  labs(
    title = "Estimación de Diferencias en Diferencias",
    subtitle = paste("Efecto Causal Estimado:", round(did_effect, 2)),
    x = "Periodo",
    y = "Resultado Promedio (Outcome)",
    color = "Grupo Experimental"
  ) +
  theme_minimal() +
  scale_color_manual(values = c("Control" = "#7f8c8d", "Tratamiento" = "#c0392b")) +
  annotate("text", x = 1.5, y = 16000, label = "Divergencia post-intervención", fontface = "italic")


# --- 3.3 Modelo de Regresión DiD ---
# Estimación formal: outcome ~ tratado + tiempo + (tratado * tiempo)
did_model <- lm(outcome ~ policy_treatment + post_treatment + interaction, data = data)

cat("\n--- Modelo de Regresión DiD ---\n")
# El coeficiente de 'interaction' debe coincidir con el cálculo manual 'did_effect'
print(summary(did_model))


# 4. METODOLOGÍA 2: VARIABLES INSTRUMENTALES (IV) --------------------------

# Objetivo: Corregir endogeneidad utilizando 'instrument_variable' como instrumento 
# para 'policy_treatment'. Se utiliza el estimador de Mínimos Cuadrados en Dos Etapas (2SLS).

# Estimación con función ivreg del paquete AER
iv_model <- ivreg(
  outcome ~ policy_treatment + gdp + unemployment_rate + political_stability | 
    instrument_variable + gdp + unemployment_rate + political_stability,
  data = data
)

cat("\n--- Modelo de Variables Instrumentales (2SLS) ---\n")
# Diagnósticos: Wu-Hausman (consistencia) y Sargan (validez de instrumentos si sobreidentificado)
summary(iv_model, diagnostics = TRUE)


# 5. METODOLOGÍA 3: REGRESIÓN DISCONTINUA (RDD) ----------------------------

# Definición del umbral de corte (cutoff)
cutoff <- 50

# Creación de variable de identificación visual
data$grupo_rdd <- ifelse(data$running_variable < cutoff, "Control (Pre-corte)", "Tratamiento (Post-corte)")

# Visualización de la discontinuidad
ggplot(data, aes(x = running_variable, y = outcome, color = grupo_rdd)) +
  geom_point(alpha = 0.3, size = 1) +
  # Ajuste lineal local a ambos lados del corte
  geom_smooth(method = "lm", se = FALSE, linewidth = 1.2) +
  geom_vline(xintercept = cutoff, linetype = "dashed", color = "black") +
  theme_minimal() +
  labs(
    title = "Diseño de Regresión Discontinua (RDD)",
    x = "Variable de Asignación (Running Variable)",
    y = "Outcome",
    color = "Estatus"
  ) +
  scale_color_manual(values = c("Control (Pre-corte)" = "#b28405", "Tratamiento (Post-corte)" = "purple"))

# Estimación del Efecto Local (LATE)
# Se utiliza una ventana (bandwidth) de +/- 10 unidades alrededor del corte
rdd_subset <- subset(data, running_variable >= cutoff - 10 & running_variable <= cutoff + 10)
rd_model <- lm(outcome ~ policy_treatment + gdp + unemployment_rate + political_stability, data = rdd_subset)

cat("\n--- Estimación RDD (Local Average Treatment Effect) ---\n")
summary(rd_model)

# Interpretación:
# El gráfico sugiere un "salto" en el intercepto al cruzar el umbral de 50.
# Si el coeficiente de 'policy_treatment' en el modelo rd_model es significativo,
# existe evidencia de un efecto causal local para las observaciones cercanas al corte.


# 6. METODOLOGÍA 4: MATCHING | VECINO MÁS CERCANO --------------------------

# Objetivo: Preprocesar los datos para lograr balance de covariables entre grupos.
# Se utiliza Propensity Score Matching (PSM) o similar.

match_model <- matchit(policy_treatment ~ gdp + unemployment_rate + political_stability,
                       method = "nearest", 
                       data = data)

# Extracción de la base de datos emparejada
matched_data <- match.data(match_model)

cat("\n--- Balance de Covariables (Matching) ---\n")
summary(match_model)

# Estimación del efecto sobre la muestra emparejada
lm_matched <- lm(outcome ~ policy_treatment + gdp + unemployment_rate + political_stability,
                 data = matched_data)

cat("\n--- Efecto del Tratamiento en Datos Emparejados ---\n")
summary(lm_matched)

# Interpretación Final:
# El coeficiente de 'policy_treatment' en el modelo emparejado es altamente significativo.
# Al controlar por el sesgo de selección observable mediante matching, el efecto estimado 
# se acerca al parámetro poblacional verdadero impuesto en la simulación.
