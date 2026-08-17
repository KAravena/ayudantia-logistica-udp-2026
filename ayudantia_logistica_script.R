# Ayudantía de regresión logística
# Magíster en Métodos para la Investigación Social · UDP
# Caso: intención de voto, Chile 1988

# ============================================================
# LC1 · CARGAR DATOS
# Un análisis reproducible empieza cargando explícitamente la base.
# ============================================================

datos <- read.csv(
  "https://vincentarelbundock.github.io/Rdatasets/csv/carData/Chile.csv",
  na.strings = c("", "NA")
)

# https://vincentarelbundock.github.io/Rdatasets/doc/carData/Chile.html

dim(datos)

# Columna auxiliar de Rdatasets; no es parte sustantiva de la base.
datos$rownames <- NULL

# ============================================================
# LC2 · INSPECCIONAR LA VARIABLE ORIGINAL
# Antes de modelar, miramos qué categorías contiene vote.
# ============================================================

table(datos$vote, useNA = "ifany")

# ============================================================
# LC3 · CONSTRUIR EL EVENTO
# Evento: 1 = intención de votar No; 0 = intención de votar Sí.
# A, U y perdidos quedan como NA porque no pertenecen al contraste No/Sí.
# ============================================================

datos$voto_no <- ifelse(
  datos$vote == "N", 1,
  ifelse(datos$vote == "Y", 0, NA)
)

table(datos$voto_no, useNA = "ifany")

# ============================================================
# LC4 · PREPARAR X Y COMPROBAR REFERENCIAS
# Continua: beta describe un cambio de una unidad.
# Factor: beta compara una categoría con la referencia.
# ============================================================

datos$edad10 <- datos$age / 10

datos$sexo <- factor(
  datos$sex,
  levels = c("F", "M"),
  labels = c("Mujer", "Hombre")
)

datos$educacion <- factor(
  datos$education,
  levels = c("P", "S", "PS"),
  labels = c("Primaria", "Secundaria", "Postsecundaria")
)

levels(datos$sexo)
levels(datos$educacion)

# ============================================================
# LC5 · ESTIMAR EL MODELO LOGÍSTICO
# Y binaria -> family = binomial; logit(p) -> link = "logit".
# ============================================================

modelo <- glm(
  voto_no ~ edad10 + sexo + educacion,
  data = datos,
  family = binomial(link = "logit")
)

# ============================================================
# LC6 · LEER SUMMARY()
# Estimate = beta en log-odds; p = evidencia frente a H0: beta = 0.
# ============================================================

summary(modelo)

# Versión compacta para mirar durante la clase.
co <- coef(summary(modelo))
terms_keep <- c(
  "edad10",
  "sexoHombre",
  "educacionSecundaria",
  "educacionPostsecundaria"
)
co[terms_keep, c("Estimate", "Pr(>|z|)")]

# ============================================================
# LC7 · RECUPERAR LA MUESTRA ANALÍTICA
# Muestra analítica = casos que realmente usó glm().
# ============================================================

datos_modelo <- model.frame(modelo)

nrow(datos) # base original
sum(datos$vote %in% c("N", "Y"), na.rm = TRUE) # No/Sí definidos
nrow(datos_modelo) # casos usados por glm()
mean(datos_modelo$voto_no == 1) # proporción del evento

# ============================================================
# LC8 · MODELO NULO Y PRUEBA GLOBAL
# Modelo nulo = modelo sin predictores.
# ============================================================

modelo_nulo <- glm(
  voto_no ~ 1,
  data = datos_modelo,
  family = binomial(link = "logit")
)

nobs(modelo_nulo)
nobs(modelo)

lrt <- anova(
  modelo_nulo,
  modelo,
  test = "Chisq"
)

lrt

# ============================================================
# LC9 · BETA → ODDS RATIO
# beta está en log-odds; exp(beta) devuelve OR.
# ============================================================

OR <- exp(coef(modelo))
round(OR, 3)

# ============================================================
# LC10 · PROBABILIDADES PREDICHAS
# predict(type = "response") devuelve probabilidades estimadas.
# ============================================================

perfiles <- data.frame(
  perfil = c("Edad 30", "Edad 50", "Mujer", "Hombre", "Primaria", "Postsecundaria"),
  edad10 = c(3, 5, 4, 4, 4, 4),
  sexo = factor(
    c("Mujer", "Mujer", "Mujer", "Hombre", "Mujer", "Mujer"),
    levels = levels(datos$sexo)
  ),
  educacion = factor(
    c("Primaria", "Primaria", "Primaria", "Primaria", "Primaria", "Postsecundaria"),
    levels = levels(datos$educacion)
  )
)

perfiles$prob <- predict(
  modelo,
  newdata = perfiles,
  type = "response"
)

perfiles[, c("perfil", "prob")]

# Diferencias en puntos porcentuales.
deltas <- c(
  Edad = 100 * (perfiles$prob[2] - perfiles$prob[1]),
  Sexo = 100 * (perfiles$prob[4] - perfiles$prob[3]),
  Educacion = 100 * (perfiles$prob[6] - perfiles$prob[5])
)

round(deltas, 1)

# ============================================================
# LC11 · CLASIFICACIÓN Y MÉTRICAS
# glm() entrega probabilidades; el cutoff transforma p en 0/1.
# ============================================================

probabilidades <- predict(modelo, type = "response")

prediccion <- ifelse(
  probabilidades >= .50,
  1,
  0
)

matriz <- table(
  Observado = datos_modelo$voto_no,
  Predicho = prediccion
)

matriz
round(prop.table(matriz, 1) * 100, 1)

VN <- matriz[1, 1]
FP <- matriz[1, 2]
FN <- matriz[2, 1]
VP <- matriz[2, 2]

sens <- VP / (VP + FN)
esp <- VN / (VN + FP)
acc <- (VP + VN) / sum(matriz)
baseline <- max(prop.table(table(datos_modelo$voto_no)))

round(100 * c(
  Sensibilidad = sens,
  Especificidad = esp,
  Exactitud = acc,
  Baseline = baseline
), 1)

# ============================================================
# OPCIONAL V2 · PRUEBA DE TÉRMINOS COMPLETOS
# ============================================================

drop1(modelo, test = "Chisq")
anova(modelo, test = "Chisq") # secuencial; depende del orden de términos

# ============================================================
# OPCIONAL V3 · AIC / BIC / NAGELKERKE
# ============================================================

r2_nagelkerke <- function(modelo, modelo_nulo) {
  n <- nobs(modelo)
  l0 <- as.numeric(logLik(modelo_nulo))
  l1 <- as.numeric(logLik(modelo))
  r2_cs <- 1 - exp((2 / n) * (l0 - l1))
  r2_cs / (1 - exp((2 / n) * l0))
}

AIC(modelo_nulo, modelo)
BIC(modelo_nulo, modelo)
r2_nagelkerke(modelo, modelo_nulo)

# ============================================================
# OPCIONAL V4 · CAMBIAR EL CUTOFF
# ============================================================

prediccion_040 <- ifelse(probabilidades >= .40, 1, 0)
matriz_040 <- table(
  Observado = datos_modelo$voto_no,
  Predicho = prediccion_040
)

sens_040 <- matriz_040[2, 2] / sum(matriz_040[2, ])
esp_040 <- matriz_040[1, 1] / sum(matriz_040[1, ])

round(100 * c(
  Sensibilidad_050 = sens,
  Especificidad_050 = esp,
  Sensibilidad_040 = sens_040,
  Especificidad_040 = esp_040
), 1)
