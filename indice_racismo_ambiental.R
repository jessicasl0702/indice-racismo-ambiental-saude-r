# ==============================================================================
# PROJETO: Índice de Racismo Ambiental e Carga de Doenças nos Territórios
# OBJETIVO: Construir um índice composto (PCA), identificar as doenças mais
#           frequentes nos locais de maior vulnerabilidade e modelar o risco.
# ==============================================================================

# 1. Pacotes necessários -------------------------------------------------------
# Caso não tenha algum instalado, rode:
# install.packages(c("tidyverse", "MASS", "broom", "scales"))

library(tidyverse)
library(MASS)      # Regressão Binomial Negativa (glm.nb)
library(broom)     # Organização dos resultados dos modelos
library(scales)    # Formatação de gráficos

set.seed(2026)     # Garante reprodutibilidade dos dados simulados

# 2. Simulação de base territorial realista (60 territórios/bairros) -----------
n <- 60

# Fator latente de desigualdade estrutural para gerar correlação realista
desigualdade <- rnorm(n, mean = 0, sd = 1)

dados_territorios <- tibble(
  territorio = paste0("Territorio_", sprintf("%02d", 1:n)),
  populacao  = round(runif(n, 15000, 120000)),
  
  # Indicadores socioambientais
  prop_negra_pct   = pmin(pmax(52 + 15 * desigualdade + rnorm(n, 0, 6), 10), 92),
  sem_saneamento   = pmin(pmax(25 + 18 * desigualdade + rnorm(n, 0, 5), 1), 85),
  pm25_ug_m3       = pmin(pmax(18 + 6  * desigualdade + rnorm(n, 0, 2.5), 6), 45),
  temp_superficie  = pmin(pmax(31 + 2.5 * desigualdade + rnorm(n, 0, 0.8), 25), 40),
  ndvi_vegetacao   = pmin(pmax(0.45 - 0.14 * desigualdade + rnorm(n, 0, 0.05), 0.05), 0.85)
) %>%
  # Simulação de contagem de casos (doenças sensíveis ao ambiente)
  mutate(
    taxa_base = populacao / 10000,
    casos_respiratorias = rpois(n, lambda = taxa_base * exp(2.8 + 0.45 * desigualdade)),
    casos_arboviroses   = rpois(n, lambda = taxa_base * exp(3.1 + 0.55 * desigualdade)),
    casos_diarreicas    = rpois(n, lambda = taxa_base * exp(2.2 + 0.60 * desigualdade)),
    casos_cardiovasc    = rpois(n, lambda = taxa_base * exp(2.5 + 0.25 * desigualdade))
  ) %>%
  dplyr::select(-taxa_base)

# 3. Construção do Índice de Racismo Ambiental (IRA) via PCA -------------------
# Invertemos o NDVI para que valores maiores signifiquem MENOS área verde (maior risco)
vars_indice <- dados_territorios %>%
  mutate(baixa_vegetacao = -ndvi_vegetacao) %>%
  dplyr::select(prop_negra_pct, sem_saneamento, pm25_ug_m3, temp_superficie, baixa_vegetacao)

# PCA com variáveis padronizadas (scale. = TRUE)
pca_ira <- prcomp(vars_indice, center = TRUE, scale. = TRUE)

# Garantir que o 1º componente aponte na direção da maior vulnerabilidade
pc1 <- pca_ira$x[, 1]
if (cor(pc1, dados_territorios$sem_saneamento) < 0) {
  pc1 <- -pc1
}

# Reescalar o índice para 0 a 100 e criar quartis
dados_territorios <- dados_territorios %>%
  mutate(
    ira_score = rescale(pc1, to = c(0, 100)),
    ira_quartil = cut(
      ira_score,
      breaks = quantile(ira_score, probs = seq(0, 1, 0.25)),
      labels = c("Q1 - Baixo", "Q2 - Moderado", "Q3 - Alto", "Q4 - Muito Alto"),
      include.lowest = TRUE
    )
  )

cat("Variância explicada pelo 1º componente (IRA):",
    round(summary(pca_ira)$importance[2, 1] * 100, 1), "%\n\n")

# 4. Quais doenças mais aparecem nos locais de maior Racismo Ambiental? --------
ranking_doencas_q4 <- dados_territorios %>%
  filter(ira_quartil == "Q4 - Muito Alto") %>%
  pivot_longer(
    cols = starts_with("casos_"),
    names_to = "doenca",
    values_to = "casos"
  ) %>%
  mutate(
    doenca = recode(
      doenca,
      casos_arboviroses   = "Arboviroses (Dengue/Zika/Chik)",
      casos_respiratorias = "Doenças Respiratórias",
      casos_diarreicas    = "Doenças Diarreicas Agudas",
      casos_cardiovasc    = "Doenças Cardiovasculares"
    )
  ) %>%
  group_by(doenca) %>%
  summarise(
    total_casos = sum(casos),
    taxa_media_10k = round(mean((casos / populacao) * 10000), 1),
    .groups = "drop"
  ) %>%
  arrange(desc(taxa_media_10k))

print("=== Ranking de doenças nos territórios com IRA Muito Alto (Q4) ===")
print(ranking_doencas_q4)

# 5. Modelagem Estatística: Regressão Binomial Negativa ------------------------
# Estimando a Razão de Taxas de Incidência (IRR) a cada +10 pontos no IRA
dados_modelo <- dados_territorios %>%
  mutate(ira_10pts = ira_score / 10)

doencas_cols <- c("casos_arboviroses", "casos_respiratorias",
                  "casos_diarreicas", "casos_cardiovasc")

resultados_modelos <- map_dfr(doencas_cols, function(col_doenca) {
  formula_mod <- as.formula(paste(col_doenca, "~ ira_10pts + offset(log(populacao))"))
  modelo <- glm.nb(formula_mod, data = dados_modelo)
  
  tidy(modelo, conf.int = TRUE, exponentiate = TRUE) %>%
    filter(term == "ira_10pts") %>%
    mutate(desfecho = col_doenca) %>%
    dplyr::select(desfecho, irr = estimate, ic_inf = conf.low, ic_sup = conf.high, p_valor = p.value)
})

print("=== Razão de Taxas de Incidência (IRR) por aumento de 10 pontos no IRA ===")
print(resultados_modelos)

# 6. Visualizações -------------------------------------------------------------

# Gráfico 1: Doenças predominantes no quartil de maior Racismo Ambiental (Q4)
g1 <- ggplot(ranking_doencas_q4, aes(x = reorder(doenca, taxa_media_10k), y = taxa_media_10k)) +
  geom_col(fill = "#B22222", alpha = 0.85, width = 0.65) +
  geom_text(aes(label = paste0(taxa_media_10k, " / 10 mil")), hjust = -0.1, size = 3.5) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(
    title = "Carga de Doenças nos Territórios com Maior Racismo Ambiental (Q4)",
    subtitle = "Taxa média de incidência por 10.000 habitantes",
    x = NULL,
    y = "Taxa média (por 10.000 hab.)"
  ) +
  theme_minimal(base_size = 12)

print(g1)

# Gráfico 2: Relação entre o IRA e a doença predominante (Arboviroses)
g2 <- dados_territorios %>%
  mutate(taxa_arbo = (casos_arboviroses / populacao) * 10000) %>%
  ggplot(aes(x = ira_score, y = taxa_arbo, color = ira_quartil)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed") +
  scale_color_brewer(palette = "YlOrRd") +
  labs(
    title = "Índice de Racismo Ambiental (IRA) vs. Taxa de Arboviroses",
    x = "Índice de Racismo Ambiental (0 a 100)",
    y = "Casos de Arboviroses por 10.000 hab.",
    color = "Quartil do IRA"
  ) +
  theme_minimal(base_size = 12)

print(g2)
