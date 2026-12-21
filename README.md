# indice-racismo-ambiental-saude-r
Modelagem em R para construção de um Índice de Racismo Ambiental (PCA), identificação das doenças predominantes nos territórios mais vulneráveis e estimativa de risco via Regressão Binomial Negativa.
# índice-racismo-ambiental-saude-r

Este repositório contém um projeto completo em R desenvolvido para analisar a interseção entre desigualdade socioambiental e saúde pública. O objetivo principal é construir um **Índice de Racismo Ambiental (IRA)** e avaliar como a carga de diferentes doenças se distribui nos territórios mais vulneráveis.

## Metodologia

O fluxo de análise é composto pelas seguintes etapas:
1. **Simulação de Dados:** Geração de uma base territorial com indicadores socioambientais (proporção de população negra, saneamento, material particulado PM2.5, temperatura de superfície e cobertura vegetal) e contagem de casos de doenças.
2. **Construção do Índice (PCA):** Aplicação da Análise de Componentes Principais para sintetizar as variáveis de vulnerabilidade em um único score (IRA) reescalado de 0 a 100.
3. **Identificação de Carga de Doenças:** Filtragem dos territórios no quartil de maior vulnerabilidade (Q4) para identificar as patologias predominantes.
4. **Modelagem Estatística:** Ajuste de modelos de Regressão Binomial Negativa para estimar a Razão de Taxas de Incidência (IRR) associada ao aumento do índice.

## Estrutura do Repositório

- `indice_racismo_ambiental.R`: Script principal contendo toda a simulação, análise de componentes principais, modelagem e geração de gráficos.

## Como Reproduzir

1. Certifique-se de ter o R e o RStudio instalados.
2. Instale os pacotes necessários rodando: `install.packages(c("tidyverse", "MASS", "broom", "scales"))`.
3. Clone este repositório ou baixe o arquivo de script e execute o código em sua máquina.
