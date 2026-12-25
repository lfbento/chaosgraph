# regime-detection Specification

## Purpose

Identifica os regimes metaestáveis da rede de transição — os conjuntos de estados em que o sistema permanece por muito tempo — por métodos espectrais e por detecção de comunidades.

## Requirements

### Requirement: Contagem de regimes pela lacuna espectral
O sistema SHALL sugerir a contagem de regimes pela maior lacuna entre escalas de tempo implícitas consecutivas, considerando apenas autovalores reais em (0, 1), a mais de 1e-6 de 1, cuja escala de tempo exceda o intervalo entre transições. Com um modo lento a sugestão é 2, com nenhum é 1, e com mais de um é 1 mais a posição da maior razão entre escalas consecutivas.

#### Scenario: Cadeia de dois blocos
- **WHEN** a contagem de regimes é sugerida para uma cadeia de dois blocos de 5 estados, com probabilidade 0.98 de permanecer no próprio bloco
- **THEN** a sugestão é 2

#### Scenario: Cadeia de mistura rápida
- **WHEN** a contagem de regimes é sugerida para uma cadeia de 10 estados em que todas as probabilidades de transição valem 0.1
- **THEN** a sugestão é 1

#### Scenario: Sistema de Lorenz
- **WHEN** a contagem de regimes é sugerida para a rede de transição de Lorenz construída com 100000 amostras, grade de 20 divisões por eixo e Δt = 20 amostras
- **THEN** a sugestão é 2

### Requirement: Regimes por PCCA+
Dado o número de regimes k, o sistema SHALL calcular as funções de pertencimento como combinações lineares dos autovetores associados aos k primeiros modos lentos de P (o modo estacionário e os k−1 seguintes), de modo que sejam não negativas e somem 1 em cada estado, e atribuir cada estado ao regime de maior pertencimento. Para k = 2 SHALL usar a solução fechada baseada no segundo modo lento.

#### Scenario: Pertencimentos válidos
- **WHEN** os pertencimentos são calculados com k = 3 para a cadeia de dois blocos
- **THEN** nenhum pertencimento é negativo e a soma por estado é 1, com erro menor que 1e-9

#### Scenario: Dois blocos
- **WHEN** os regimes são calculados com k = 2 para a cadeia de dois blocos
- **THEN** cada regime contém exatamente os 5 estados de um dos blocos

#### Scenario: Lados do atrator de Lorenz
- **WHEN** os regimes são calculados com k = 2 para a rede de transição de Lorenz construída com 100000 amostras, grade de 20 divisões por eixo e Δt = 20 amostras
- **THEN** pelo menos 70% dos estados são atribuídos ao regime cujo sinal coincide com o sinal da coordenada x de seu centróide

### Requirement: Regimes por Infomap
O sistema SHALL particionar os estados minimizando o comprimento de descrição de caminhadas aleatórias dirigidas pelo fluxo da rede (Infomap), com pesos de aresta iguais às contagens de transição, sem auto-transições e com semente fixa.

#### Scenario: Dois blocos
- **WHEN** o Infomap é aplicado à cadeia de dois blocos
- **THEN** resulta em 2 comunidades, cada uma igual a um dos blocos

#### Scenario: Reprodutibilidade
- **WHEN** o Infomap é aplicado duas vezes com a mesma semente
- **THEN** as duas partições são idênticas

### Requirement: Regimes por Leiden
O sistema SHALL particionar os estados maximizando a modularidade dirigida (algoritmo de Leiden), com pesos de aresta iguais às contagens de transição e com semente fixa.

#### Scenario: Dois blocos
- **WHEN** o Leiden é aplicado à cadeia de dois blocos
- **THEN** resulta em 2 comunidades, cada uma igual a um dos blocos

### Requirement: Validação do número de regimes
O sistema SHALL rejeitar k menor que 2 ou maior que o número de estados. Para PCCA+, SHALL também rejeitar k maior que 1 mais o número de autovalores reais em (0, 1) que não estejam a menos de 1e-6 de 1.

#### Scenario: Número de regimes insuficiente
- **WHEN** os regimes são pedidos com k = 1
- **THEN** o sistema retorna erro informando que são necessários pelo menos 2 regimes

#### Scenario: Mais regimes do que modos lentos
- **WHEN** os regimes por PCCA+ são pedidos com k maior que o número de modos lentos disponíveis
- **THEN** o sistema retorna erro informando o maior k possível
