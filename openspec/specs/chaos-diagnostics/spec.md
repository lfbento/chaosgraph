# chaos-diagnostics Specification

## Purpose

Mede o caos determinístico na série temporal — o expoente de Lyapunov e sua estabilidade — e testa se os padrões encontrados nos grafos ultrapassam o que séries substitutas aleatórias produzem.

## Requirements

### Requirement: Expoente de Lyapunov pelo método de Rosenstein
O sistema SHALL estimar o maior expoente de Lyapunov a partir da série incorporada por atraso: para cada ponto, localiza o vizinho mais próximo fora de uma janela temporal, acompanha a média do logaritmo da divergência entre pares e ajusta uma reta na região em que essa média fica entre 25% e 75% do caminho entre o nível inicial e o patamar final.

#### Scenario: Sistema de Lorenz
- **WHEN** o expoente é estimado a partir da componente x de uma série de Lorenz com 100000 amostras e intervalo de amostragem 0.01, com o atraso e a dimensão estimados
- **THEN** a estimativa fica entre 0.75 e 1.0 (referência: 0.9056)

#### Scenario: Mapa logístico
- **WHEN** o expoente é estimado para 40000 amostras do mapa logístico, com atraso 1 e dimensão 1
- **THEN** a estimativa fica entre 0.62 e 0.78 (referência: ln 2 = 0.6931)

#### Scenario: Mapa de Hénon
- **WHEN** o expoente é estimado a partir da componente x do mapa de Hénon com 40000 amostras, atraso 1 e dimensão 2
- **THEN** a estimativa fica entre 0.35 e 0.48 (referência: 0.4192)

### Requirement: Ausência de crescimento exponencial
O sistema SHALL sinalizar ausência de região de crescimento exponencial quando a divergência média cresce menos de 2 unidades em logaritmo até o patamar, ou quando a região de ajuste tem menos de 5 pontos ou ajuste linear com R² menor que 0.98. Nesses casos SHALL reportar o expoente como não confiável.

#### Scenario: Ruído independente
- **WHEN** o expoente é estimado para 20000 valores uniformes independentes
- **THEN** o resultado é sinalizado como sem região de crescimento exponencial, e o expoente reportado é menor que 0.15

#### Scenario: Sinal periódico com ruído
- **WHEN** o expoente é estimado para uma senoide de período 50 amostras com ruído aditivo de desvio padrão 1e-3
- **THEN** o resultado é sinalizado como sem região de crescimento exponencial, e o expoente reportado é menor que 0.15

### Requirement: Estabilidade do expoente
O sistema SHALL recalcular o expoente em uma grade de atrasos e de dimensões informada, reportar mínimo, máximo, média e dispersão relativa (máximo menos mínimo dividido pela média), e considerar o expoente estável quando a dispersão relativa ficar abaixo de um limiar configurável (padrão 0.2).

#### Scenario: Grade no sistema de Lorenz
- **WHEN** a estabilidade é avaliada para a componente x de Lorenz com os atrasos 8, 17 e 34 e as dimensões 3, 4 e 5
- **THEN** a dispersão relativa é menor que 0.2 e o veredito é "estável"

### Requirement: Séries substitutas
O sistema SHALL gerar séries substitutas com semente, de dois tipos: embaralhada (permutação aleatória dos valores) e de fase aleatória (mesma distribuição de amplitudes e mesmo espectro de potência da série original).

#### Scenario: Substituta embaralhada
- **WHEN** uma substituta embaralhada é gerada para uma série
- **THEN** os valores ordenados são idênticos aos da série original e a ordem dos valores é diferente

#### Scenario: Substituta de fase aleatória
- **WHEN** uma substituta de fase aleatória é gerada para uma série autorregressiva de ordem 1 com coeficiente 0.8
- **THEN** seus valores ordenados são idênticos aos da série original e sua autocorrelação de lag 1 difere da original por menos de 0.05

### Requirement: Significância contra substitutas
Dada uma estatística calculada na série e em M substitutas de um tipo escolhido, o sistema SHALL reportar o escore padrão (valor observado menos a média das substitutas, dividido pelo desvio padrão) e o valor p unilateral (1 + número de substitutas com estatística maior ou igual à observada)/(M + 1).

#### Scenario: Definição da estatística
- **WHEN** a estatística vale 3.0 na série e as 9 substitutas têm média 1.0 e desvio padrão 0.5, todas abaixo de 3.0
- **THEN** o escore padrão é 4.0 e o valor p é 0.1

#### Scenario: Irreversibilidade do mapa logístico
- **WHEN** a irreversibilidade do grafo de visibilidade horizontal do mapa logístico é comparada com 199 substitutas de fase aleatória
- **THEN** o valor p é 0.005, o menor possível com 199 substitutas, e o escore padrão é maior que 5
