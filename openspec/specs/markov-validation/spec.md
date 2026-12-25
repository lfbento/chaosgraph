# markov-validation Specification

## Purpose

Verifica se a rede de transição se comporta como uma cadeia de Markov, comparando a evolução prevista com a observada em defasagens múltiplas pelo teste de Chapman-Kolmogorov, com validação cruzada para descontar o ruído de amostragem.

## Requirements

### Requirement: Comparação entre previsto e observado
Para cada múltiplo k, de 2 até um limite configurável, o sistema SHALL estimar a matriz de transição P(Δt) em uma metade da trajetória, prever P(Δt)^k e comparar a previsão com as contagens de transições em k·Δt medidas na outra metade, repetindo o procedimento com as metades trocadas.

#### Scenario: Metades idênticas
- **WHEN** a sequência de estados é formada por duas metades idênticas
- **THEN** o erro calculado em cada direção da validação cruzada é o mesmo

#### Scenario: Rede de primeira ordem do sistema de Lorenz
- **WHEN** o teste é executado com k = 2 na rede de transição de Lorenz construída com 100000 amostras, grade de 20 divisões por eixo e Δt = 20 amostras
- **THEN** o erro fica acima de 2, e o veredito é "não markoviana"

### Requirement: Erro por qui-quadrado reduzido
O erro de cada defasagem SHALL ser a média, nas duas direções da validação cruzada, do qui-quadrado reduzido: a soma de (observado − esperado)²/esperado nas células com contagem esperada de pelo menos 5, dividida pelo total de graus de liberdade. Quando todas as linhas comparadas tiverem uma única célula possível, o erro SHALL ser 0. O sistema SHALL reportar também a distância de variação total média, ponderada por π, entre as linhas previstas e observadas.

#### Scenario: Cadeia markoviana
- **WHEN** o teste é executado até k = 5 em uma cadeia de dois blocos simulada com 1000000 passos
- **THEN** o erro fica abaixo de 1.5 em todas as defasagens

#### Scenario: Não markoviana em primeira ordem
- **WHEN** o teste é executado na sequência de estados formada pela repetição de "0011", com ordem 1
- **THEN** o erro em k = 2 fica acima de 100, e a distância de variação total é 0.5

#### Scenario: Linhas determinísticas
- **WHEN** a sequência de "0011" é testada com ordem 2
- **THEN** o erro em k = 2 é 0, porque cada 2-grama tem um único sucessor

### Requirement: Veredito e recomendação
O sistema SHALL emitir o veredito "markoviana" quando o erro ficar abaixo da tolerância (padrão 1.5) em todas as defasagens testadas. Caso contrário SHALL emitir "não markoviana", informando a primeira defasagem reprovada e recomendando aumentar Δt ou a ordem da rede.

#### Scenario: Veredito em ordem superior
- **WHEN** a sequência de "0011" é testada com ordem 2
- **THEN** o veredito é "markoviana"

#### Scenario: Recomendação de ajuste
- **WHEN** o veredito é "não markoviana"
- **THEN** o resultado informa a primeira defasagem reprovada e recomenda aumentar Δt ou a ordem r
