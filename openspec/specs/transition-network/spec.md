# transition-network Specification

## Purpose

Converte uma trajetória no espaço de fase em uma rede de transições: estados discretos, matriz estocástica, pesos, distribuição estacionária, espectro e diagnóstico de células que misturam ramos distintos do atrator.

## Requirements

### Requirement: Discretização em grade
Para séries incorporadas em até 3 dimensões, o sistema SHALL dividir a caixa envolvente dos dados em n divisões por eixo e criar um estado para cada caixa não vazia, com centróide igual à média dos pontos que ela contém.

#### Scenario: Duas regiões ocupadas
- **WHEN** 100 pontos em (0.1, 0.1) e 100 pontos em (0.9, 0.9) são discretizados com n = 2
- **THEN** são criados exatamente 2 estados, com centróides (0.1, 0.1) e (0.9, 0.9) e população 100 cada

### Requirement: Discretização por k-means
Em qualquer dimensão, o sistema SHALL dividir os pontos em K grupos por k-means com semente, criando um estado por grupo, com centróide igual ao centro do grupo e população igual à contagem de pontos.

#### Scenario: Duas nuvens separadas
- **WHEN** 100 pontos em (0, 0) e 100 pontos em (5, 5) são discretizados com K = 2
- **THEN** os dois grupos correspondem exatamente às duas nuvens e os centróides são (0, 0) e (5, 5)

### Requirement: Limite de dimensionalidade da grade
O sistema SHALL recusar a discretização em grade quando a dimensão de incorporação for maior que 3.

#### Scenario: Grade em quatro dimensões
- **WHEN** é pedida uma grade para uma série incorporada em 4 dimensões
- **THEN** o sistema retorna erro informando que a grade cresce como n^d e que a discretização por k-means deve ser usada

### Requirement: Matriz de transição
Dada a sequência de estados, o sistema SHALL contar as transições entre amostras separadas pela defasagem Δt e calcular P_ij como a fração das saídas de i que chegam a j, incluindo auto-transições. Cada linha de P SHALL somar 1.

#### Scenario: Contagem com defasagem 1
- **WHEN** a sequência de estados [0, 0, 1, 1, 1, 0] é usada com Δt = 1
- **THEN** as linhas de P são [1/2, 1/2] e [1/3, 2/3]

#### Scenario: Contagem com defasagem 2
- **WHEN** a mesma sequência é usada com Δt = 2
- **THEN** as linhas de P são [0, 1] e [1/2, 1/2]

### Requirement: Rede de ordem superior
Com ordem r maior que 1, o sistema SHALL tratar como estados os r-gramas consecutivos da sequência de estados e calcular a matriz de transição entre eles.

#### Scenario: Grafo de De Bruijn de ordem 2
- **WHEN** a sequência [0, 1, 0, 0, 1] é usada com r = 2 e Δt = 1
- **THEN** os estados são os 2-gramas (0,1), (1,0) e (0,0), e as transições (0,1)→(1,0), (1,0)→(0,0) e (0,0)→(0,1) têm probabilidade 1 cada

### Requirement: Distribuição estacionária e espectro
O sistema SHALL calcular a distribuição estacionária π (autovetor esquerdo dominante de P, com soma 1), os autovalores de P e as escalas de tempo implícitas −Δt·dt/ln λ dos autovalores reais λ em (0, 1).

#### Scenario: Medida invariante do mapa logístico
- **WHEN** π é calculada para 1000000 amostras do mapa logístico com grade de 20 caixas
- **THEN** cada π_j difere do valor teórico (2/π)·(arcsen √b − arcsen √a) da caixa [a, b] por menos de 0.01

#### Scenario: Modo lento em cadeia de dois blocos
- **WHEN** o espectro é calculado para uma cadeia de dois blocos de 5 estados, com probabilidade 0.98 de permanecer no próprio bloco, estimada a partir de 1000000 passos
- **THEN** o maior autovalor real menor que 1 é maior que 0.9 e a escala de tempo implícita correspondente é superior a 10 passos

### Requirement: Pesos de aresta por objetivo
O sistema SHALL atribuir pesos às arestas conforme o objetivo: −ln P_ij para rota mais provável, com ausência de aresta quando P_ij = 0, e o intervalo entre transições (Δt·dt) para tempo mínimo.

#### Scenario: Peso logarítmico
- **WHEN** os pesos de rota mais provável são calculados para uma aresta com P_ij = 0.5
- **THEN** o peso é ln 2, com erro menor que 1e-12, e não existe aresta onde P_ij = 0

#### Scenario: Peso de tempo
- **WHEN** os pesos de tempo mínimo são calculados com Δt = 5 e dt = 0.01
- **THEN** todas as arestas têm peso 0.05

### Requirement: Diagnóstico de células bipartidas
O sistema SHALL marcar como célula bipartida todo estado cujos pontos formam mais de um grupo quando ligados por pares a distância no máximo igual ao maior deslocamento observado entre amostras separadas por Δt, e SHALL listar como arestas de risco as arestas incidentes nesses estados.

#### Scenario: Dois ramos na mesma célula
- **WHEN** uma trajetória em duas dimensões visita um mesmo estado em dois grupos de pontos, separados por uma distância maior que o maior deslocamento entre amostras consecutivas, e passa por fora desse estado no intervalo
- **THEN** o estado é marcado como célula bipartida e as arestas que saem dele ou chegam a ele aparecem na lista de arestas de risco

#### Scenario: Estado compacto
- **WHEN** todos os pontos de um estado formam um único grupo
- **THEN** o estado não é marcado como célula bipartida
