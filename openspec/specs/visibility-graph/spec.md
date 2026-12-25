# visibility-graph Specification

## Purpose

Mapeia uma série temporal univariada em grafos de visibilidade, natural e horizontal, sem reconstruir o espaço de fase, e extrai padrões: distribuição de graus, motifs e irreversibilidade temporal.

## Requirements

### Requirement: Construção dos grafos de visibilidade
O sistema SHALL construir o grafo de visibilidade natural (NVG) e o horizontal (HVG) de uma série: cada amostra é um vértice, e duas amostras i < j são vizinhas quando nenhuma intermediária bloqueia a visão — por ficar acima do segmento de reta entre i e j no NVG, ou por ficar acima de ambos os valores no HVG.

#### Scenario: Série que distingue NVG de HVG
- **WHEN** a série [0, 0.3, 0.35, 1] é mapeada
- **THEN** o NVG tem as arestas (0,1), (1,2), (2,3), (1,3) e (0,3), e o HVG tem apenas (0,1), (1,2) e (2,3)

#### Scenario: Amostras consecutivas
- **WHEN** uma série de valores distintos é mapeada
- **THEN** todo par de amostras consecutivas é vizinho nos dois grafos

### Requirement: Distribuição de graus
O sistema SHALL reportar a distribuição dos graus de cada grafo de visibilidade construído.

#### Scenario: HVG de uma série aleatória
- **WHEN** a distribuição de graus do HVG é calculada para 400000 valores uniformes independentes
- **THEN** as frequências dos graus 2 a 6 diferem por menos de 0.01 de (1/3)·(2/3)^(k−2)

### Requirement: Irreversibilidade temporal
O sistema SHALL medir a irreversibilidade como a divergência de Kullback-Leibler entre as distribuições dos graus de saída e de entrada do HVG dirigido, onde o grau de saída conta vizinhos posteriores e o de entrada conta vizinhos anteriores.

#### Scenario: Série reversível
- **WHEN** a medida é calculada para 400000 valores uniformes independentes
- **THEN** a divergência fica abaixo de 0.001

#### Scenario: Mapa logístico
- **WHEN** a medida é calculada para 400000 amostras do mapa logístico
- **THEN** a divergência fica acima de 0.3, e as frações de vértices com grau de saída 1 e com grau de entrada 1 são 0.667 e 0.333, com erro menor que 0.01

### Requirement: Perfil de motifs
O sistema SHALL computar o perfil de motifs de 4 vértices: para cada janela de 4 amostras consecutivas, a classe de isomorfismo do grafo de visibilidade induzido, com a frequência de cada classe.

#### Scenario: Série monotônica
- **WHEN** o perfil de motifs do HVG é calculado para uma série estritamente crescente
- **THEN** todas as janelas pertencem à mesma classe, o caminho, com frequência 1
