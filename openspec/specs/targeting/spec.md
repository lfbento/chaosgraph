# targeting Specification

## Purpose

Planeja uma órbita sombra: uma sequência de trechos da própria trajetória, emendados em pontos de recorrência por perturbações pequenas, que leva o sistema do estado atual até a vizinhança de um alvo em menos passos.

## Requirements

### Requirement: Grafo de recorrências
Dada uma trajetória em tempo discreto e um raio ε, o sistema SHALL construir o grafo dirigido em que cada amostra é um vértice e existe a aresta i → j quando, um passo após a amostra i, o estado fica a uma distância no máximo ε da amostra j. O peso da aresta SHALL ser essa distância, ou seja, a perturbação necessária para passar de i para j.

#### Scenario: Arestas por vizinhança
- **WHEN** a trajetória é [(0, 0), (1, 0), (2, 0), (1.005, 0)] e ε = 0.01
- **THEN** as arestas são 0→1, 0→3, 1→2, 2→1 e 2→3, com pesos 0, 0.005, 0, 0.005 e 0

#### Scenario: Última amostra
- **WHEN** o grafo é construído
- **THEN** a última amostra não tem arestas de saída, porque não há um passo seguinte

### Requirement: Órbita sombra
Dado um ponto de partida, um ponto-alvo e um raio de alvo, o sistema SHALL encontrar o caminho com o menor número de arestas do vértice mais próximo do ponto de partida até qualquer vértice dentro do raio do alvo e, em caso de empate no número de passos, o de menor perturbação total. A órbita sombra SHALL ser devolvida como a sequência de trechos consecutivos da trajetória original, com o tamanho de cada salto nas emendas.

#### Scenario: Desempate pela perturbação
- **WHEN** a trajetória é [(0, 0), (0.005, 0), (5, 5), (6, 6), (7, 7), (0.004, 0), (0.016, 0), (0.010, 0), (0.029, 0), (8, 8), (0.020, 0)], com ε = 0.01, partida na amostra 0 e alvo (0.020, 0) com raio 0.001
- **THEN** a órbita sombra tem 2 passos e usa as arestas 0→5 e 5→10, com saltos 0.001 e 0.004, em vez da rota alternativa 0→7→10, de perturbação total maior

#### Scenario: Atalho no mapa de Hénon
- **WHEN** a órbita sombra é pedida a partir da amostra 0 até a vizinhança de raio 0.01 de uma amostra do meio de uma trajetória de Hénon com 100000 amostras, com ε = 0.002
- **THEN** ela termina a menos de 0.01 do alvo, usa menos de 40 passos, todo salto é no máximo 0.002 e o número de passos não é maior que o da primeira passagem natural da trajetória pela vizinhança do alvo

#### Scenario: Alvo inalcançável
- **WHEN** nenhum vértice da vizinhança do alvo é alcançável a partir da partida
- **THEN** o sistema retorna erro informando que o alvo não é alcançável

### Requirement: Validação dos pontos de partida e de alvo
O sistema SHALL rejeitar raios não positivos (o raio ε e o raio do alvo), e SHALL rejeitar um raio de alvo que não contém nenhuma amostra da trajetória.

#### Scenario: Alvo fora da trajetória
- **WHEN** o raio do alvo não contém nenhuma amostra da trajetória
- **THEN** o sistema retorna erro informando que o alvo está fora da região amostrada
