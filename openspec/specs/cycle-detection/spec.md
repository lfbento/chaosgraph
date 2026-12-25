# cycle-detection Specification

## Purpose

Enumera os ciclos elementares de um grafo direcionado ponderado dentro de um limite de comprimento, ranqueia esses ciclos por peso e associa a cada um o trecho da trajetória que melhor o representa.

## Requirements

### Requirement: Ciclos fechados limitados
O sistema SHALL enumerar todos os ciclos fechados primitivos até o comprimento máximo informado: trechos que voltam ao estado inicial e não são repetições de um trecho menor, agrupando as rotações de um mesmo ciclo, cada um na forma canônica que começa pelo menor identificador de estado.

#### Scenario: Grafo completo em dois símbolos
- **WHEN** os ciclos até o comprimento 3 são enumerados no grafo dirigido completo sobre {0, 1}, com laços
- **THEN** são devolvidos exatamente 5 ciclos: (0), (1), (0, 1), (0, 0, 1) e (0, 1, 1)

#### Scenario: Grafo acíclico
- **WHEN** os ciclos são enumerados em um grafo com as arestas 0→1 e 1→2 apenas
- **THEN** nenhum ciclo é devolvido

### Requirement: Ranqueamento de ciclos
Para cada ciclo o sistema SHALL reportar a probabilidade (produto das probabilidades de suas arestas) e o fluxo esperado (probabilidade estacionária do estado inicial multiplicada pela probabilidade do ciclo), e SHALL ordenar os ciclos por fluxo esperado decrescente.

#### Scenario: Ordem por fluxo esperado
- **WHEN** os ciclos são ranqueados em uma rede com as arestas 0→1, 1→2, 1→0, 2→3 e 3→0, de probabilidades 1, 0.9, 0.1, 1 e 1
- **THEN** o ciclo (0, 1, 2, 3), de probabilidade 0.9, vem antes do ciclo (0, 1), de probabilidade 0.1

### Requirement: Candidatos a órbitas periódicas
Para cada ciclo, o sistema SHALL indicar como candidato a órbita periódica a janela da sequência de estados cujo itinerário coincide com o ciclo e cuja distância de retorno entre a amostra inicial e a amostra p passos à frente é a menor, reportando os pontos candidatos e essa distância.

#### Scenario: Órbita de período 2 do mapa logístico
- **WHEN** o candidato do ciclo (0, 1) é calculado sobre 1000000 amostras do mapa logístico com a partição em 0.5
- **THEN** os dois pontos candidatos diferem por menos de 0.001 de 0.904508 e 0.345492

#### Scenario: Ciclo sem ocorrência nos dados
- **WHEN** um ciclo do grafo não corresponde a nenhuma janela da sequência de estados
- **THEN** o ciclo é reportado sem candidato
