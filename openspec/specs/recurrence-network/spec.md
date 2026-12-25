# recurrence-network Specification

## Purpose

Constrói a rede de recorrência de uma trajetória — cada ponto do espaço de fase é um vértice, ligado aos pontos suficientemente próximos — e resume sua estrutura local, que reflete a geometria fina do atrator.

## Requirements

### Requirement: Construção da rede de recorrência
O sistema SHALL construir um grafo não dirigido em que cada ponto da trajetória (ou de sua versão subamostrada por um passo configurável) é um vértice, e dois vértices são vizinhos quando sua distância é no máximo ε, sem auto-conexões e sem pares afastados no tempo por até uma janela de Theiler configurável.

#### Scenario: Pontos em linha
- **WHEN** os pontos unidimensionais [0, 1, 5, 6] são usados com ε = 1.5 e janela de Theiler 0
- **THEN** as arestas são (0,1) e (2,3)

#### Scenario: Janela de Theiler
- **WHEN** os mesmos pontos são usados com janela de Theiler 1
- **THEN** nenhuma aresta é criada, porque os dois pares próximos são consecutivos no tempo

### Requirement: Escolha automática de ε
Quando ε não for informado, o sistema SHALL escolher o menor ε para o qual a densidade de arestas, descontada a janela de Theiler, atinja um alvo configurável (padrão 0.02).

#### Scenario: Densidade alvo
- **WHEN** ε é escolhido automaticamente para 4000 pontos da trajetória de Lorenz
- **THEN** a densidade de arestas da rede resultante fica entre 0.015 e 0.025

### Requirement: Perfil de agrupamento local
O sistema SHALL calcular, para cada vértice com pelo menos dois vizinhos, o coeficiente de agrupamento local (fração dos pares de vizinhos que também são vizinhos entre si), a transitividade global da rede e a lista dos vértices de maior agrupamento com seus instantes de tempo.

#### Scenario: Triângulo e caminho
- **WHEN** a rede é formada pelo triângulo (0,1,2) e pelo caminho (3,4,5)
- **THEN** os coeficientes locais são 1 para os vértices 0, 1 e 2, são 0 para o vértice 4 e são indefinidos para os vértices 3 e 5, que têm um único vizinho, e a transitividade global é 0.75

#### Scenario: Vértice com um único vizinho
- **WHEN** um vértice tem menos de dois vizinhos
- **THEN** seu coeficiente de agrupamento local é reportado como indefinido, com valor nulo no resultado

#### Scenario: Sistema de Lorenz
- **WHEN** o perfil é calculado para a trajetória de Lorenz com ε automático
- **THEN** o resultado traz um coeficiente por vértice, a transitividade global e a lista ordenada dos 20 vértices de maior agrupamento com seus instantes de tempo
