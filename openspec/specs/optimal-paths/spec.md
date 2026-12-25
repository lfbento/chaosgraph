# optimal-paths Specification

## Purpose

Encontra as rotas ótimas entre uma origem e um destino na rede de transição: a rota mais provável, a de tempo mínimo e a decodificação mais provável de observações com ruído.

## Requirements

### Requirement: Caminho mais provável
Dados um conjunto de origem A e um conjunto de destino B, o sistema SHALL retornar a sequência de estados de A até B que maximiza o produto das probabilidades de transição, obtida como o caminho de menor custo com pesos −ln P_ij, junto com o custo e a probabilidade exp(−custo). Em caso de empate SHALL prevalecer a menor sequência de identificadores.

#### Scenario: Rota ótima em uma cadeia de quatro estados
- **WHEN** o caminho mais provável é pedido de A = {0} até B = {3} em uma rede com P(0→1) = 0.5, P(0→2) = 0.5, P(1→3) = 0.9 e P(2→3) = 0.8
- **THEN** o caminho é [0, 1, 3] e sua probabilidade é 0.45, com erro menor que 1e-12

#### Scenario: Destino inalcançável
- **WHEN** não existe sequência de arestas de A até B
- **THEN** o sistema retorna erro informando que o destino é inalcançável a partir da origem

### Requirement: Caminho de tempo mínimo
O sistema SHALL retornar o caminho de A até B com o menor número de arestas, e o tempo total igual ao número de arestas multiplicado pelo intervalo entre transições.

#### Scenario: Atalho de baixa probabilidade
- **WHEN** o caminho de tempo mínimo é pedido de {0} até {3} em uma rede com P(0→3) = 0.1, P(0→1) = 0.9, P(1→2) = 0.9 e P(2→3) = 0.9, com Δt = 1 e dt = 0.01
- **THEN** o caminho é [0, 3] com tempo total 0.01, enquanto o caminho mais provável é [0, 1, 2, 3]

### Requirement: Decodificação de Viterbi
Dada uma sequência de observações no espaço de estados, o sistema SHALL retornar a sequência de estados ocultos que maximiza a soma dos logaritmos das emissões gaussianas (média no centróide de cada estado, variância isotrópica estimada dos dados somada à variância do ruído informada) e das transições de P.

#### Scenario: Observações sem ruído
- **WHEN** as observações são os centróides dos estados de uma sequência de 1000 estados da rede
- **THEN** os estados decodificados são exatamente essa sequência

#### Scenario: Vantagem sobre a decisão sem memória
- **WHEN** 100000 observações gaussianas de desvio 1 e médias 0 e 1 são emitidas por uma cadeia persistente de 2 estados, com probabilidade 0.95 de permanecer no mesmo estado
- **THEN** a taxa de erro da decodificação de Viterbi é menor que a taxa de erro da classificação de cada observação pelo centróide mais próximo

### Requirement: Validação de origem e destino
O sistema SHALL rejeitar origem ou destino vazios, com identificadores de estado inexistentes, ou com interseção não vazia entre origem e destino.

#### Scenario: Origem e destino sobrepostos
- **WHEN** o caminho é pedido com A = {1, 2} e B = {2, 3}
- **THEN** o sistema retorna erro informando que origem e destino devem ser disjuntos
