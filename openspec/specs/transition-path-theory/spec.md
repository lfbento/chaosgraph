# transition-path-theory Specification

## Purpose

Descreve como o sistema transita de um conjunto de origem A até um conjunto de destino B pela Teoria de Caminhos de Transição: committors, fluxo reativo e corredores dominantes.

## Requirements

### Requirement: Committors progressivo e regressivo
O sistema SHALL calcular o committor progressivo q⁺ (probabilidade de alcançar B antes de voltar a A) com q⁺ = 0 em A e q⁺ = 1 em B, e o committor regressivo q⁻ (probabilidade de ter vindo de A mais recentemente do que de B) na cadeia invertida no tempo, com q⁻ = 1 em A e q⁻ = 0 em B.

#### Scenario: Cadeia de quatro estados
- **WHEN** os committors são calculados para A = {0} e B = {3} em uma cadeia com P(0→1) = 1, P(1→2) = 0.9, P(1→0) = 0.1, P(2→3) = 0.9, P(2→1) = 0.1 e P(3→2) = 1
- **THEN** q⁺ = [0, 0.8901099, 0.9890101, 1] e q⁻ = [1, 0.1098901, 0.0109890, 0], com erro menor que 1e-6

#### Scenario: Destino inalcançável
- **WHEN** existe um estado fora de A e B de onde B não pode ser alcançado
- **THEN** o sistema retorna erro listando esses estados

### Requirement: Fluxo reativo
O sistema SHALL calcular o fluxo de trajetórias reativas em cada aresta como f_ij = π_i · q⁻_i · P_ij · q⁺_j, o fluxo líquido f⁺_ij = max(f_ij − f_ji, 0) e a taxa reativa como a soma dos fluxos que saem de A.

#### Scenario: Conservação do fluxo
- **WHEN** o fluxo reativo é calculado para a cadeia de quatro estados do cenário anterior
- **THEN** o fluxo líquido nas arestas 0→1, 1→2 e 2→3 é o mesmo nas três, igual a 0.0048912 com erro menor que 1e-6, e é nulo nas arestas 1→0 e 2→1

#### Scenario: Auto-transições excluídas
- **WHEN** o fluxo reativo é calculado em uma rede com auto-transições
- **THEN** nenhuma auto-transição recebe fluxo

### Requirement: Corredores dominantes
O sistema SHALL decompor o fluxo reativo em corredores: repetidamente extrai o caminho de A até B de maior gargalo (capacidade igual ao menor fluxo ao longo do caminho), subtrai essa capacidade das arestas do caminho e remove as arestas esgotadas, até não restar caminho com fluxo positivo. Os corredores SHALL ser devolvidos em ordem decrescente de capacidade, com a fração do fluxo total coberta.

#### Scenario: Duas rotas paralelas
- **WHEN** a decomposição é aplicada a uma rede com P(a→x) = 0.6, P(a→y) = 0.4, P(x→b) = 1, P(y→b) = 1 e P(b→a) = 1, com A = {a} e B = {b}
- **THEN** são devolvidos dois corredores, [a, x, b] com capacidade 0.2 e [a, y, b] com capacidade 0.133333, nessa ordem, e a fração coberta é 1

#### Scenario: Fluxo concentrado em um corredor
- **WHEN** existe um único caminho de A até B
- **THEN** a decomposição devolve exatamente esse caminho, com capacidade igual à taxa reativa

### Requirement: Validação dos conjuntos de transição
O sistema SHALL rejeitar conjuntos A ou B vazios, com estados inexistentes, ou com interseção não vazia.

#### Scenario: Conjuntos vazios
- **WHEN** a análise é pedida com B vazio
- **THEN** o sistema retorna erro informando que o conjunto de destino é obrigatório
