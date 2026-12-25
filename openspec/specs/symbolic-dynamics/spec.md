# symbolic-dynamics Specification

## Purpose

Reduz uma série temporal a uma sequência de símbolos e a um grafo direcionado de transições permitidas, no qual os ciclos fechados são candidatos a órbitas periódicas instáveis.

## Requirements

### Requirement: Partição em símbolos
O sistema SHALL converter cada amostra em um símbolo conforme sua posição em relação a uma lista ordenada de limiares: valores abaixo do primeiro limiar recebem o símbolo 0, valores entre dois limiares recebem o símbolo seguinte, e assim por diante.

#### Scenario: Partição binária
- **WHEN** a série [0.1, 0.9, 0.4, 0.6] é particionada com o limiar 0.5
- **THEN** os símbolos são [0, 1, 0, 1]

#### Scenario: Limiares fora de ordem
- **WHEN** os limiares são informados fora de ordem crescente
- **THEN** o sistema retorna erro informando que os limiares devem ser estritamente crescentes

### Requirement: Grafo de transições permitidas
O sistema SHALL construir o grafo direcionado cujos vértices são os símbolos observados e cujas arestas são as transições observadas entre símbolos consecutivos, cada uma com contagem e probabilidade.

#### Scenario: Partição geradora do mapa logístico
- **WHEN** 1000000 amostras do mapa logístico são particionadas no limiar 0.5
- **THEN** o grafo é o grafo dirigido completo sobre {0, 1}, com laços, e cada probabilidade de transição é 0.5 com erro menor que 0.01

#### Scenario: Sequência periódica
- **WHEN** a sequência de símbolos é a repetição de "0011"
- **THEN** o grafo tem exatamente as quatro arestas 0→0, 0→1, 1→1 e 1→0

### Requirement: Ciclos por período mínimo
O sistema SHALL enumerar os ciclos elementares do grafo simbólico até um comprimento máximo, agrupando as rotações de um mesmo ciclo, e reportar quantos ciclos têm período mínimo 1, 2, e assim até o máximo.

#### Scenario: Contagem no mapa logístico
- **WHEN** os ciclos até o comprimento 4 são enumerados para o mapa logístico particionado em 0.5
- **THEN** as contagens por período mínimo, para os períodos 1, 2, 3 e 4, são 2, 1, 2 e 3

### Requirement: Correspondência com órbitas periódicas em partição geradora
Para cada ciclo, o sistema SHALL associar o candidato a órbita periódica calculado sobre a sequência de símbolos, de modo que, em uma partição geradora, cada ciclo de período mínimo p corresponda a uma órbita de período p do sistema.

#### Scenario: Órbitas do mapa logístico
- **WHEN** os candidatos dos ciclos até o comprimento 4 são calculados para 1000000 amostras do mapa logístico particionado em 0.5
- **THEN** cada ponto candidato fica a menos de 0.001 de um ponto de uma órbita periódica verdadeira do mapa

#### Scenario: Partição arbitrária
- **WHEN** os candidatos são calculados para uma partição qualquer
- **THEN** o resultado rotula todos os ciclos como "candidatos" e informa a distância de retorno de cada um, sem afirmar que uma órbita periódica instável foi encontrada
