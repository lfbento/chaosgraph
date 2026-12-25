# action-study Specification

## Purpose

Mede a relação entre a taxa reativa de transição e a ação do caminho mais provável em redes de transição de sistemas de referência, testando por regressão a lei k ∝ exp(−S*) e emitindo veredito falsificável.

## Requirements

### Requirement: Rede de referência e conjuntos de estados
O sistema SHALL construir a rede de transição de um sistema de referência — Lorenz em três dimensões, Hénon em duas, logístico incorporado por atraso — a partir de comprimento, intervalo de amostragem, transiente, semente, divisões da grade e defasagem configuráveis, e SHALL selecionar conjuntos de estados por identificadores ou pelos k estados mais próximos de um ponto de ancoragem (distância euclidiana aos centróides).

#### Scenario: Rede do Lorenz
- **WHEN** a rede de estudo é construída para o Lorenz com 2000 amostras, 5 divisões, defasagem 10 e semente 0
- **THEN** os centróides têm 3 coordenadas, a rede tem pelo menos 2 estados e cada linha da matriz de transição soma 1

#### Scenario: Vizinhança de um ponto
- **WHEN** a rede tem dois estados com centróides em (0, 0) e em (5, 5) e se pedem os k = 1 estados mais próximos de (5, 5)
- **THEN** o estado devolvido é o de centróide (5, 5), e ancoragem com número errado de coordenadas ou k não positivo retorna erro nomeando o parâmetro

#### Scenario: Identificador fora da rede
- **WHEN** um par usa o identificador de estado 99 numa rede de 3 estados
- **THEN** o par é registrado como inválido, com motivo, sem interromper o estudo

### Requirement: Métricas do par (A, B)
Para cada par de conjuntos disjuntos A e B, o sistema SHALL calcular a ação S* como o custo do caminho mais provável de A a B (soma de −ln P), o número de passos, o fluxo reativo total da TPT, a taxa normalizada k = fluxo/π(A) e a lacuna g = ln k + S*. Pares sem caminho, com fluxo reativo nulo, com π(A) nulo ou com conjuntos sobrepostos SHALL ser registrados como inválidos com o motivo.

#### Scenario: Par numa cadeia de três estados
- **WHEN** as métricas são calculadas para A = {0} e B = {2} na cadeia com P = [[0.5, 0.5, 0], [0.25, 0.5, 0.25], [0, 0.5, 0.5]]
- **THEN** a ação é 2.0794415 com erro menor que 1e-6, o caminho tem 2 passos, o fluxo reativo é 0.0625 com erro menor que 1e-9, a taxa normalizada é 0.25 e a lacuna é 0.6931472 com erro menor que 1e-6

#### Scenario: Par sem caminho
- **WHEN** o par pede de A = {0} a B = {3} numa rede com dois blocos desconectados
- **THEN** o par é inválido, com motivo que menciona a inalcançabilidade

#### Scenario: Par sem fluxo reativo
- **WHEN** o par pede de A = {0} a B = {2} na cadeia com P = [[0, 1, 0], [0, 0.5, 0.5], [0, 0.5, 0.5]] e π(A) nulo
- **THEN** o par é inválido, com motivo que menciona a ausência de fluxo reativo

#### Scenario: Conjuntos sobrepostos
- **WHEN** o par tem A = {0} e B = {0}
- **THEN** o par é inválido, com motivo que menciona que origem e destino devem ser disjuntos

### Requirement: Famílias de pares
O sistema SHALL gerar famílias de pares (A, B) de três formas: alvos — uma fonte fixa e N estados-alvo amostrados sem reposição com semente, excluindo a fonte; bairros — para cada tamanho k, os k estados mais próximos de cada uma de duas ancoragens; resoluções — para cada número de divisões da lista, reconstrói a rede com a mesma trajetória e toma os k estados mais próximos de cada ancoragem.

#### Scenario: Família de alvos determinística
- **WHEN** a família de alvos é gerada numa rede de 6 estados com fonte no estado 2, 3 alvos e semente 0
- **THEN** são gerados 3 pares ([2], [t]) com alvos distintos diferentes de 2, duas gerações com a mesma semente são iguais, 5 alvos devolvem todos os outros estados, e 6 alvos retornam erro

#### Scenario: Família de bairros
- **WHEN** a família de bairros é gerada numa rede de quatro estados com centróides em 0, 1, 2 e 3, ancoragens em 0 e 3 e tamanhos 1 e 2
- **THEN** os pares são ({0}, {3}) e ({0, 1}, {2, 3})

#### Scenario: Família de resoluções
- **WHEN** o estudo de resoluções é executado para o logístico com 5000 amostras, divisões 8 e 12, ancoragens (0.2, 0.6) e (0.8, 0.4) e bairro de tamanho 1
- **THEN** são gerados 2 pares, um com divisões 8 e outro com divisões 12, cada um com um estado de origem e um de destino

### Requirement: Regressão e veredito
O sistema SHALL ajustar por mínimos quadrados ln k = a·(−S*) + b aos pares válidos, calcular o erro padrão de a, o resíduo RMS em nats e o R², e emitir veredito: inconclusivo se houver menos de 5 pares válidos ou amplitude de S* menor que 1; compatível se |a − 1| ≤ 2·erro-padrão + 1e-9 e resíduo RMS ≤ 0,5; refutada nos demais casos.

#### Scenario: Lei exata
- **WHEN** a regressão recebe os pares com S* = 1, 2, 3, 4, 5, 6, 7 e k = exp(0.7 − S*)
- **THEN** a inclinação é 1, o intercepto é 0.7, o resíduo RMS é 0 e o veredito é compatível

#### Scenario: Taxa sem relação com a ação
- **WHEN** a regressão recebe S* = 1, 2, 3, 4, 5, 6, 7 com k constante igual a 0.4
- **THEN** a inclinação é 0 e o veredito é refutada

#### Scenario: Inclinação diferente de um
- **WHEN** a regressão recebe S* = 1, 2, 3, 4, 5, 6, 7 com k = exp(1 − 0.5·S*)
- **THEN** a inclinação é 0.5 e o veredito é refutada

#### Scenario: Pares insuficientes
- **WHEN** a regressão recebe 4 pares válidos
- **THEN** o veredito é inconclusivo

#### Scenario: Amplitude de ação insuficiente
- **WHEN** a regressão recebe 6 pares com S* entre 5.0 e 5.5
- **THEN** o veredito é inconclusivo

### Requirement: Comando de estudo de ação
A CLI SHALL oferecer `chaosgraph action` com `--system` (lorenz, henon ou logistic), `--length`, `--dt`, `--transient`, `--seed`, `--lag`, `--divisions`, `--delay`, `--dim`, `--family` (targets, neighborhoods ou resolutions), as opções da família (`--source-state`, `--targets`, `--anchor-a`, `--anchor-b`, `--sizes`, `--neighborhood`, `--resolutions`) e `--out`. Entrada inválida SHALL terminar com código 2, mensagem em stderr e nenhum arquivo gravado.

#### Scenario: Estudo de alvos no logístico pela CLI
- **WHEN** o comando é executado para o logístico com 5000 amostras, defasagem 1, 6 divisões, atraso 1, dimensão 2, família de alvos com fonte no estado 0, 5 alvos e semente 0
- **THEN** o comando termina com código 0, e `results.json` traz 5 pares, a regressão com veredito, o `pairs.csv` com 6 linhas e `action.png` com tamanho maior que zero

#### Scenario: Entrada inválida na CLI
- **WHEN** a família de alvos é pedida sem `--source-state`
- **THEN** o comando termina com código 2, escreve a causa em stderr e não grava `results.json`

#### Scenario: Duas execuções iguais
- **WHEN** o mesmo estudo é executado duas vezes com a mesma semente
- **THEN** os dois arquivos `results.json` têm conteúdo idêntico

### Requirement: Arquivos de saída do estudo
Uma execução bem-sucedida SHALL gravar na pasta de saída `results.json` com o estudo, os pares, a regressão e o veredito, `pairs.csv` com uma linha por par (origens, destinos, divisões, número de estados, ação, passos, fluxo, taxa normalizada, lacuna, validade e motivo) e `action.png` com a dispersão de S* contra ln k, a reta ajustada e a reta de referência de inclinação 1. Valores indefinidos SHALL aparecer como nulo no JSON e campo vazio no CSV.

#### Scenario: Arquivos do estudo no logístico
- **WHEN** o estudo de alvos no logístico termina com sucesso
- **THEN** `results.json` é JSON válido sem NaN, `pairs.csv` tem o cabeçalho esperado e uma linha por par, e `action.png` tem tamanho maior que zero

#### Scenario: Par inválido nos arquivos
- **WHEN** um par inválido é gravado nos arquivos do estudo
- **THEN** ele aparece com validade falsa e motivo no JSON, e com os campos numéricos vazios no CSV
