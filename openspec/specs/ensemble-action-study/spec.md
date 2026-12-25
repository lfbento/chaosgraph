# ensemble-action-study Specification

## Purpose

Estende o estudo de ação com rede de ordem superior validada por Chapman-Kolmogorov e com a ação de ensemble dada pela barreira de quase-potencial de −ln π, testando k ∝ exp(−B) e a consistência da energia de Dirichlet do committor.

## Requirements

### Requirement: Rede de ordem superior e validação de Chapman-Kolmogorov
O sistema SHALL construir a rede de estudo com ordem de r-gramas configurável (padrão 1), registrar a ordem no resultado e executar o teste de Chapman-Kolmogorov na rede, gravando veredito, erros por múltiplo e múltiplos testados; quando a série for curta demais para o teste, o veredito SHALL ser "indisponível" com motivo, sem interromper o estudo. Na família de resoluções, a validação SHALL ser registrada por resolução.

#### Scenario: Rede de ordem 2
- **WHEN** o estudo de alvos no logístico (5000 amostras, defasagem 1, 6 divisões, atraso 1, dimensão 2, fonte 0, 2 alvos, semente 0) é executado com ordem 2
- **THEN** `study.order` é 2 e cada par registra `network_states` igual a 36, contra 16 na ordem 1

#### Scenario: Validação de Markov registrada
- **WHEN** o estudo de alvos no logístico (5000 amostras, defasagem 1, 6 divisões, atraso 1, dimensão 2, fonte 0, 2 alvos, semente 0) é executado com ordem 1 e 5 múltiplos
- **THEN** `markov_validation` traz veredito "não markoviana", erros para 4 múltiplos e os múltiplos [2, 3, 4, 5]

#### Scenario: Validação indisponível
- **WHEN** o estudo é executado numa série curta demais para 5 múltiplos da defasagem (logístico com 50 amostras, defasagem 10, 2 divisões, fonte 0, 2 alvos)
- **THEN** `markov_validation` traz veredito "indisponível" com motivo e o estudo continua produzindo pares

#### Scenario: Ordem inválida
- **WHEN** a ordem pedida é 0
- **THEN** o sistema retorna erro que cita o parâmetro order

### Requirement: Barreira de quase-potencial
O sistema SHALL definir o potencial de cada estado como V_i = −ln π_i e a barreira de quase-potencial do par (A, B) como o menor, entre os caminhos direcionados de A a B na rede, do máximo de V_i ao longo do caminho, menos o mínimo de V_i em A. Estados com π_i nulo SHALL ser evitados nos caminhos; sem caminho, a barreira SHALL ser nula.

#### Scenario: Barreira numa cadeia com obstáculo
- **WHEN** a barreira é calculada na cadeia reversível em caminho 0–1–2–3–4 com π proporcional a [1, 1, 0.1, 1, 1] e P[i,j] = ½·min(1, π_j/π_i) entre vizinhos
- **THEN** a barreira de {0} a {1} é 0 e as de {0} a {2} e de {0} a {4} são ln 10 ≈ 2.302585 com erro menor que 1e-6

#### Scenario: Barreira sem caminho
- **WHEN** a barreira é calculada entre conjuntos em blocos desconectados da rede
- **THEN** a barreira é nula

### Requirement: Energia de Dirichlet do committor
Para cada par válido, o sistema SHALL registrar a energia de Dirichlet do committor progressivo, E(q) = ½ Σ_{i,j} π_i P_ij (q_i − q_j)², que SHALL coincidir com o fluxo reativo total quando o fluxo é positivo, com diferença relativa menor que 1e-9.

#### Scenario: Energia de Dirichlet na cadeia de três estados
- **WHEN** o par tem A = {0} e B = {2} na cadeia com P = [[0.5, 0.5, 0], [0.25, 0.5, 0.25], [0, 0.5, 0.5]]
- **THEN** a energia de Dirichlet é 0.0625 com erro menor que 1e-9, igual ao fluxo reativo

#### Scenario: Energia de Dirichlet com conjuntos
- **WHEN** o par tem A = {0, 1} e B = {2} na mesma cadeia
- **THEN** a energia de Dirichlet é 0.125 com erro menor que 1e-9, igual ao fluxo reativo

### Requirement: Regressão do quase-potencial e veredito
O sistema SHALL ajustar ln k = a·(−B) + b aos pares válidos com barreira definida, pelo mesmo critério do estudo de ação — inconclusivo se n < 5 ou amplitude de B < 1; compatível se |a − 1| ≤ 2·erro-padrão + 1e-9 e resíduo RMS ≤ 0,5; refutada caso contrário — e registrar `quasipotential_regression` com n, inclinação, intercepto, erro padrão, resíduo RMS, R², veredito e motivo, mantendo `regression` para o caminho único.

#### Scenario: Lei do quase-potencial exata
- **WHEN** a regressão do quase-potencial recebe pares com B = 1, 2, 3, 4, 5, 6, 7 e k = exp(0.4 − B)
- **THEN** a inclinação é 1, o intercepto é 0.4, o resíduo RMS é 0 e o veredito é compatível

#### Scenario: Sem relação com o quase-potencial
- **WHEN** a regressão do quase-potencial recebe B = 1, 2, 3, 4, 5, 6, 7 com k constante igual a 0.3
- **THEN** a inclinação é 0 e o veredito é refutada

#### Scenario: Pares insuficientes para o quase-potencial
- **WHEN** a regressão do quase-potencial recebe 4 pares válidos
- **THEN** o veredito é inconclusivo

#### Scenario: Amplitude de barreira insuficiente
- **WHEN** a regressão do quase-potencial recebe 6 pares com B entre 2.0 e 2.5
- **THEN** o veredito é inconclusivo

### Requirement: Comando action estendido e arquivos
A CLI `action` SHALL aceitar `--order` (padrão 1), `--ck-multiples` (padrão 5) e `--ck-tolerance` (padrão 1,5) e gravar `results.json` com `study.order`, `markov_validation`, `quasipotential_regression` e, por par, `quasipotential_barrier` e `dirichlet_energy`; `pairs.csv` SHALL trazer as colunas `quasipotential_barrier` e `dirichlet_energy`, e `action.png` SHALL mostrar os dois ajustes.

#### Scenario: Estudo com ordem 2 pela CLI
- **WHEN** o estudo de alvos no logístico (5000 amostras, defasagem 1, 6 divisões, atraso 1, dimensão 2, fonte 0, 2 alvos, semente 0) é executado com `--order 2`
- **THEN** o comando termina com código 0, `results.json` traz `study.order` igual a 2, `markov_validation`, `quasipotential_regression` e pares com `quasipotential_barrier` e `dirichlet_energy`, `pairs.csv` traz as colunas novas e `action.png` tem tamanho maior que zero

#### Scenario: Ordem inválida na CLI
- **WHEN** o comando é executado com `--order 0`
- **THEN** termina com código 2, escreve a causa em stderr e não grava `results.json`

#### Scenario: Duas execuções iguais com ordem 2
- **WHEN** o estudo com ordem 2 é executado duas vezes com a mesma semente
- **THEN** os dois arquivos `results.json` têm conteúdo idêntico

#### Scenario: Par inválido nos campos novos
- **WHEN** um par inválido é gravado nos arquivos do estudo
- **THEN** `quasipotential_barrier` e `dirichlet_energy` são nulos no JSON e campos vazios no CSV
