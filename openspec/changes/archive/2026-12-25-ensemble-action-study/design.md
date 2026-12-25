# Design

## Context

A motivação está em `proposal.md` (corrigir as duas causas apontadas pelo action-study: rede não validada e ação de caminho único) e o contrato observável em `specs/ensemble-action-study/spec.md`. O que já existe: `action.py` (rede de estudo, famílias, `pair_metrics`, `regress_pairs`, `run_action_study`), `network.build_network(order=r)` (r-gramas), `validation.chapman_kolmogorov`, `tpt.reactive_flux`, `paths.most_probable_path`, `report` e `cli`. Como nos changes anteriores, `openspec/specs/` está vazio (changes anteriores não arquivados) e a capacidade nova é autossuficiente; chaves e colunas antigas dos resultados são preservadas.

## Goals / Non-Goals

**Goals:**
- Registrar a validação de Chapman-Kolmogorov da rede usada e permitir rede de ordem r sem quebrar o estudo de ação.
- Substituir a ação de caminho único pela barreira de quase-potencial `B` como objeto de ensemble no teste da lei `k ∝ exp(−ação)` e comparar os dois ajustes pelo mesmo critério.
- Registrar a energia de Dirichlet do committor como verificação de consistência variacional.
- Atualizar CLI, CSV e figura; rodar benchmarks e documentar.

**Non-Goals:**
- Outras ações de ensemble (ação de fluxo, entropia de caminhos), ruído dinâmico, rampa, busca automática em grade de (ordem, defasagem) e derivação analítica.

## Decisions

### D1. Ordem da rede e validação de Chapman-Kolmogorov

- `order` (inteiro positivo, padrão 1) é validado com `_positive_int(order, "order", "ordem da rede")` e passado a `build_network(partition, lag=lag, order=order, dt=dt)`. Estados passam a ser r-gramas (`network.components` com forma `(n_estados, order)`); para a família de resoluções cada rede reconstruída usa a mesma ordem.
- Depois de construir a rede (ou cada rede, em resoluções), roda-se `chapman_kolmogorov(network, max_multiple=ck_multiples, tolerance=ck_tolerance)`:
  - `ck_multiples` inteiro ≥ 2 (padrão 5) e `ck_tolerance` número positivo (padrão 1,5) são validados antes, para que um erro de configuração não seja confundido com série curta;
  - registro: `{"verdict", "errors", "lags", "total_variation", "tolerance", "first_failed_lag"}`;
  - se `chapman_kolmogorov` levantar `InputError` por série curta demais, o registro vira `{"verdict": "indisponível", "errors": None, "lags": [], "reason": str(error)}` e o estudo continua.
- Para `targets` e `neighborhoods`, `results["markov_validation"]` é o objeto; para `resolutions`, é uma lista de objetos, cada um com `"divisions"`. Isso evita escolher arbitrariamente qual resolução representa a família.

Calibração (rede logística, 5000 amostras, semente 0, atraso 1, dimensão 2, 6 divisões, defasagem 1):

| ordem | estados | CK (`max_multiple=5`) | erros |
| ---: | ---: | --- | :--- |
| 1 | 16 | não markoviana | [2.425, 4.228, 3.498, 2.161] |
| 2 | 36 | não markoviana | [3.353, 2.813, 2.682, 1.819] |

No Lorenz (100000 amostras, divisões 20, defasagem 20): ordem 1, 754 estados, erros ~8–17; ordem 2 com 10 divisões reduziu de ~22–35 para ~14–19; em nenhum par (ordem 1/2, lag 10/20/40, divisões 4–10) o teste passou na tolerância 1,5. O estudo registra o veredito seja qual for — não esconde que a rede de grade não é markoviana a essa resolução.

### D2. Barreira de quase-potencial (ação de ensemble)

Definição:
- potencial por estado `V_i = −ln π_i` para `π_i > 0`; estados com `π_i = 0` recebem `V = +∞` e são evitados nos caminhos.
- para o par (A, B): `B = min_{caminhos direcionados γ: A→B} (max_{i∈γ} V_i) − min_{a∈A} V_a`.

Implementação: Dijkstra de minimax a partir de todos os estados de A (fila de prioridade com `(custo, estado)`, relaxação `custo' = max(custo, V_v)` sobre arestas com `P_uv > 0`; empate pela ordem de identificador). A referência é o menor `V` em A — o estado mais provável de A, como manda a convenção de barreira de quase-potencial (a "Fonte" é o fundo do poço; alternativa descartada: usar a média de V em A ou a massa π(A), que não tem interpretação de energia). Para conjunto B, a barreira é o mínimo entre os estados de B alcançáveis; se nenhum for alcançável ou a referência for infinita, `None`.

Por que esta é a "ação de ensemble": depende do potencial global `−ln π` e da conectividade (o passo de sela), não do produto de probabilidades de um caminho específico; é o objeto análogo ao quase-potencial de Freidlin–Wentzell para a lei `k ∝ exp(−B)`.

Calibração (mesmo critério pré-registrado do action-study: `|a−1| ≤ 2·erro-padrão + 1e-9` e resíduo RMS ≤ 0,5; n ≥ 5; amplitude ≥ 1):

| Estudo | n | intervalo de B | inclinação (erro-padrão) | resíduo RMS | veredito |
| :--- | ---: | :--- | :--- | ---: | :--- |
| Lorenz, 40 alvos (fonte 239) | 40 | 0–2,31 | 0,961 (0,037) | 0,164 | compatível |
| Logístico, todos os 27 alvos (fonte 0) | 27 | 0,84–2,10 | 0,887 (0,140) | 0,252 | compatível |
| Hénon, todos os 70 alvos (fonte 0) | 70 | 0–5,39 | 0,877 (0,008) | 0,075 | refutada |

Comparação com o caminho único (mesmos dados, inclinações da proposta): 0,086, 0,237 e 0,412 — todos refutados. O quase-potencial melhora muito a predição; o Hénon é refutado porque a inclinação 0,877 tem erro-padrão minúsculo (70 pares, resíduo 0,075) — desvio sistemático de 1. Os limiares não foram ajustados para B (vieram do action-study); mesmo assim, a calibração usou os mesmos dados dos benchmarks, então os resultados são exploratórios e precisam de replicação fora da amostra (o README dirá isso). Números exatos de brinquedo (cadeia reversível em caminho `0–1–2–3–4` com π ∝ [1, 1, 0,1, 1, 1] e `P[i,j] = ½·min(1, π_j/π_i)` para vizinhos): `π = [0,243902, …]`, barreiras: 0→1 = 0; 0→2 = 0→4 = ln 10 = 2,302585.

### D3. Energia de Dirichlet do committor

`E(q) = ½ Σ_{i,j} π_i P_ij (q_i − q_j)²`, com `q` o committor progressivo devolvido por `reactive_flux`. Calculada de forma esparsa sobre as entradas não nulas de P: `½ Σ_{(i,j): P_ij>0} π_i P_ij (q_i − q_j)²` (evita matriz densa em redes de ordem 2 com milhares de estados).

Verificação de calibração: `E(q) = flux.rate` exatamente (cadeia de 3 estados: 0,0625; conjunto A={0,1}: 0,125; cadeia aleatória de 6 estados, razão 1,0000000000000009; Lorenz, 12 alvos, razão 1,000). Como é identidade algébrica (harmonicidade de `q` fora de A∪B), serve de checagem de consistência, não de lei; o teste da lei é sobre `B`. Pares inválidos recebem `dirichlet_energy = None`.

### D4. Regressão parametrizada e veredito

`regress_pairs(metrics, value="action")` passa a aceitar o nome do atributo: filtra pares `valid` com `normalized_rate > 0` finito e o atributo finito; usa a mesma regressão (mínimos quadrados de `ln k` contra `−valor`, erro padrão da inclinação, resíduo RMS, R²) e o mesmo veredito: `inconclusivo` se n < 5 ou amplitude do valor < 1; `compatível` se `|a − 1| ≤ 2·se + 1e-9` e resíduo RMS ≤ 0,5; `refutada` caso contrário. A chamada antiga `regress_pairs(metrics)` continua representando o caminho único (`regression`). O resultado ganha `quasipotential_regression` (mesma estrutura de `regression`, com `n`, inclinação, intercepto, erro padrão, resíduo RMS, R², veredito e motivo).

Os cenários sintéticos usam `PairMetrics` com `quasipotential_barrier` preenchido e `normalized_rate = k`.

### D5. Saídas, CLI e figura

- `action.py`:
  - `PairMetrics` ganha `quasipotential_barrier: float | None = None` e `dirichlet_energy: float | None = None` (defaults no fim, compatível com testes e chamadas existentes);
  - `quasipotential_barrier(network, sources, targets) -> float | None` (D2);
  - `pair_metrics` preenche `quasipotential_barrier` e `dirichlet_energy` nos pares válidos; pares inválidos ficam com ambos nulos;
  - `run_action_study(..., order=1, ck_multiples=5, ck_tolerance=1.5)`: valida `order`, `ck_multiples` (inteiro ≥ 2) e `ck_tolerance` (positivo); passa `order` a `build_network`; grava `markov_validation` (objeto ou lista, D1), `quasipotential_regression` (D4) e, em `study`, os campos `order`, `ck_multiples`, `ck_tolerance`; os pares passam a trazer `quasipotential_barrier` e `dirichlet_energy`.
- `report.py`: `PAIR_COLUMNS` passa a ser `sources, targets, divisions, network_states, action, steps, rate, normalized_rate, gap, quasipotential_barrier, dirichlet_energy, valid, reason`; `write_pairs_csv` preenche as duas novas colunas (nulo → campo vazio). `action_figure` passa a dois painéis: à esquerda `S* × ln k` com o ajuste de `regression`; à direita `B × ln k` com o ajuste de `quasipotential_regression`; cada painel com reta ajustada, reta de referência de inclinação 1 e veredito no título; sem pares válidos → "sem pares válidos".
- `cli.py`: `action` ganha `--order` (int, padrão 1), `--ck-multiples` (int, padrão 5) e `--ck-tolerance` (float, padrão 1,5), repassados a `run_action_study`. Nada é gravado se a validação de parâmetros falhar.
- O teste existente do cabeçalho do CSV (em `tests/test_cli.py`) é atualizado para o novo `PAIR_COLUMNS`.

### D6. Benchmarks a executar após a implementação

- Lorenz alvos (ordem 1): mesmo comando do action-study; registrar `quasipotential_regression` e `markov_validation`.
- Lorenz alvos ordem 2: escolher o estado de origem da rede de ordem 2 cujo primeiro componente é 239 (maior π entre os que começam com 239) e rodar com `--order 2`; registrar CK e regressão.
- Lorenz bairros e resoluções: mesmos comandos; em resoluções, `markov_validation` vira lista por divisão.
- Logístico alvos e Hénon alvos: mesmos comandos; registrar CK e regressão do quase-potencial.
- README: nova subseção "Ação de ensemble: barreira de quase-potencial" com definição, critério, tabela comparando caminho único × quase-potencial e a coluna de CK; leitura honesta (compatível em Lorenz/logístico, refutada no Hénon; CK não passa na tolerância padrão; resultados exploratórios por terem sido calibrados nos mesmos dados).

## Risks / Trade-offs

- **[CK não passa em tolerância 1,5 nem com ordem 2]** → o estudo registra o veredito e os erros; o README deixa claro que as taxas/TPT são aproximações de uma rede não markoviana. Não se esconde nem se afrouxa a tolerância nos benchmarks.
- **[Resultado compatível foi obtido com os mesmos dados da calibração]** → replicação fora da amostra (novos sistemas/alvos) fica como próximo passo; o README chama o resultado de exploratório.
- **[Hénon refutado com inclinação 0,877]** → é resultado; hipóteses alternativas de prefator/forma de B ficam para outra mudança.
- **[Barreira sensível à cauda de π]** → estados raros têm V alto; com séries longas (100000 amostras) e grade finita o efeito é limitado; estados com π = 0 são evitados; o painel e o CSV expõem os valores por par.
- **[Custo em ordem 2]** → número de estados cresce com os pares de células observados; committor/Dijkstra esparsos e energia calculada sobre nnz; o benchmark usa 100000 amostras no Lorenz.
- **[Mudança no cabeçalho do CSV quebra consumidores antigos]** → atualização do teste e do README; colunas antigas preservadas na mesma ordem.

## Migration Plan

Nenhuma migração de dados: chaves antigas de `results.json` e colunas antigas do CSV permanecem; chaves/colunas novas são acrescentadas. Rollback: remover os campos/colunas novos e os três parâmetros de CLI.

## Open Questions

Nenhuma bloqueante. Outras ações de ensemble, ruído e replicação fora da amostra ficam para propostas futuras.
