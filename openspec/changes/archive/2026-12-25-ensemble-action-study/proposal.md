# Proposal

## Why

O estudo anterior (`action-study`) refutou `k ∝ exp(−S*)` por duas razões que a própria ferramenta apontou: as redes de primeira ordem testadas não passaram no teste de Chapman-Kolmogorov (não markovianas), e a lei usou a ação do caminho único `S*`, que ignora a multiplicidade de caminhos. A calibração exploratória mostra que a ação de ensemble corrige o segundo problema: a barreira de quase-potencial `B = min_caminhos max_i(−ln π_i) − min_{a∈A}(−ln π_a)`, construída do potencial `V = −ln π`, dá `ln k = a·(−B) + b` com inclinação 0,961 ± 0,037 no Lorenz (40 alvos) e 0,887 ± 0,140 no logístico — compatível pelo critério pré-registrado — e 0,877 ± 0,008 no Hénon — refutada; contra 0,086–0,412 do caminho único. A energia de Dirichlet do committor `E(q) = ½ Σ π_i P_ij (q_i − q_j)²` coincidiu com o fluxo reativo (razão 1,0000000): é a identidade variacional correta, mas igual à própria taxa; a barreira `B` é a quantidade preditiva independente. Redes de ordem 2 (r-gramas) reduzem os erros de Chapman-Kolmogorov, mas não passam na tolerância padrão (1,5) nos casos explorados. Este change formaliza as duas correções.

## What Changes

- Extensão do estudo `action`: construção da rede na ordem `r` (r-gramas, grafo de De Bruijn); validação de Chapman-Kolmogorov registrada no resultado; barreira de quase-potencial por par; energia de Dirichlet do committor por par; segunda regressão (quase-potencial) com o mesmo critério de veredito; `pairs.csv` com as novas colunas; figura com dois painéis (caminho único e quase-potencial).
- Novas opções no comando `action`: `--order` (padrão 1), `--ck-multiples` (padrão 5) e `--ck-tolerance` (padrão 1,5).
- README com o novo protocolo, o critério e os benchmarks (Lorenz, logístico, Hénon; ordens 1 e 2; vereditos de Chapman-Kolmogorov).

Fora de escopo: ruído dinâmico, varredura com parâmetro em rampa, outras ações de ensemble (ação de fluxo, entropia de caminhos), busca automática em grade por ordem/defasagem, derivação analítica da lei.

## Capabilities

### New Capabilities
- `ensemble-action-study`: rede de ordem superior, validação de Markov, barreira de quase-potencial como ação de ensemble, energia de Dirichlet do committor e regressão com veredito do princípio de ação.

### Modified Capabilities
- Nenhuma: os changes anteriores (`chaos-graph-analysis-tool`, `precursor-study`, `action-study`) ainda não foram arquivados, então `openspec/specs/` está vazio e não há specs para modificar. As extensões do comando `action` e dos arquivos de saída ficam especificadas dentro de `ensemble-action-study`; os campos e colunas antigos permanecem.

## Impact

- Código: `src/chaosgraph/action.py` (campos novos em `PairMetrics`, `quasipotential_barrier`, `dirichlet_energy`, `regressão` parametrizada, `markov_validation`, parâmetros `order`, `ck_multiples`, `ck_tolerance`); `src/chaosgraph/report.py` (colunas novas no CSV; figura de dois painéis); `src/chaosgraph/cli.py` (três opções novas no comando `action`).
- Testes: novos cenários em `tests/test_action.py` e `tests/test_cli.py`; o cabeçalho esperado do `pairs.csv` é atualizado.
- Dependências e dados: nenhuma nova dependência.
- Documentação: seção do estudo de ação no README com a barreira de quase-potencial, a validação de Markov e os novos benchmarks.
