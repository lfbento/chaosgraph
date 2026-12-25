# Tasks

## 1. Rede de referência e conjuntos de estados

- [x] 1.1 Implementar em `src/chaosgraph/action.py` `load_points` (trajetória de Lorenz e Hénon; incorporação por atraso do logístico), `build_study_network` (partição em grade e `build_network` com `lag` e `dt`, transiente padrão por sistema) e `nearest_states` (k estados mais próximos de uma ancoragem, com validação de dimensão e de k), e verificar com os testes "Rede do Lorenz" e "Vizinhança de um ponto" em `tests/test_action.py`

## 2. Métricas do par e famílias

- [x] 2.1 Implementar `PairMetrics` e `pair_metrics` em `action.py` na ordem caminho → fluxo reativo → taxa normalizada `k = F/π(A)` → lacuna `g = ln k + S*`, transformando entradas inválidas e degenerescências em par inválido com motivo, e verificar com os testes "Par numa cadeia de três estados", "Par sem caminho", "Par sem fluxo reativo", "Conjuntos sobrepostos" e "Identificador fora da rede"
- [x] 2.2 Implementar `targets_family` (fonte fixa e alvos amostrados sem reposição com semente) e `neighborhoods_family` (k estados mais próximos de duas ancoragens), e verificar com os testes "Família de alvos determinística" e "Família de bairros"
- [x] 2.3 Implementar o orquestrador `run_action_study` com as três famílias, incluindo a família de resoluções que reconstrói a rede por número de divisões a partir da mesma trajetória, e verificar com o teste "Família de resoluções"

## 3. Regressão e veredito

- [x] 3.1 Implementar `Regression` e `regress_pairs` (mínimos quadrados de ln k contra −S*, erro padrão da inclinação, resíduo RMS, R² e veredito pela regra inconclusivo/compatível/refutada), e verificar com os testes "Lei exata", "Taxa sem relação com a ação", "Inclinação diferente de um", "Pares insuficientes" e "Amplitude de ação insuficiente"

## 4. Comando, arquivos e documentação

- [x] 4.1 Implementar `write_pairs_csv` (linha por par, colunas do design, vazios para nulos) e `action_figure` (dispersão S* × ln k, reta ajustada, reta de referência de inclinação 1, veredito) em `report.py`, e verificar com os testes "Arquivos do estudo no logístico" e "Par inválido nos arquivos" em `tests/test_cli.py`
- [x] 4.2 Implementar o subcomando `chaosgraph action` em `cli.py` com `--system`, `--length`, `--dt`, `--transient`, `--seed`, `--lag`, `--divisions`, `--delay`, `--dim`, `--family`, `--source-state`, `--targets`, `--anchor-a`, `--anchor-b`, `--sizes`, `--neighborhood`, `--resolutions`, `--out`, validação por família e gravação somente após cálculo completo, e verificar com os testes "Estudo de alvos no logístico pela CLI", "Entrada inválida na CLI" e "Duas execuções iguais"
- [x] 4.3 Documentar o comando `action`, o significado de compatível/refutada/inconclusivo e a definição da taxa normalizada no README, e verificar executando o exemplo documentado como escrito

## 5. Benchmark e resultado

- [x] 5.1 Executar o benchmark de alvos no Lorenz (`uv run chaosgraph action --system lorenz --length 100000 --lag 20 --divisions 20 --family targets --source-state 239 --targets 40 --seed 0 --out saida-action-lorenz-alvos`) e registrar no README o veredito, a inclinação, o erro padrão e o resíduo RMS
- [x] 5.2 Executar os benchmarks de bairros e resoluções no Lorenz (`--family neighborhoods --anchor-a -8.485,-8.485,27 --anchor-b 8.485,8.485,27 --sizes 1,2,3,5,10,20,50,100`) e (`--family resolutions --anchor-a -8.485,-8.485,27 --anchor-b 8.485,8.485,27 --neighborhood 5 --resolutions 8,10,12,15,20,25`), e os de alvos no logístico (`--system logistic --length 50000 --lag 1 --divisions 10 --delay 1 --dim 2 --family targets --source-state 0 --targets 20`) e no Hénon (`--system henon --length 50000 --lag 5 --divisions 15 --family targets --source-state 0 --targets 20`), e registrar as tabelas de vereditos no README
- [x] 5.3 Escrever no README a leitura honesta dos resultados (o que inclinação 1 e resíduo ≤ 0,5 significam; o que uma refutação diz sobre o caminho mais provável versus competição de caminhos; e que o veredito é triagem descritiva), e verificar relendo os `results.json` de cada execução contra as tabelas

## 6. Verificação de integração

- [x] 6.1 Rodar a suíte completa (`uv run pytest tests/ -q`) e conferir a rastreabilidade de que cada `#### Scenario:` das specs tem um teste com o nome exato (`@scenario`), sem cenário órfão
- [x] 6.2 Rodar `openspec validate action-study --strict` e `uv run chaosgraph action --help`, confirmando que todos os checkboxes deste arquivo estão marcados

## Workflow follow-up

- Arquivar os changes pendentes (`chaos-graph-analysis-tool`, `precursor-study`, `action-study`) quando o usuário revisar e pedir.
- Se a lei for refutada, considerar uma próxima mudança com outra noção de ação (quase-potencial/capacidade de corte) ou ruído dinâmico; se compatível em alguma família, replicar em sistemas fora do ajuste.
