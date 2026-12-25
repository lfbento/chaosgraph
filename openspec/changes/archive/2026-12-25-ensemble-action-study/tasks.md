# Tasks

## 1. Rede de ordem superior e validação de Chapman-Kolmogorov

- [x] 1.1 Adicionar `order` (inteiro positivo, padrão 1) a `build_study_network` e `run_action_study` em `action.py`, passando-o a `build_network` (inclusive nas redes reconstruídas da família de resoluções) e registrando `study.order`; implementar o registro de Chapman-Kolmogorov em `markov_validation` (objeto com veredito, erros, múltiplos, variação total e tolerância para alvos/bairros; lista com `divisions` para resoluções; `indisponível` com motivo quando a série for curta; validar `ck_multiples ≥ 2` e `ck_tolerance > 0` antes do teste), e verificar com os testes "Rede de ordem 2", "Validação de Markov registrada", "Validação indisponível" e "Ordem inválida" em `tests/test_action.py`

## 2. Barreira de quase-potencial e energia de Dirichlet

- [x] 2.1 Implementar `quasipotential_barrier(network, sources, targets)` (potencial V = −ln π; Dijkstra de minimax a partir de A sobre arestas com P > 0, evitando π = 0; referência = menor V em A; barreira = mínimo sobre B; `None` sem caminho) e preencher `quasipotential_barrier` nos `PairMetrics`, e verificar com os testes "Barreira numa cadeia com obstáculo" e "Barreira sem caminho" em `tests/test_action.py`
- [x] 2.2 Calcular de forma esparsa a energia de Dirichlet do committor progressivo, E(q) = ½ Σ_{(i,j): P_ij>0} π_i P_ij (q_i − q_j)², registrá-la nos `PairMetrics` (`dirichlet_energy`, nula em pares inválidos) e verificar com os testes "Energia de Dirichlet na cadeia de três estados" e "Energia de Dirichlet com conjuntos"

## 3. Regressão do quase-potencial

- [x] 3.1 Parametrizar `regress_pairs(metrics, value="action")` para usar o atributo indicado (mantendo o padrão do caminho único), calcular `quasipotential_regression` em `run_action_study` com o mesmo critério de veredito e registrar n, inclinação, intercepto, erro padrão, resíduo RMS, R², veredito e motivo, e verificar com os testes "Lei do quase-potencial exata", "Sem relação com o quase-potencial", "Pares insuficientes para o quase-potencial" e "Amplitude de barreira insuficiente"

## 4. CLI, arquivos, figura e documentação

- [x] 4.1 Atualizar `report.py`: acrescentar `quasipotential_barrier` e `dirichlet_energy` a `PAIR_COLUMNS` e `write_pairs_csv` (nulo → campo vazio) e desenhar `action.png` com dois painéis (caminho único e quase-potencial, cada um com ajuste, reta de referência de inclinação 1 e veredito), e verificar com os testes "Par inválido nos campos novos" e "Estudo com ordem 2 pela CLI" em `tests/test_cli.py`
- [x] 4.2 Adicionar `--order` (padrão 1), `--ck-multiples` (padrão 5) e `--ck-tolerance` (padrão 1,5) ao comando `action` em `cli.py`, repassando ao estudo, e atualizar o cabeçalho esperado do `pairs.csv` no teste existente, e verificar com os testes "Estudo com ordem 2 pela CLI", "Ordem inválida na CLI" e "Duas execuções iguais com ordem 2"
- [x] 4.3 Documentar no README o `--order`, a validação de Markov, a definição da barreira de quase-potencial, a energia de Dirichlet, o critério do veredito e as colunas novas, e verificar executando o exemplo documentado como escrito

## 5. Benchmark e resultado

- [x] 5.1 Reexecutar os benchmarks de alvos no Lorenz (`saida-action-lorenz-alvos`), no logístico (`saida-action-logistic-alvos`) e no Hénon (`saida-action-henon-alvos`) com o código novo e registrar no README a tabela do quase-potencial (n, intervalo de B, inclinação com erro padrão, resíduo RMS, R², veredito) e o veredito de Chapman-Kolmogorov de cada rede
- [x] 5.2 Executar os benchmarks de ordem 2 (Lorenz alvos com `--order 2` e fonte escolhida como o estado de ordem 2 de maior π cujo primeiro componente é 239; logístico alvos com `--order 2`), os de bairros no Lorenz e os de resoluções no Lorenz (com `markov_validation` por divisão), e registrar as tabelas de veredito e de CK no README
- [x] 5.3 Escrever no README a leitura honesta (compatível em Lorenz/logístico e refutada no Hénon; o caminho único x quase-potencial na mesma tabela; CK não passa na tolerância padrão nem com ordem 2; resultados exploratórios por terem sido calibrados nos mesmos dados) e verificar relendo os `results.json` contra as tabelas

## 6. Verificação de integração

- [x] 6.1 Rodar a suíte completa (`uv run pytest tests/ -q`) e conferir a rastreabilidade de que cada `#### Scenario:` das specs tem um teste com o nome exato (`@scenario`), sem cenário órfão
- [x] 6.2 Rodar `openspec validate ensemble-action-study --strict` e `uv run chaosgraph action --help`, confirmando que todos os checkboxes deste arquivo estão marcados

## Workflow follow-up

- Arquivar os changes pendentes (`chaos-graph-analysis-tool`, `precursor-study`, `action-study`, `ensemble-action-study`) quando o usuário revisar e pedir.
- Se o quase-potencial for compatível, planejar replicação fora da amostra (outros sistemas/parâmetros) e uma medida de erro para o prefator; se refutado, testar outras ações de ensemble (fluxo, entropia de caminhos).
