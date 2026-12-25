# Proposal

## Why

O documento `teoria_do_caos_e_teoria_dos_grafos.md` propõe trocar a pergunta impossível ("qual será o estado exato daqui a muito tempo?") por perguntas solúveis sobre o grafo de transições do sistema: quais regiões se conectam, com que probabilidade e qual o caminho de menor custo. Hoje nada executa esse pipeline: o projeto não tem código, e cada etapa (reconstrução do espaço de fase, rede de transição, regimes, caminhos, validação) exigiria ser reimplementada a cada uso. Esta mudança cria a ferramenta que leva uma série temporal caótica (ou um sistema gerador embutido) até o grafo, os regimes, as rotas e um relatório, com validação explícita da aproximação markoviana.

## What Changes

- Novo pacote Python `chaosgraph` (biblioteca + CLI `chaosgraph`), criado do zero com `pyproject.toml` e ambiente gerenciado pelo `uv`.
- Sistemas de referência Lorenz, Hénon e mapa logístico, usados como entrada pronta e como verdade conhecida nos testes.
- Reconstrução do espaço de fase por atraso (Takens): atraso pelo primeiro mínimo da informação mútua e dimensão de imersão por falsos vizinhos mais próximos.
- Rede de transição: discretização por grade (Ulam) ou por k-means, matriz estocástica `P(Δt)`, pesos por objetivo (`-ln P`, tempo), distribuição estacionária, espectro, promoção a rede de ordem superior (grafo de De Bruijn) e diagnóstico de células que misturam ramos distintos do atrator.
- Detecção de regimes metaestáveis: contagem sugerida pelo lacuna espectral, PCCA+, Infomap e Leiden.
- Caminhos ótimos: caminho mais provável (Dijkstra sobre `-ln P`), caminho de tempo mínimo e decodificação de Viterbi para observações com ruído.
- Teoria de Caminhos de Transição (TPT): *committors*, fluxo reativo e decomposição em corredores por gargalo máximo.
- Validação markoviana pelo teste de Chapman-Kolmogorov em uma grade de defasagens.
- Detecção de ciclos elementares ranqueados por peso e candidatos a órbitas periódicas instáveis (UPOs).
- As outras três arquiteturas de grafo do documento: dinâmica simbólica, rede de recorrência e grafos de visibilidade (NVG e HVG, com *motifs* e irreversibilidade temporal).
- *Targeting*: órbita sombra obtida removendo recorrências de uma trajetória.
- Diagnósticos de caos: expoente de Lyapunov pelo método de Rosenstein com verificação de estabilidade, e validação de padrões contra séries substitutas.
- CLI com relatório: `results.json`, exportação do grafo em GraphML e figuras em PNG.

Fora do escopo desta mudança:

- GNNs e operadores neurais (seção 3.E do documento): fronteira de pesquisa, não software consolidado.
- A\*: a heurística euclidiana sugerida no documento não é admissível para custos `-ln P` (a distância geométrica não limita inferiormente o custo restante), então o resultado deixaria de ser ótimo. Dijkstra resolve as redes deste porte em milissegundos.
- Redução de variedade (*diffusion maps*, autoencoders) e métodos de partição além de grade e k-means (k-medoids, HDBSCAN).
- Refinamento numérico de UPOs (Newton, *shooting*) e controle em malha fechada (OGY): o sistema entrega candidatos e o plano da órbita sombra, não aplica perturbações ao sistema real.
- Aplicações citadas apenas como motivação (astrodinâmica, Δv de transferências orbitais).

Precisões em relação ao documento-fonte, refletidas nas especificações:

1. Ciclos fechados só correspondem a UPOs quando a partição é geradora. Em redes de transição e em partições arbitrárias o sistema os reporta como **candidatos**, com a respectiva distância de retorno.
2. Só autovalores **reais** próximos de 1 indicam conjuntos quase-invariantes; autovalores complexos próximos do círculo unitário descrevem rotação, não metaestabilidade.
3. O fluxo reativo usa a definição padrão `f_ij = π_i · q⁻_i · P_ij · q⁺_j` (committor regressivo na origem, progressivo no destino), que o documento não explicita.
4. `image001.png` (cartão de visita) não tem relação com o conteúdo e não é entrada do sistema.

## Capabilities

### New Capabilities

- `reference-systems`: geração de séries dos sistemas de referência (Lorenz, Hénon, mapa logístico) com verdade conhecida.
- `phase-space-reconstruction`: reconstrução do espaço de fase por atraso e estimativa automática de atraso e dimensão de imersão.
- `transition-network`: discretização de estados, matriz de transição, pesos, distribuição estacionária, espectro, ordem superior e diagnóstico de atalhos fantasma.
- `regime-detection`: identificação de regimes metaestáveis por método espectral (PCCA+), Infomap e Leiden.
- `optimal-paths`: caminho mais provável, caminho de tempo mínimo e decodificação de Viterbi.
- `transition-path-theory`: committors, fluxo reativo e corredores dominantes de transição.
- `markov-validation`: teste de Chapman-Kolmogorov e veredito sobre a validade da rede.
- `cycle-detection`: ciclos elementares limitados por comprimento, ranqueados por peso.
- `symbolic-dynamics`: partição em símbolos, grafo de transições permitidas e ciclos como candidatos a UPOs.
- `recurrence-network`: rede de recorrência ε e perfil de agrupamento local.
- `visibility-graph`: grafos de visibilidade natural e horizontal, *motifs* e irreversibilidade temporal.
- `targeting`: grafo de recorrências e órbita sombra até um alvo.
- `chaos-diagnostics`: expoente de Lyapunov, sua estabilidade e significância de padrões contra séries substitutas.
- `analysis-pipeline`: entrada de dados, execução ponta a ponta pela CLI e relatório com figuras.

### Modified Capabilities

Nenhuma: o projeto ainda não tem especificações (`openspec list --specs` retorna vazio).

## Impact

- **Código**: cria o pacote `chaosgraph` em layout `src/`, com testes em `tests/`. Não há código existente a modificar.
- **Dependências** (todas com *wheels* binários para Python 3.12, 3.13 e 3.14, verificado com `uv pip compile --only-binary :all:`): `numpy`, `scipy`, `networkx`, `igraph`, `matplotlib`; `pytest` como dependência de desenvolvimento.
- **Python**: `requires-python >= 3.12`; ambiente virtual criado pelo `uv`. A máquina tem 3.12.15, 3.13.15 e 3.14.x.
- **Interfaces novas**: API Python do pacote, CLI `chaosgraph` e o formato de `results.json`; nenhum consumidor existe ainda, então mudanças futuras de formato não quebram integrações.
- **Repositório**: a pasta do projeto ainda não é um repositório Git; esta mudança não cria um.
- **Idioma**: código, identificadores e comentários em inglês; documentação, mensagens da CLI e relatório em português do Brasil.
