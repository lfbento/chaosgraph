# chaosgraph

Ferramenta para analisar sistemas caóticos por meio de grafos. A partir de uma série temporal, ou de um sistema de referência (Lorenz, Hénon, mapa logístico), o `chaosgraph` reconstrói o espaço de fase, constrói a rede de transições, identifica regimes metaestáveis, encontra caminhos ótimos e valida a aproximação markoviana.

## Instalação

Com o [uv](https://docs.astral.sh/uv/) instalado, na raiz do projeto:

```bash
uv sync
uv run chaosgraph --help
```

Para rodar os testes:

```bash
uv run pytest
```

## Sistemas de referência

O pacote gera séries de três sistemas com propriedades conhecidas, usados como entrada pronta e como verdade conhecida nos testes:

```python
import chaosgraph.systems as systems

lorenz = systems.lorenz(10_000)       # colunas x, y, z; dt = 0.01
henon = systems.henon(10_000)         # colunas x, y
logistic = systems.logistic(10_000)   # valores escalares de x
```

Todos aceitam `seed` para a condição inicial e `transient` para descartar o transiente; o Lorenz aceita também o `dt` de amostragem (múltiplo do passo de integração 0.005). O gerador do mapa logístico aborta com erro se a órbita atingir 0 ou 1 exatamente, pois daí em diante ela fica presa no ponto fixo 0.

## Reconstrução do espaço de fase

A partir de uma série escalar, o espaço de fase é reconstruído por coordenadas de atraso:

```python
from chaosgraph.embedding import delay_embed, estimate_delay, estimate_dimension

delay = estimate_delay(series).require()          # atraso pelo primeiro mínimo da informação mútua
dim = estimate_dimension(series, delay).require() # dimensão por falsos vizinhos
points = delay_embed(series, delay, dim)
```

Quando a estimativa automática não converge, ela sinaliza o problema (e a linha de comando termina com código 2) em vez de devolver um valor qualquer: nesse caso informe atraso e dimensão explicitamente.

## Rede de transição

A trajetória discretizada vira uma rede: estados (células da grade de Ulam, para até 3 dimensões, ou grupos de k-means) e arestas com a probabilidade de transição entre amostras separadas pela defasagem `lag`:

```python
from chaosgraph.network import build_network, edge_weights, partition_grid, spectrum

network = build_network(partition_grid(points, divisions=20), lag=20, dt=0.01)
network.transition   # matriz estocástica P, com auto-transições
network.stationary   # distribuição estacionária π
spectrum(network)    # modos lentos e escalas de tempo implícitas
edge_weights(network, "probability")  # -ln P_ij: rota mais provável
edge_weights(network, "time")         # lag * dt: tempo mínimo
```

Com `order > 1` os estados passam a ser os r-gramas da sequência (grafo de De Bruijn) e os algoritmos seguem idênticos. O diagnóstico de células bipartidas (`split_cells`) marca estados cujos pontos formam mais de um grupo que não se alcança por passos da trajetória: nessas células a discretização mistura ramos distintos do atrator e suas arestas viram atalhos de risco, que só aumentar a resolução (ou a ordem da rede) corrige.

## Rede de recorrência

Cada ponto da trajetória vira um vértice, ligado aos pontos dentro do raio ε (sem auto-conexões e sem pares vizinhos no tempo, pela janela de Theiler):

```python
from chaosgraph.recurrence import clustering_profile, recurrence_network

network = recurrence_network(points, theiler_window=17)  # ε pela densidade alvo, ou --epsilon
profile = clustering_profile(network)
profile.transitivity   # transitividade global
profile.top            # os 20 vértices de maior agrupamento, com seus instantes
```

O perfil de agrupamento é um retrato da geometria fina do atrator: vértices de agrupamento alto ficam onde as folhas da trajetória se amontoam. A ferramenta entrega o perfil e o ranking e não afirma que identificou uma órbita periódica instável a partir deles.

## Grafos de visibilidade

Dispensam a reconstrução do espaço de fase: cada amostra da série é um vértice, e duas amostras são vizinhas quando nenhuma intermediária bloqueia a visão (grafo de visibilidade natural, NVG, pela linha de reta; horizontal, HVG, por ficarem ambas acima das intermediárias):

```python
from chaosgraph.visibility import degree_distribution, irreversibility, visibility_graph

graph = visibility_graph(series, kind="hvg")   # ou "nvg"
degrees, frequencies = degree_distribution(graph)
irreversibility(series)                        # Kullback-Leibler entre graus de saída e de entrada
```

A irreversibilidade do HVG dirigido distingue séries dissipativas (caos, irreversível) de ruído e de caos conservativo: para o mapa logístico ela fica perto de 0.38, e para valores independentes, perto de zero. Para julgar se um padrão assimétrico é significativo, compare-o com séries substitutas (seção abaixo).

## Detecção de regimes

Os regimes metaestáveis são os conjuntos de estados em que o sistema permanece por muito tempo; a contagem sugerida vem da maior lacuna entre escalas de tempo consecutivas, e a partição pode ser feita por três métodos:

```python
from chaosgraph.regimes import detect_regimes, suggest_regime_count

suggest_regime_count(network)                    # 2 no Lorenz: os dois lados do atrator
result = detect_regimes(network, method="pcca")  # ou "infomap", ou "leiden"
result.labels      # regime de cada estado
result.memberships # pertencimento de cada estado a cada regime (PCCA+)
```

O PCCA+ combina os autovetores lentos de `P` em funções de pertencimento não negativas; Infomap comprime caminhadas aleatórias dirigidas pelo fluxo; Leiden maximiza a modularidade dirigida. Só autovalores **reais** perto de 1 contam como modos lentos: autovalores complexos perto do círculo unitário descrevem rotação, não metaestabilidade.

## Caminhos ótimos

```python
from chaosgraph.paths import most_probable_path, shortest_time_path, viterbi_decode

most_probable_path(network, sources=[0], targets=[5])  # Dijkstra sobre -ln P_ij
shortest_time_path(network, sources=[0], targets=[5])  # menor número de arestas
viterbi_decode(network, observations, noise_variance=0.01)  # estados ocultos mais prováveis
```

O caminho mais provável maximiza o produto das probabilidades de transição; o de tempo mínimo é o de menos arestas. A decodificação de Viterbi trata as observações como versões com ruído dos estados e devolve a sequência de estados mais provável. A\* não é usado: para custos `-ln P` a heurística euclidiana não é admissível e o resultado deixaria de ser ótimo.

## Teoria de Caminhos de Transição

Dada uma origem `A` e um destino `B`, a TPT descreve o fluxo de trajetórias que saem de `A` e chegam a `B` sem passar por nenhum dos dois:

```python
from chaosgraph.tpt import committors, corridors, reactive_flux

flux = reactive_flux(network, sources=[0], targets=[5])
flux.forward_committor   # q+: probabilidade de alcançar B antes de voltar a A
flux.rate                # taxa reativa: fluxo de trajetórias de A até B
decomposition = corridors(flux, sources=[0], targets=[5])
decomposition.corridors  # rotas dominantes, por gargalo máximo
```

O fluxo em cada aresta é `f_ij = π_i · q⁻_i · P_ij · q⁺_j`, com o committor regressivo na origem e o progressivo no destino. A decomposição extrai repetidamente o caminho de maior gargalo e devolve os corredores em ordem de relevância, com a fração do fluxo coberta.

## Validação de Markov

```python
from chaosgraph.validation import chapman_kolmogorov

validation = chapman_kolmogorov(network, max_multiple=5)
validation.errors    # qui-quadrado reduzido por defasagem
validation.verdict   # "markoviana" ou "não markoviana"
```

O teste compara `P(Δt)^k` com as transições em `k·Δt` observadas, usando dados disjuntos (uma metade da trajetória estima `P`, a outra mede as contagens) e o qui-quadrado reduzido. A distância de variação total também é reportada, mas não decide o veredito: ela é dominada pelo ruído de amostragem quando cada estado tem poucas contagens. Quando o veredito é "não markoviana", a recomendação é aumentar `Δt` ou a ordem `r` da rede — a sequência "0011" é markoviana de segunda ordem, mas não de primeira.

## Ciclos e dinâmica simbólica

```python
from chaosgraph.cycles import elementary_cycles
from chaosgraph.symbolic import cycles_by_minimal_period, symbolize, symbolic_network

symbols = symbolize(series, thresholds=[0.5])   # partição por limiares
network = symbolic_network(symbols)
cycles = elementary_cycles(network, max_length=4, points=series)
cycles_by_minimal_period(cycles)               # contagem por período mínimo
```

Cada ciclo vem na forma canônica, com probabilidade, fluxo esperado e o candidato a órbita periódica: a janela de mesmo itinerário com a menor distância de retorno. Os ciclos são **candidatos**: só correspondem a órbitas periódicas instáveis quando a partição é geradora (como a do mapa logístico em 0.5); em partições arbitrárias, o resultado informa a distância de retorno sem afirmar que achou uma órbita.

## Targeting

```python
from chaosgraph.targeting import recurrence_graph, shadow_orbit

graph = recurrence_graph(trajectory, epsilon=0.002)
orbit = shadow_orbit(graph, trajectory, start=0, target=50000, target_radius=0.01)
orbit.vertices   # trechos da própria trajetória
orbit.jumps      # perturbação de cada emenda
```

A órbita sombra concatena trechos da trajetória observada, emendados em pontos de recorrência com perturbações de até ε, e chega ao alvo em menos passos que a evolução natural. Cada emenda é um plano de perturbação, não uma perturbação aplicada: o controle em malha fechada fica fora do escopo.

## Diagnósticos de caos

```python
from chaosgraph.diagnostics import lyapunov_exponent, lyapunov_stability, phase_surrogate, shuffled_surrogate, surrogate_significance

lyapunov_exponent(series, dt=0.01, delay=17, dim=3)   # método de Rosenstein
lyapunov_stability(series, dt=0.01, delays=[8, 17, 34], dims=[3, 4, 5])
shuffled_surrogate(series, seed=0)                    # permutação dos valores
phase_surrogate(series, seed=0)                       # IAAFT: mesma distribuição e espectro
surrogate_significance(statistic, series, kind="phase", n_surrogates=199, seed=0)
```

O expoente é ajustado na região em que a divergência média cresce entre 25% e 75% do caminho até o patamar; quando não há crescimento exponencial (ruído, sinal periódico) ou o ajuste é ruim, o resultado é marcado como não confiável em vez de devolver um número qualquer. A significância de um padrão contra séries substitutas dá o escore padrão e o valor p unilateral.

## Varredura de parâmetros e precursores

O comando `sweep` varia o parâmetro de controle de um sistema de referência (ρ do Lorenz, a do Hénon, r do logístico) sobre uma grade uniforme, calcula indicadores em cada ponto e, dado o valor da transição, atribui um veredito por indicador:

- **precursor**: o indicador se afastou da linha de base em pelo menos 2 pontos consecutivos imediatamente antes da transição (lead ≥ 2);
- **simultâneo**: afastou-se apenas no ponto imediatamente anterior (lead = 1);
- **ausente**: não estava afastado no ponto anterior à transição (lead = 0);
- **indisponível**: a linha de base tem valor nulo ou escala zero (constante), o que acontece com indicadores exatos em órbitas periódicas sem ruído.

A transição é localizada no primeiro ponto da grade com parâmetro ≥ valor informado (índice j). A linha de base são os primeiros B = max(3, ⌊j/2⌋) pontos; a escala é s = max(1,4826·MAD, desvio padrão) e o desvio é |v − mediana| > z·s, com z = 3 por padrão (`--z`). O veredito é descritivo — o lead e a curva ficam no relatório —, não um p-valor, e os pontos da grade não são estatisticamente independentes.

Indicadores calculados por ponto:

- **clássicos**: `variance` e `autocorrelation_lag1`;
- **de visibilidade e rede**: `motif_entropy` (entropia de Shannon do perfil de motifs HVG, em nats), `motif_excess` (metade da soma das diferenças absolutas contra o perfil médio de 19 permutações dos valores, em [0, 1]), `irreversibility` (HVG dirigido) e `spectral_gap` (1 − λ do maior autovalor real em (0, 1) da rede de transição do atrator incorporado, com `--delay`, `--dim`, `--divisions` e `--lag`; padrão = atraso).

```bash
uv run chaosgraph sweep --system logistic --from 3.40 --to 3.46 --steps 13 \
  --length 2000 --transient 2000 --seed 0 --transition 3.44949 --out saida-sweep
```

Grava `results.json` (grade, indicadores, transição, vereditos e sumário), `indicators.csv` (uma linha por ponto; indefinido como campo vazio) e `precursor.png` (os seis indicadores contra o parâmetro, com a transição e a faixa da linha de base). As opções completas estão em `uv run chaosgraph sweep --help`.

### Benchmarks

Os números abaixo são a saída dos comandos documentados (dois primeiros com `--seed 0`; o do Lorenz com a condição inicial explícita). O veredito `indisponível` em órbitas periódicas sem ruído é esperado: os indicadores são exatos e a linha de base não tem escala.

**Mapa logístico, 2 → 4** — `--from 3.40 --to 3.46 --steps 13 --length 2000 --transient 2000 --seed 0 --transition 3.44949`:

| Indicador | Veredito | Lead (pontos) |
| :--- | :--- | ---: |
| variance | precursor | 3 |
| autocorrelation_lag1 | simultâneo | 1 |
| motif_entropy | indisponível | — |
| motif_excess | indisponível | — |
| irreversibility | indisponível | — |
| spectral_gap | indisponível | — |
| **Sumário** | clássica: precursor · visibilidade: indisponível | |

A autocorrelação tem linha de base numericamente constante (escala ≈ 2×10⁻¹⁶): o limiar cai no nível de arredondamento, razão pela qual o veredito é técnico e não significa antecipação.

**Mapa logístico, 4 → 8** — `--from 3.47 --to 3.55 --steps 17 --length 2000 --transient 2000 --seed 0 --transition 3.54409`:

| Indicador | Veredito | Lead (pontos) |
| :--- | :--- | ---: |
| variance | precursor | 2 |
| autocorrelation_lag1 | precursor | 2 |
| motif_excess | ausente | 0 |
| motif_entropy | indisponível | — |
| irreversibility | indisponível | — |
| spectral_gap | indisponível | — |
| **Sumário** | clássica: precursor · visibilidade: ausente | |

**Lorenz em ρ ≈ 24,06** — `--from 23.5 --to 25.0 --steps 31 --length 5000 --dt 0.01 --transient 300 --seed 0 --initial 0.01,0.01,0.01 --transition 24.06 --delay 17 --dim 3 --divisions 10 --lag 17`:

| Indicador | Veredito | Lead (pontos) |
| :--- | :--- | ---: |
| variance | precursor | 6 |
| autocorrelation_lag1 | ausente | 0 |
| motif_entropy | ausente | 0 |
| motif_excess | ausente | 0 |
| irreversibility | ausente | 0 |
| spectral_gap | precursor | 5 |
| **Sumário** | clássica: precursor · visibilidade: precursor | |

Leitura dos benchmarks:

- No mapa logístico, os indicadores clássicos de *early warning* (variância e autocorrelação de lag 1) acusam a mudança antes das duplicações de período; os indicadores de motivos de visibilidade e irreversibilidade não antecipam (constantes ou ausentes). Não há, nesses dados, evidência de que motifs de visibilidade sejam precursores.
- No Lorenz, o afastamento vem da variância e da lacuna espectral, que crescem suavemente a partir de uma linha de base quase fixa (variância ~10⁻⁹ antes de qualquer caos); `motif_entropy`, `motif_excess` e `irreversibility` não antecipam. A condição inicial próxima à origem foi fixada para atravessar o nascimento do atrator estranho em ρ ≈ 24,06, que coexiste com os pontos fixos estáveis até o Hopf em ρ = σ(σ+β+3)/(σ−β−1) ≈ 24,7368; sem fixar a condição inicial o resultado depende da bacia (multiestabilidade).
- O critério é sensível a qualquer tendência suave: "precursor" significa que a curva saiu da faixa da linha de base antes da transição, não que existe uma lei física. Próximos passos (fora deste change): ruído dinâmico e varredura com o parâmetro em rampa.

## Lei de ação entre taxa reativa e caminho mais provável

O comando `action` testa se a taxa reativa de transição entre conjuntos A e B é controlada pela ação do caminho mais provável:

$$k_{AB} \;\propto\; e^{-S^*}, \qquad S^* = \min_{A\to B} \sum -\ln P_{ij}$$

Para cada par (A, B) da rede de transição medem-se a ação `S*` (custo do caminho mais provável), o número de passos, o fluxo reativo total da TPT, a taxa normalizada `k = fluxo / π(A)` e a lacuna `g = ln k + S*`. O teste é a regressão de `ln k` contra `−S*`: a lei prevê inclinação 1 e prefator constante (resíduo pequeno). O veredito é uma triagem descritiva pré-registrada:

- `inconclusivo`: menos de 5 pares válidos ou amplitude de `S*` menor que 1;
- `compatível`: `|inclinação − 1| ≤ 2·erro-padrão + 10⁻⁹` e resíduo RMS ≤ 0,5 nat;
- `refutada`: qualquer outro caso.

Três famílias de pares, selecionadas por `--family`:

- `targets`: uma fonte fixa (`--source-state`) e `--targets` estados-alvo amostrados sem reposição com a semente;
- `neighborhoods`: para cada tamanho em `--sizes`, os k estados mais próximos de `--anchor-a` e de `--anchor-b`;
- `resolutions`: para cada número de divisões em `--resolutions`, reconstrói a rede e toma o bairro de tamanho `--neighborhood` em torno das ancoragens.

```bash
uv run chaosgraph action --system lorenz --length 100000 --lag 20 --divisions 20 \
  --family targets --source-state 239 --targets 40 --seed 0 --out saida-action
```

O logístico usa incorporação por atraso (`--delay`, `--dim`, padrões 1 e 2); Lorenz e Hénon usam a trajetória bruta. O comando grava `results.json` (estudo, pares, `regression` e `quasipotential_regression` com veredito, `markov_validation`), `pairs.csv` (uma linha por par, campos numéricos vazios quando inválido, com as colunas `quasipotential_barrier` e `dirichlet_energy`) e `action.png` (dois painéis: dispersão de `S*` contra `ln k` e de `B` contra `ln k`, cada um com reta ajustada e reta de referência de inclinação 1). Pares inválidos (sem caminho, sem fluxo reativo, conjuntos sobrepostos, identificador inexistente) entram com `valid` falso e motivo.

`--order r` constrói a rede de r-gramas (grafo de De Bruijn): os estados passam a ser sequências de r células. O comando executa o teste de Chapman-Kolmogorov na rede (`--ck-multiples`, padrão 5; `--ck-tolerance`, padrão 1,5) e grava o resultado em `markov_validation` (para `resolutions`, uma lista com uma entrada por divisão). Se a série for curta demais para o teste, o veredito é `indisponível` com motivo e o estudo continua.

O caminho único ignora a multiplicidade de caminhos. O comando mede também a **barreira de quase-potencial**, construída do potencial de cada estado `V_i = −ln π_i`:

$$B = \min_{\gamma: A\to B} \max_{i\in\gamma} V_i \;-\; \min_{a\in A} V_a$$

calculada por Dijkstra de minimax sobre as arestas com `P > 0` (estados com π = 0 são evitados). A lei testada é `k ∝ exp(−B)`, com o mesmo critério de veredito do caminho único: a regressão de `ln k` contra `−B` fica em `quasipotential_regression`, ao lado de `regression`. O comando registra ainda a energia de Dirichlet do committor progressivo, `E(q) = ½ Σ π_i P_ij (q_i − q_j)²`, por par (`dirichlet_energy`): ela coincide com o fluxo reativo (identidade variacional do committor, checagem de consistência — não uma lei).

### Benchmarks

| Estudo | n válidos | Inclinação (erro-padrão) | Resíduo RMS | R² | Veredito |
| :--- | ---: | :--- | ---: | ---: | :--- |
| Lorenz, alvos (fonte 239, 40 alvos, 754 estados) | 40 | 0,086 (0,036) | 0,669 | 0,129 | **refutada** |
| Lorenz, bairros em C± (tamanhos 1–100) | 8 | −0,151 (0,021) | 0,218 | 0,899 | **refutada** |
| Lorenz, resoluções (divisões 8–25, bairro 5) | 6 | 0,026 (0,025) | 0,172 | 0,216 | **refutada** |
| Logístico, alvos (28 estados, fonte 0, 20 alvos) | 20 | 0,237 (0,107) | 0,358 | 0,214 | **refutada** |
| Hénon, alvos (71 estados, fonte 0, 20 alvos) | 20 | 0,412 (0,100) | 0,670 | 0,485 | **refutada** |

Comandos dos benchmarks (todos com `--seed 0`):

```bash
uv run chaosgraph action --system lorenz --length 100000 --lag 20 --divisions 20 --family targets --source-state 239 --targets 40 --out saida-action-lorenz-alvos
uv run chaosgraph action --system lorenz --length 100000 --lag 20 --divisions 20 --family neighborhoods --anchor-a=-8.485,-8.485,27 --anchor-b=8.485,8.485,27 --sizes 1,2,3,5,10,20,50,100 --out saida-action-lorenz-bairros
uv run chaosgraph action --system lorenz --length 100000 --lag 20 --divisions 20 --family resolutions --anchor-a=-8.485,-8.485,27 --anchor-b=8.485,8.485,27 --neighborhood 5 --resolutions 8,10,12,15,20,25 --out saida-action-lorenz-resolucoes
uv run chaosgraph action --system logistic --length 50000 --lag 1 --divisions 10 --delay 1 --dim 2 --family targets --source-state 0 --targets 20 --out saida-action-logistic-alvos
uv run chaosgraph action --system henon --length 50000 --lag 5 --divisions 15 --family targets --source-state 0 --targets 20 --out saida-action-henon-alvos
```

Leitura: a lei simples `k ∝ exp(−S*)` é **refutada** nos cinco estudos — a inclinação fica entre −0,15 e 0,41, sempre longe de 1, e no Lorenz de alvos a lacuna `ln k + S*` varia 2,8 nats entre pares. Em redes com mistura rápida (defasagem de 20 amostras = 0,2 unidades de tempo no Lorenz), a taxa reativa é governada pela probabilidade estacionária dos conjuntos e pela competição entre muitos caminhos, não pela probabilidade do caminho único mais provável (cuja ação 5–17 dá `e^{−S*}` de 10⁻⁸ a 10⁻², enquanto a taxa fica em 10⁻²–10⁰). O resultado é coerente com a ideia de que a lei de grandes desvios precisa de um parâmetro de raridade (ruído pequeno) e de uma ação de ensemble, não do caminho mais provável. O veredito é triagem descritiva: os pares de uma família são dependentes entre si, não há p-valor, e a dispersão e o `pairs.csv` vão junto para reanálise.

### Benchmarks do quase-potencial e da validação de Markov

| Estudo | estados | CK (não markoviana; erros em k=2..5) | Caminho único: inclinação (e.p.) | Quase-potencial: inclinação (e.p.) | resíduo RMS | R² | Veredito B |
| :--- | ---: | :--- | :--- | :--- | ---: | ---: | :--- |
| Lorenz, alvos, ordem 1 (fonte 239) | 754 | 8,1–22,4 | 0,086 (0,036) | 0,961 (0,037) | 0,164 | 0,947 | **compatível** |
| Lorenz, alvos, ordem 2 (fonte 790) | 2569 | 5,1–17,5 | 0,103 (0,023) | 0,920 (0,035) | 0,155 | 0,948 | **refutada** |
| Logístico, alvos, ordem 1 (fonte 0) | 28 | 5,4–21,2 | 0,237 (0,107) | 0,865 (0,185) | 0,272 | 0,548 | **compatível** |
| Logístico, alvos, ordem 2 (fonte 0) | 64 | 2,4–3,5 | 0,235 (0,101) | 0,912 (0,156) | 0,270 | 0,654 | **compatível** |
| Hénon, alvos, ordem 1 (fonte 0) | 71 | 1,1–3,0 | 0,412 (0,100) | 0,858 (0,014) | 0,063 | 0,995 | **refutada** |
| Lorenz, bairros (tamanhos 1–100) | 754 | idem ordem 1 | −0,151 (0,021) | — | — | — | inconclusivo (B = 0 em todos) |
| Lorenz, resoluções (divisões 8–25) | 133–1169 | não markoviana em todas (erro k=2 de 29,2 na divisão 8 a 6,5 na 25) | 0,026 (0,025) | — | — | — | inconclusivo (B = 0 em todos) |

Comandos dos benchmarks de ordem 2 (os demais estão acima; o estado 790 é o de ordem 2 `[239, 239]` de maior π entre os que começam com 239):

```bash
uv run chaosgraph action --system lorenz --length 100000 --lag 20 --divisions 20 --order 2 --family targets --source-state 790 --targets 40 --out saida-action-lorenz-alvos-ordem2
uv run chaosgraph action --system logistic --length 50000 --lag 1 --divisions 10 --delay 1 --dim 2 --order 2 --family targets --source-state 0 --targets 20 --out saida-action-logistic-alvos-ordem2
```

Leitura: o quase-potencial muda o resultado. Com a barreira de ensemble, `k ∝ exp(−B)` é **compatível** no Lorenz (ordem 1, 0,961 ± 0,037) e no logístico (ordens 1 e 2, 0,865 ± 0,185 e 0,912 ± 0,156), e **refutada** no Hénon (0,858 ± 0,014, desvio sistemático de 1 com resíduo 0,063) e no Lorenz de ordem 2 (0,920 ± 0,035). O caminho único segue refutado em todos os estudos (inclinações 0,03–0,41). Nos bairros e resoluções a barreira é 0 em todos os pares — o estado mais provável de A já está acima da sela —, então o veredito é `inconclusivo` por amplitude insuficiente: a barreira só tem sinal quando A são estados raros (fundos de poço). Nenhuma rede passou no teste de Chapman-Kolmogorov na tolerância padrão 1,5; a ordem 2 reduz os erros (Lorenz: de 22,4 para 17,5; logístico: de 21,2 para 3,5) mas não passa, e os vereditos do quase-potencial são condicionais a essa rede não markoviana. Como a calibração e os benchmarks usam os mesmos dados, o resultado é exploratório: a confirmação exige replicação fora da amostra (outros sistemas e alvos).

## Linha de comando

```bash
uv run chaosgraph analyze --system lorenz --length 100000 --columns 0 --out saida
uv run chaosgraph recurrence --series dados.csv --epsilon 0.05 --out saida
uv run chaosgraph visibility --series dados.csv --kind hvg --out saida
uv run chaosgraph symbolic --series dados.csv --thresholds 0.5 --out saida
uv run chaosgraph target --series dados.csv --epsilon 0.002 --start 0 --target 5000 --target-radius 0.01 --out saida
uv run chaosgraph sweep --system logistic --from 3.40 --to 3.46 --steps 13 --transition 3.44949 --out saida
uv run chaosgraph action --system lorenz --length 100000 --lag 20 --divisions 20 --family targets --source-state 239 --targets 40 --out saida
```

Toda entrada pode ser um CSV (`--series`, com `--columns` por nome ou índice) ou um sistema de referência (`--system`, com `--length` e `--seed`). Cada comando grava na pasta de saída:

- `results.json`: todos os resultados numéricos, sem NaN nem infinitos;
- `network.graphml`: a rede construída, com centróide, probabilidade estacionária e regime nos estados e probabilidade e fluxo nas arestas;
- figuras em PNG: atrator, rede, escalas de tempo e erro de Chapman-Kolmogorov, entre outras conforme o comando.

Em caso de erro (entrada inválida, estimativa que não converge, destino inalcançável) a CLI termina com código 2, escreve a causa em stderr e não grava nada.

## Paper e comparação com pacotes existentes

O paper (preprint técnico) está em [paper/paper.pdf](paper/paper.pdf), com fonte em `paper/paper.md`. Ele descreve o pacote, compara-o experimentalmente com `deeptime`, `ts2vg`, `ts2net` e `nolds` sobre os mesmos dados e registra os dois estudos de falsificação (resultados negativos).

- **Núcleo numérico:** distribuição estacionária, committors e fluxo reativo concordam com `deeptime` no limite da precisão de máquina (≤ 10⁻¹⁵); a rede de recorrência coincide exatamente com `ts2net`.
- **Regimes:** PCCA+ em partição k-means de 60 estados recupera os lados do Lorenz com 95% de acurácia (contra 90% do `deeptime`); na grade de 754 estados ambos falham (71% e 51%).
- **Tempos:** `deeptime` é ~12× mais rápido na estimação do MSM e ~2,7× na TPT; `chaosgraph` é ~5× mais rápido no PCCA+ e ~33× mais rápido no Lyapunov; `ts2vg` e `ts2net` são mais rápidos em visibilidade.
- **Estudos:** motifs de visibilidade não se confirmaram precursores; a lei de ação do caminho único foi refutada em cinco benchmarks e a barreira de quase-potencial ficou compatível em 2 de 5 benchmarks conclusivos, com Chapman-Kolmogorov reprovado em todas as redes.

Para reproduzir os números e a figura do paper:

```sh
uv run --with deeptime --with ts2vg --with ts2net --with nolds --with scikit-learn python benchmarks/compare_packages.py
uv run python paper/make_figures.py
uv run --with reportlab python paper/build_pdf.py
```

Os números medidos estão em `benchmarks/results.json`.

## Publicação e licenças

- Paper (PDF): [paper/paper.pdf](paper/paper.pdf) · página: https://lfbento.github.io/chaosgraph/
- Citação: `CITATION.cff`
- Licenças: código sob **MIT** (`LICENSE`); texto, figura e PDF do paper sob **CC BY 4.0** (`paper/LICENSE`).
- Repositório: https://github.com/lfbento/chaosgraph
