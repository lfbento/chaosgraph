# chaosgraph: análise de séries caóticas com teoria dos grafos — software, comparação com pacotes existentes e dois resultados negativos

**Autor:** Luis Bento Alves (lfbento) · **Versão:** 0.1.0 · **Data:** 25 de dezembro de 2026

**Código, dados e benchmarks:** https://github.com/lfbento/chaosgraph

---

## Resumo

Sistemas caóticos tornam a previsão pontual de trajetórias impossível além do tempo de Lyapunov, mas deixam bem postas perguntas estatísticas: quais regiões do espaço de fase formam regimes metaestáveis, qual é a taxa de transição entre eles, por quais rotas a transição ocorre, quais órbitas periódicas instáveis organizam o atrator e onde pequenas perturbações levam de um estado a outro. O `chaosgraph` é um pacote Python e uma interface de linha de comando que converte séries temporais caóticas em grafos e responde a essas perguntas com algoritmos de grafos. Todos os componentes que ele integra são métodos estabelecidos da literatura (Ulam, redes de transição, PCCA+, Infomap, Leiden, TPT, grafos de visibilidade e de recorrência, Lyapunov, quase-potencial); a contribuição deste trabalho é a integração em um pipeline único, a validação numérica contra implementações de referência e a documentação de dois testes de hipóteses com critérios pré-registrados. Na comparação experimental com `deeptime` 0.5.0, `ts2vg` 1.2.5, `ts2net` 0.9.0 e `nolds` 0.6.3 sobre os mesmos dados, a distribuição estacionária e os committors do Lorenz coincidem com `deeptime` no limite da precisão de máquina (diferença máxima 9,7 × 10⁻¹⁷ e 4,4 × 10⁻¹⁶), o fluxo reativo coincide (diferença relativa 1,9 × 10⁻¹⁵) e a rede de recorrência do Hénon coincide exatamente com `ts2net`. Regimes por PCCA+ em partição k-means de 60 estados recuperam os lados do atrator de Lorenz com 95% de acurácia (contra 90% do `deeptime`). Os tempos de execução são comparáveis na TPT e no PCCA+ (o `deeptime` é ~12× mais rápido na estimação do MSM, e o `chaosgraph` ~5× mais rápido no PCCA+), e piores que os pacotes especializados em visibilidade e métodos não lineares (o `chaosgraph` é ~33× mais rápido no Lyapunov do mapa logístico). Relatamos também dois estudos falsificáveis, ambos com resultado negativo: (i) motifs de visibilidade não antecipam mudanças de regime nos três benchmarks testados; (ii) a taxa reativa não é governada pela ação do caminho mais provável (inclinações 0,09–0,41 contra o valor previsto 1), e a barreira de quase-potencial é compatível com a lei de ação em 2 de 5 benchmarks conclusivos, mas refutada em 3 e acompanhada de reprovação no teste de Chapman-Kolmogorov em todas as redes. Concluímos que o `chaosgraph` tem valor hoje como ferramenta de integração e protocolo experimental reproduzível, não como física nova.

**Palavras-chave:** caos determinístico; teoria dos grafos; redes de transição; teoria de caminhos de transição; quase-potencial; software científico; falsificação.

## Abstract

Chaotic systems make point prediction impossible beyond the Lyapunov time, yet leave statistical questions well posed: which regions of phase space form metastable regimes, what is the transition rate between them, along which routes transitions occur, which unstable periodic orbits organize the attractor, and where small perturbations can steer one state into another. `chaosgraph` is a Python package and command-line interface that turns chaotic time series into graphs and answers these questions with graph algorithms. Its components are established methods from the literature (Ulam, transition networks, PCCA+, Infomap, Leiden, TPT, visibility and recurrence graphs, Lyapunov exponents, quasipotentials); this work contributes the integration into a single pipeline, numerical validation against reference implementations, and two hypothesis tests with pre-registered decision criteria. Against `deeptime` 0.5.0, `ts2vg` 1.2.5, `ts2net` 0.9.0 and `nolds` 0.6.3 on identical data, the Lorenz stationary distribution and committors agree with `deeptime` to machine precision (maximum difference 9.7 × 10⁻¹⁷ and 4.4 × 10⁻¹⁶), the reactive flux agrees to 1.9 × 10⁻¹⁵ relative difference, and the Hénon recurrence network matches `ts2net` exactly. PCCA+ regimes on a 60-state k-means partition recover the Lorenz attractor sides with 95% accuracy (vs. 90% for `deeptime`). Runtimes are within one order of magnitude for MSM and TPT (deeptime is ~12× faster to estimate the MSM; chaosgraph is ~5× faster for PCCA+) and slower than specialised visibility and nonlinear packages (chaosgraph is ~33× faster for the Lyapunov exponent on the logistic map). Both pre-registered studies yield negative results: visibility motifs do not precede regime changes in our benchmarks, and the reactive rate is not governed by the single most-probable path action (slopes 0.09–0.41 against the predicted 1); the ensemble quasipotential barrier is compatible in 2 of 5 conclusive benchmarks, refuted in 3, and Markov validation fails for every tested network. `chaosgraph` is currently valuable as an integration and reproducible-protocol tool, not as new physics.

---

## 1. Introdução

Em um sistema caótico, perturbações infinitesimais crescem exponencialmente, com ‖δx(t)‖ ≈ ‖δx₀‖ exp(λ_max·t) e λ_max > 0. A previsão do ponto exato x(t) fica limitada a algumas unidades de tempo de Lyapunov, por melhor que seja o modelo. A pergunta que resta — e que tem resposta — não é *onde o sistema estará*, mas *quais regiões do espaço de fase formam regimes, com que frequência se transita entre eles, por quais rotas, e quais estruturas periódicas organizam o atrator* [5, 17]. Essas grandezas são estáveis porque a medida invariante e as transições são propriedades estatísticas da dinâmica, não da trajetória individual.

O documento que originou este projeto [30] propõe traduzir essa intuição em grafos: discretizar o espaço de fase em estados, construir transições ponderadas e aplicar algoritmos modernos de grafos para encontrar caminhos mais prováveis, corredores dominantes, comunidades e órbitas periódicas. Este trabalho descreve o software resultante, o `chaosgraph` 0.1.0, e responde a duas perguntas: *o que ele acrescenta diante dos pacotes existentes?* e *as afirmações de lei que motivaram sua construção se sustentam nos dados?*

As contribuições são:

1. **Um pipeline integrado** que vai de uma série escalar ou de um sistema de referência até regimes, caminhos, corredores, ciclos, validação e relatórios em JSON/CSV/GraphML/PNG, com CLI e 201 testes automatizados.
2. **Uma comparação experimental** com `deeptime`, `ts2vg`, `ts2net` e `nolds` sobre dados idênticos, separando concordância numérica de desempenho e de cobertura.
3. **Dois estudos de falsificação** com critério pré-registrado e resultado negativo documentado: precursores de visibilidade e lei de ação para a taxa reativa (caminho único e barreira de quase-potencial).
4. **Reprodutibilidade completa**: especificações OpenSpec, scripts de benchmark e saídas dos experimentos versionados no repositório.

Não reivindicamos métodos novos nem física nova. O que mostramos é que cada bloco já existe em algum pacote consolidado, que o núcleo numérico do `chaosgraph` concorda com implementações estabelecidas, e que as duas hipóteses fortes testadas foram refutadas.

## 2. Trabalhos relacionados

A literatura e o ecossistema de software cobrem, separadamente, quase todos os componentes do `chaosgraph` (Tabela 1).

| Pacote | Foco principal | Cobertura equivalente |
| :--- | :--- | :--- |
| `deeptime` 0.5.0 [20] | MSM, PCCA+, Chapman-Kolmogorov, TPT, HMM, Koopman | rede de transição, regimes, validação, TPT |
| `PyEMMA` 2 [21] | MSM e TPT (manutenção encerrada, sucessor `deeptime`) | idem |
| `ts2net` 0.9.0 [24] | série → rede: visibilidade, recorrência, transição, partição ordinal | construção de grafos |
| `ts2vg` 1.2.5 [23] | grafos NVG/HVG rápidos | visibilidade |
| `visibgraph` 1.0.1 [25] | família de visibilidade, medidas, irreversibilidade, motifs | visibilidade e medidas |
| `nolds` 0.6.3 [22] | Lyapunov (Rosenstein/Eckmann), dimensão de correlação, entropias, DFA | diagnósticos |
| `pynamicalsys` [26] | simulação, Lyapunov, órbitas periódicas, RQA, bacias | órbitas, recorrência |
| `PyRitz` [27], `CriticalTransitions.jl` [28] | instantons e quase-potencial Freidlin–Wentzell (SDE) | conceito de quase-potencial |
| — | sem equivalente localizado | pipeline único, targeting via grafo, protocolos `sweep` e `action` |

O `chaosgraph` se posiciona como **camada de orquestração e protocolo** sobre esses métodos, não como substituto dos pacotes especializados. Suas diferenças de escopo estão em: (i) encadear reconstrução de fase (Takens, informação mútua, falsos vizinhos), partição, rede, regimes, TPT, ciclos e targeting sob a mesma API; (ii) calcular o quase-potencial empírico B = min sobre caminhos de max_i(−ln π_i) sobre a rede de transições; (iii) incluir protocolos de estudo com critério de veredito pré-registrado (`sweep` e `action`) e resultados reproduzíveis.

## 3. Métodos implementados

O pacote organiza o pipeline nas seguintes etapas (uma capability por etapa; 17 especificações, 167 cenários de aceitação).

**Reconstrução do espaço de fase.** Para uma série escalar, vetores de atraso X(t) = [x(t), x(t+τ), …, x(t+(m−1)τ)] [1], com τ estimado pelo primeiro mínimo da informação mútua [2] e m pelo método dos falsos vizinhos mais próximos [3]. O sistema de referência inclui Lorenz, mapa logístico e mapa de Hénon.

**Partição e rede de transição.** O atrator é particionado em grade regular (método de Ulam [4]) ou por k-means. A rede conta transições i → j na defasagem Δt e normaliza as linhas para a matriz estocástica P; também suporta ordem r (r-gramas, grafo de De Bruijn) e cálculo da distribuição estacionária πᵀP = πᵀ, do espectro e das escalas de tempo implícitas.

**Regimes metaestáveis.** PCCA+ [8, 9] combina os modos lentos em pertencimentos não negativos que somam 1 em cada estado; para k = 2 usa solução fechada e para k > 2 maximiza a metaestabilidade Σ_c ⟨y_c, P y_c⟩_π / ⟨y_c, e⟩_π por otimização com restrições. Infomap [10] e Leiden [11] são aplicados às contagens de transição.

**Validação de Markov.** O teste de Chapman-Kolmogorov compara P(Δt)^k com as contagens em kΔt, estimando a matriz na primeira metade da sequência e testando na segunda, e vice-versa. O erro por defasagem é o qui-quadrado reduzido médio das duas direções; a tolerância padrão é 1,5 e a distância de variação total ponderada por π é reportada.

**Caminhos e TPT.** Dijkstra com pesos w_ij = −ln P_ij encontra o caminho de máxima verossimilhança; Dijkstra simples devolve o caminho de tempo mínimo; Viterbi [31] decodifica a sequência de estados ocultos de um HMM com observações ruidosas. A teoria de caminhos de transição [5, 6, 7] fornece os committors q⁺ e q⁻ (resolvendo sistemas lineares esparsos), o fluxo reativo f_ij = π_i q⁻_i P_ij q⁺_j, o fluxo líquido e a decomposição em corredores por caminhos de capacidade máxima (Dijkstra de minimax) com subtração sucessiva de fluxo.

**Ciclos e dinâmica simbólica.** A série é reduzida a símbolos por limiares; palavras fechadas primitivas no grafo simbólico enumeram ciclos, e as janelas de dados associadas devolvem candidatos a órbitas periódicas instáveis.

**Visibilidade e recorrência.** Grafos de visibilidade natural e horizontal (NVG/HVG) [12, 13] são construídos com poda pelo máximo do sufixo; graus dirigidos, distribuição de graus, irreversibilidade temporal, perfil de motifs de janelas de 4 pontos e o excesso de motifs contra substitutas de fase embaralhadas. A rede de recorrência ε-RN [14] fornece coeficiente de agrupamento local e transitividade.

**Diagnósticos e controle.** Expoente de Lyapunov pelo crescimento de divergências em incorporação por atraso [15], estabilidade em grade de atrasos e dimensões, significância contra substitutas de fase e embaralhadas [16], e targeting por órbita sombra: caminho em grafo de recorrência com saltos limitados por ε [18, 19].

**Estudos com critério de veredito.** O comando `sweep` gera uma grade de parâmetro estacionária, calcula seis indicadores por ponto e classifica cada um como `precursor` (afastamento da linha de base ≥ 2 pontos antes da transição), `simultâneo`, `ausente` ou `indisponível`. O comando `action` mede, para cada par (A, B), a ação S* do caminho mais provável, o fluxo reativo, a taxa normalizada, a barreira de quase-potencial B (Dijkstra de minimax sobre V = −ln π) e a energia de Dirichlet do committor E = ½ Σ π_i P_ij (q_i − q_j)², e ajusta ln k contra −ação com veredito `compatível`, `refutada` ou `inconclusivo`.

## 4. Dois estudos de falsificação

Os dois estudos abaixo foram formulados com hipótese, critério e tolerâncias antes dos resultados, e estão implementados e reproduzíveis no repositório (`chaosgraph sweep` e `chaosgraph action`).

### 4.1 T2: motifs de visibilidade como precursores

**Hipótese (do documento [30], seção 3.D):** subgrafos de visibilidade com frequência superior à de séries substitutas (*motifs*) funcionam como precursores de mudanças de regime. **Protocolo:** varredura estacionária do parâmetro no mapa logístico (duplicações de período 2→4 e 4→8) e no Lorenz (transição em ρ ≈ 24,06, condição inicial (0,01; 0,01; 0,01)), com indicadores clássicos (variância, autocorrelação de lag 1) e de visibilidade (entropia e excesso de motifs, irreversibilidade, lacuna espectral).

| Benchmark | Indicadores `precursor` | `simultâneo` | `ausente`/`indisponível` | Sumário clássica / visibilidade |
| :--- | :--- | :--- | :--- | :--- |
| Logístico 2→4 (r = 3,44949) | variância (lead 3) | autocorrelação lag 1 | entropia, excesso, irreversibilidade, lacuna espectral | precursor / indisponível |
| Logístico 4→8 (r = 3,54409) | variância, autocorrelação (lead 2) | — | excesso ausente; demais indisponível | precursor / ausente |
| Lorenz (ρ ≈ 24,06) | variância (lead 6), lacuna espectral (lead 5) | — | autocorrelação, entropia, excesso, irreversibilidade | precursor / precursor (lacuna) |

**Resultado:** os indicadores clássicos antecipam as duplicações de período, mas os motifs de visibilidade (entropia, excesso) e a irreversibilidade não antecipam em nenhum benchmark; a única exceção de visibilidade é a lacuna espectral no Lorenz, que não é uma medida de motifs. Nos regimes periódicos sem ruído, a linha de base é exata (escala zero) e o critério responde `indisponível`. A afirmação de que motifs de visibilidade são precursores **não foi confirmada**.

### 4.2 T1: princípio de ação para a taxa reativa

**Hipótese:** a taxa reativa k_AB é governada pela ação S* = min sobre caminhos A→B de Σ −ln P_ij do caminho mais provável, k ≈ C e^{−S*}. **Critério pré-registrado:** `compatível` se |inclinação − 1| ≤ 2·erro-padrão e resíduo RMS ≤ 0,5 nat; `refutada` caso contrário; `inconclusivo` se menos de 5 pares válidos ou amplitude da ação < 1 nat.

| Estudo (rede) | n válidos | Inclinação (e.p.) | Resíduo RMS | R² | Veredito |
| :--- | ---: | ---: | ---: | ---: | :--- |
| Lorenz, alvos (fonte 239, 754 estados) | 40 | 0,086 (0,036) | 0,669 | 0,129 | refutada |
| Lorenz, bairros em C± (1–100) | 8 | −0,151 (0,021) | 0,218 | 0,899 | refutada |
| Lorenz, resoluções (8–25) | 6 | 0,026 (0,025) | 0,172 | 0,216 | refutada |
| Logístico, alvos (28 estados) | 20 | 0,237 (0,107) | 0,358 | 0,214 | refutada |
| Hénon, alvos (71 estados) | 20 | 0,412 (0,100) | 0,670 | 0,485 | refutada |

**Resultado:** a lei simples com o caminho único é **refutada** nos cinco estudos. Em redes com mistura rápida (defasagem 20 amostras = 0,2 unidades de tempo no Lorenz), a probabilidade do caminho único mais provável (e^{−S*} entre 10⁻⁸ e 10⁻²) não explica a taxa observada (10⁻²–10⁰).

**Correção testada: ação de ensemble.** A barreira de quase-potencial B = min sobre caminhos de max_i(−ln π_i) − min_{a∈A}(−ln π_a) foi medida com o mesmo critério. (A energia de Dirichlet do committor coincidiu numericamente com o fluxo reativo — razão 1,0000000 em cadeia arbitrária, brinquedo e Lorenz —, sendo uma identidade algébrica e não uma grandeza preditiva independente.)

| Estudo (rede, ordem) | estados | CK (não markoviana; erros k=2..5) | Quase-potencial: inclinação (e.p.) | Resíduo | R² | Veredito B |
| :--- | ---: | :--- | :--- | ---: | ---: | :--- |
| Lorenz, alvos, ordem 1 (fonte 239) | 754 | 8,1–22,4 | 0,961 (0,037) | 0,164 | 0,947 | compatível |
| Lorenz, alvos, ordem 2 (fonte 790) | 2569 | 5,1–17,5 | 0,920 (0,035) | 0,155 | 0,948 | refutada |
| Logístico, alvos, ordem 1 (fonte 0) | 28 | 5,4–21,2 | 0,865 (0,185) | 0,272 | 0,548 | compatível |
| Logístico, alvos, ordem 2 (fonte 0) | 64 | 2,4–3,5 | 0,912 (0,156) | 0,270 | 0,654 | compatível |
| Hénon, alvos, ordem 1 (fonte 0) | 71 | 1,1–3,0 | 0,858 (0,014) | 0,063 | 0,995 | refutada |
| Lorenz, bairros / resoluções | 754 / 133–1169 | não markoviana em todas | B = 0 em todos os pares | — | — | inconclusivo |

A barreira de ensemble muda o resultado: há compatibilidade com inclinação 1 no Lorenz de ordem 1 e no logístico (ordens 1 e 2), mas rejeição no Hénon (desvio pequeno e preciso de 1) e no Lorenz de ordem 2. Nenhuma rede passou no teste completo de Chapman-Kolmogorov na tolerância 1,5 (a ordem 2 reduz os erros, não os elimina); além disso, calibração e benchmarks usaram os mesmos dados. Portanto o veredito global é **não confirmado**, com um sinal fraco e condicional no quase-potencial.

## 5. Comparação com pacotes existentes

### 5.1 Protocolo

Todos os pacotes foram executados na mesma máquina (Linux x86-64, 8 núcleos, Intel Core i7-7700K 4,20 GHz), em uma única passada por medição, com Python 3.14.7 e NumPy 2.5.5: `chaosgraph` 0.1.0, `deeptime` 0.5.0, `ts2vg` 1.2.5, `ts2net` 0.9.0 (módulo Rust `ts2net_rs`), `nolds` 0.6.3. Os tempos de parede são ordens de grandeza, não um benchmark controlado; os dados e o script estão em `benchmarks/compare_packages.py` e `benchmarks/results.json`.

### 5.2 MSM, TPT, PCCA+ e Chapman-Kolmogorov no Lorenz

Trajetória de Lorenz com 100 000 amostras (Δt = 0,01, semente 0), particionada em 60 clusters por k-means (semente 0), defasagem de 20 amostras; os mesmos rótulos alimentam ambos os pacotes.

| Operação | chaosgraph | deeptime | Concordância |
| :--- | ---: | ---: | :--- |
| estados | 60 | 60 | idênticos |
| construção da rede / estimação do MSM | 0,051 s | 0,0041 s | — |
| max ‖π − π_dt‖ | — | — | 9,7 × 10⁻¹⁷ |
| TPT: fluxo reativo | 0,00584485 | 0,00584485 | dif. relativa 1,9 × 10⁻¹⁵ |
| TPT: max ‖q⁺ − q⁺_dt‖ | — | — | 4,4 × 10⁻¹⁶ |
| TPT: tempo | 0,0037 s | 0,0014 s | — |
| PCCA+, k = 2: acurácia nos lados do atrator | 0,95 (31/29) | 0,90 (26/34) | ARI 0,48 |
| PCCA+: tempo (estimação + pcca no deeptime) | 0,0014 s | 0,0076 s | — |
| Chapman-Kolmogorov | não markoviana (erros 26,0–40,0; TV média 0,37) | diferença máx. de probabilidade entre conjuntos 0,016 | testes distintos |

Na partição em grade de 20 divisões por eixo (754 estados), nenhum dos dois métodos recupera os lados do Lorenz com acurácia alta: `chaosgraph` 71% (tamanhos 160/594) e `deeptime` 51% (374/380). O resultado sugere que a grade regular de Ulam com 754 células e 100 000 amostras é ruidosa demais para PCCA+ nesse regime, enquanto a partição por k-means (60 estados) funciona bem para ambos. Os dois testes de Chapman-Kolmogorov medem coisas diferentes: o do `chaosgraph` compara a matriz completa em múltiplos de Δt por qui-quadrado reduzido (mais estrito, reprova a rede k-means com erros 26–40) e o do `deeptime` testa apenas as probabilidades entre dois conjuntos metaestáveis (diferença máxima 0,016 em 5 Δt).

### 5.3 Grafos de visibilidade

Série do mapa logístico (r = 4), grafo NVG e HVG, contagem de arestas e tempo de construção:

| N | Grafo | Arestas (chaosgraph / ts2vg / ts2net) | Tempo (s): chaosgraph / ts2vg / ts2net |
| ---: | :--- | :--- | :--- |
| 10 000 | NVG | 27 886 / 27 885 / 27 886 | 0,038 / 0,005 / 0,070 |
| 10 000 | HVG | 19 981 / 19 981 / 19 981 | 0,025 / 0,005 / 0,0003 |
| 100 000 | NVG | 275 980 / 275 862 / 275 980 | 0,437 / 0,164 / 5,91 |
| 100 000 | HVG | 199 977 / 199 977 / 199 977 | 0,196 / 0,051 / 0,0027 |
| 1 000 000 | NVG | 2 758 021 / 2 755 310 / n/d | 4,65 / 0,90 / n/d |
| 1 000 000 | HVG | 1 999 969 / 1 999 969 / 1 999 969 | 1,64 / 0,64 / 0,031 |

As contagens de HVG coincidem exatamente nos três pacotes em todos os tamanhos. Em NVG, `chaosgraph` e `ts2net` coincidem exatamente; `ts2vg` exclui 0,004–0,10% das arestas. Verificamos uma aresta omitida (`4404–10221` em 100 000 pontos): o maior desvio dos pontos intermediários em relação ao segmento é −1,5 × 10⁻⁹, isto é, todos ficam estritamente abaixo da linha — a aresta é visível pela definição, e o desacordo é de desempate numérico em pontos quase colineares no topo plano do mapa logístico, onde a inclinação é próxima de zero. Em HVG, `ts2net` é cerca de 54× mais rápido que `chaosgraph` em 10⁶ pontos e `ts2vg` cerca de 2,6×; em NVG, `ts2vg` é cerca de 5× mais rápido. A implementação NVG do `ts2net` é lenta (~6–15 s em 10⁵ pontos) e não foi medida em 10⁶.

### 5.4 Lyapunov e rede de recorrência

| Medida | chaosgraph | pacote existente | Referência |
| :--- | ---: | ---: | ---: |
| Lyapunov, logístico r = 4, N = 10 000 | 0,6954 (0,114 s) | `nolds` 0,5182 (emb_dim=2, lag=1; 3,76 s) | ln 2 = 0,6931 |
| Lyapunov, logístico, configuração ajustada | — | `nolds` 0,6925 (emb_dim=3, lag=1, traj=10; 3,78 s) | ln 2 = 0,6931 |
| Recorrência, Hénon N = 1000, ε = 0,05 | 10 054 arestas (0,0024 s) | `ts2net` 10 054 (0,0057 s) | — |

O `nolds` mostra forte sensibilidade aos parâmetros de incorporação no mapa logístico: com `emb_dim=2, lag=1` o valor é 0,518, e com `emb_dim=3, lag=1, trajectory_len=10` sobe para 0,692 (praticamente o valor teórico). O `chaosgraph` obtém 0,695 com parâmetros padrão e é cerca de 33× mais rápido no teste. Na rede de recorrência, as duas implementações produzem exatamente as mesmas arestas.

Figura 1 resume os tempos medidos.

![Figura 1. Tempos de construção e operação. Esquerda: grafos de visibilidade com N = 10⁶ (escala logarítmica). Direita: operações do pipeline no Lorenz k-means 60 e Lyapunov no logístico, contra o pacote existente de cada coluna (deeptime nas três primeiras, nolds na última).](figures/comparison.png)

### 5.5 Discussão

1. **Núcleo numérico:** a concordância de π, q⁺ e fluxo reativo com `deeptime` na precisão de máquina valida a implementação do bloco MSM/TPT. A rede de recorrência também coincide exatamente com `ts2net`.
2. **Regimes:** os dois pacotes concordam em recuperar os lados do Lorenz na partição k-means, mas as partições divergem nas fronteiras (ARI 0,48) porque usam bases de autovetores e inicializações diferentes (o `chaosgraph` usa os autovetores à esquerda dos modos lentos; o `deeptime` usa o MSM reversível). Na grade de 754 estados ambos falham, um alerta contra a grade de Ulam fina com amostragem limitada.
3. **Validação de Markov:** os dois testes reprovam a rede por critérios diferentes; o resultado importante é que a rede de primeira ordem testada não é markoviana, o que limita a interpretação das taxas e do quase-potencial.
4. **Desempenho:** o `deeptime` é ~12× mais rápido para estimar o MSM e ~2,7× para a TPT, mas o `chaosgraph` é ~5× mais rápido no PCCA+; `ts2vg` e `ts2net` são mais rápidos em visibilidade; na recorrência as duas implementações são da mesma ordem (o `chaosgraph` cerca de 2× mais rápido) e no Lyapunov o `chaosgraph` é ~33× mais rápido. A diferença de ordem de grandeza é compatível com Python/NumPy contra código C/Rust e com o fato de a construção da rede do `chaosgraph` incluir poda de estados sem saída e cálculo da distribuição estacionária.
5. **Interpretação do veredito de T1:** o resultado é coerente com a necessidade de um parâmetro de raridade e de uma ação de ensemble (não de caminho único) para uma lei de grandes desvios em sistemas determinísticos discretizados; a falha de Markovianidade indica que o modelo de rede é uma aproximação, e não uma base validada para a lei.

## 6. Limitações

- **Novidade:** os algoritmos são estabelecidos; o valor do trabalho é a integração, a validação e os protocolos de falsificação. Não há artigo revisado por pares nem DOI; este texto é um preprint técnico no repositório.
- **Validação experimental:** os estudos de T1 e T2 foram calibrados nos mesmos dados que serviram de benchmark; o quase-potencial compatível no Lorenz/logístico não passou por replicação cega nem na validação de Markov. Nenhum sistema real foi analisado; todos os resultados são de mapas e sistemas sintéticos.
- **Partições e regimes:** a grade de Ulam fina é inadequada para PCCA+ neste regime; os regimes dependem da partição, do número k e do algoritmo. O teste de Chapman-Kolmogorov reprovou todas as redes testadas.
- **Desempenho e maturidade:** o `chaosgraph` é mais lento que pacotes em C/Rust em visibilidade; não tem CI nem revisão por pares. O código está sob licença MIT e o texto sob CC BY 4.0. Os tempos foram medidos uma única vez, num único ambiente.
- **Cobertura dos pacotes:** a comparação de cobertura baseou-se na documentação pública de dezembro de 2026; não instalamos `visibgraph`, `pynamicalsys` nem os pacotes de quase-potencial para benchmarks diretos.

## 7. Conclusão

O `chaosgraph` entrega o que a teoria dos grafos promete para séries caóticas: um caminho operacional de dados a regimes, rotas, taxas e corredores, com números verificáveis. Mas **não há física nova**: as duas hipóteses fortes testadas — motifs de visibilidade como precursores e lei de ação para a taxa reativa — falharam nos dados; o quase-potencial produziu um sinal parcial, condicional à falha de Markovianidade e ainda sem replicação independente. A comparação experimental mostra que o núcleo numérico reproduz implementações de referência (`deeptime`, `ts2net`) e que o ganho real está na **integração e no protocolo**, não em algoritmos novos. Os próximos passos úteis são: (i) delegar os blocos pesados a `deeptime`/`ts2net` e manter o `chaosgraph` como camada de orquestração; (ii) buscar redes que passem no teste de Chapman-Kolmogorov (partição e ordem adequadas) antes de qualquer lei; (iii) replicação cega do quase-potencial em sistemas e parâmetros não usados na calibração; (iv) aplicação a uma série real com pergunta operacional; (v) publicação formal (arXiv/JOSS) e definição de licença.

## 8. Disponibilidade

Repositório: https://github.com/lfbento/chaosgraph (branch `main`, versão 0.1.0). Contém código em `src/chaosgraph/`, testes em `tests/` (201 testes), especificações OpenSpec em `openspec/` (17 capabilities), saídas dos benchmarks em `saida-*/` e `ex-*/`, script de comparação em `benchmarks/compare_packages.py` e resultados em `benchmarks/results.json`.

```sh
uv sync
uv run pytest tests/ -q
uv run --with deeptime --with ts2vg --with ts2net --with nolds \
    --with scikit-learn python benchmarks/compare_packages.py
```

A reprodução deste paper usa `paper/make_figures.py` e `paper/build_pdf.py`.

Licença: código sob MIT (`LICENSE`); texto, figura e PDF sob Creative Commons CC BY 4.0. Página de apresentação: https://lfbento.github.io/chaosgraph/.

## Referências

[1] F. Takens. Detecting strange attractors in turbulence. In *Dynamical Systems and Turbulence*, Lecture Notes in Mathematics 898, pp. 366–381, Springer, 1981.

[2] A. M. Fraser; H. L. Swinney. Independent coordinates for strange attractors from mutual information. *Physical Review A* 33, 1134–1140, 1986.

[3] M. B. Kennel; R. Brown; H. D. I. Abarbanel. Determining embedding dimension for phase-space reconstruction using a geometrical construction. *Physical Review A* 45, 3403–3411, 1992.

[4] S. M. Ulam. *A Collection of Mathematical Problems*. Interscience Publishers, New York, 1960.

[5] Weinan E; E. Vanden-Eijnden. Towards a theory of transition paths. *Journal of Statistical Physics* 123, 503–523, 2006.

[6] P. Metzner; C. Schütte; E. Vanden-Eijnden. Transition path theory for Markov jump processes. *Multiscale Modeling & Simulation* 7, 1192–1219, 2009.

[7] F. Noé; C. Schütte; E. Vanden-Eijnden; L. Reich; T. R. Weikl. Constructing the transition path ensemble from reversible Markovian models. *PNAS* 106, 19011–19016, 2009.

[8] P. Deuflhard; M. Weber. Robust Perron cluster analysis in conformation dynamics. *Linear Algebra and its Applications* 398, 161–184, 2005.

[9] S. Röblitz; M. Weber. Fuzzy spectral clustering by PCCA+: application to Markov state models and data classification. *Advances in Data Analysis and Classification* 7, 147–179, 2013.

[10] M. Rosvall; C. T. Bergstrom. Maps of random walks on complex networks reveal community structure. *PNAS* 105, 1118–1123, 2008.

[11] V. A. Traag; L. Waltman; N. J. van Eck. From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 9, 5233, 2019.

[12] L. Lacasa; B. Luque; F. Ballesteros; J. Luque; J. C. Nuño. From time series to complex networks: the visibility graph. *PNAS* 105, 4972–4975, 2008.

[13] B. Luque; L. Lacasa; F. Ballesteros; J. Luque. Horizontal visibility graphs: exact results for random time series. *Physical Review E* 80, 046103, 2009.

[14] N. Marwan; M. C. Romano; M. Thiel; J. Kurths. Recurrence plots for the analysis of complex systems. *Physics Reports* 438, 237–329, 2007.

[15] M. T. Rosenstein; J. J. Collins; C. J. De Luca. A practical method for calculating largest Lyapunov exponents from small data sets. *Physica D* 65, 117–134, 1993.

[16] T. Schreiber; A. Schmitz. Surrogate time series. *Physica D* 142, 346–382, 2000.

[17] M. I. Freidlin; A. D. Wentzell. *Random Perturbations of Dynamical Systems*, 3ª ed. Springer, 2012.

[18] T. Shinbrot; E. Ott; C. Grebogi; J. A. Yorke. Using chaos to direct trajectories to targets. *Physical Review Letters* 65, 3215–3218, 1990.

[19] E. Ott; C. Grebogi; J. A. Yorke. Controlling chaos. *Physical Review Letters* 64, 1196–1199, 1990.

[20] M. Hoffmann; M. Scherer; T. Hempel; A. Mardt; B. de Silva; B. E. Husic; S. Klus; F. Noé; et al. Deeptime: a Python library for machine learning dynamical models from time series data. *Machine Learning: Science and Technology* 3, 015009, 2022.

[21] M. K. Scherer; B. Trendelkamp-Schroer; F. Paul; G. Pérez-Hernández; M. Hoffmann; N. Plattner; C. Wehmeyer; J.-H. Prinz; F. Noé. PyEMMA 2: a software package for estimation, validation, and analysis of Markov models. *Journal of Chemical Theory and Computation* 11, 5525–5542, 2015.

[22] C. Schölzel. *nolds — Nonlinear measures for dynamical systems*, versão 0.6.3. https://github.com/CSchoel/nolds

[23] C. Bergillos. *ts2vg — Time series to visibility graphs*, versão 1.2.5. https://github.com/CarlosBergillos/ts2vg

[24] K. Jones et al. *ts2net — time series to network methods*, versão 0.9.0. https://github.com/kylejones200/ts2net

[25] J. Abonyi; M. Ferenczi; A. Kummer. *visibgraph — Visibility graphs of time series*, versão 1.0.1. https://complexsystemsintelligence.github.io/visibgraph/

[26] M. Rolim Sales et al. pynamicalsys: a Python toolkit for the analysis of dynamical systems. *Chaos, Solitons & Fractals* 201, 117269, 2025.

[27] L. T. K. et al. *PyRitz — Ritz method for transition paths and quasipotentials of rare diffusive events*, 2020. https://github.com/lukastk/PyRitz

[28] J. D. et al. *CriticalTransitions.jl* — large deviation theory. https://juliadynamics.github.io/CriticalTransitions.jl/

[29] L. Lyu et al. UPOsHam: a Python package for computing unstable periodic orbits in two-degree-of-freedom Hamiltonian systems. *Journal of Open Source Software*, doi:10.21105/joss.01684, 2019.

[30] L. B. Alves. *Teoria do Caos e Teoria dos Grafos: Encontrando Menores Caminhos e Padrões Prováveis*. Documento de trabalho, 2025 (em `teoria_do_caos_e_teoria_dos_grafos.md`).

[31] A. J. Viterbi. Error bounds for convolutional codes and an asymptotically optimum decoding algorithm. *IEEE Transactions on Information Theory* 13, 260–269, 1967.
