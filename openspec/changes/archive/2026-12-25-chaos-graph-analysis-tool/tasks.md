# Tasks

## 1. Estrutura do projeto

- [x] 1.1 Criar o pacote `chaosgraph` em layout `src/` com `pyproject.toml` (`requires-python >= 3.12`; dependências `numpy`, `scipy`, `networkx`, `igraph` e `matplotlib`; `pytest` como dependência de desenvolvimento) e verificar com `uv sync` seguido de `uv run python -c "import numpy, scipy, networkx, igraph, matplotlib"`
- [x] 1.2 Definir o ponto de entrada de console `chaosgraph = chaosgraph.cli:main` e as exceções próprias `ChaosGraphError`, `InputError`, `EstimationError` e `AnalysisError`, e verificar com `uv run chaosgraph --help` e um teste que importa as exceções
- [x] 1.3 Configurar o pytest no `pyproject.toml` (testes em `tests/`), criar o README em português com a seção "Instalação" e verificar com `uv run pytest` passando e o comando documentado executando como escrito

## 2. Sistemas de referência

- [x] 2.1 Implementar os geradores `lorenz` (Runge-Kutta de ordem 4 com passo 0.005, intervalo de amostragem configurável e transiente de 100 unidades de tempo descartado), `henon` e `logistic`, com semente para a condição inicial, e verificar com os testes "Mapa logístico exato" (valores 0.3, 0.84, 0.5376 com erro menor que 1e-12) e "Componentes do sistema de Lorenz" (10000 linhas, 3 colunas, valores finitos, x positivo e negativo)
- [x] 2.2 Implementar a validação dos parâmetros de geração e a detecção de colapso do mapa logístico, e verificar com os testes "Comprimento inválido" (erro cita o parâmetro de comprimento), "Mesma semente" (duas séries de Hénon idênticas) e "Colapso numérico" (mensagem com semente e índice)
- [x] 2.3 Documentar os três geradores no README, na seção "Sistemas de referência", e verificar executando o exemplo documentado

## 3. Reconstrução do espaço de fase

- [x] 3.1 Implementar a incorporação por atraso e a validação da série de entrada (vazia, com menos de 2 valores, não finita ou constante), e verificar com os testes "Incorporação exata", "Série curta demais" e "Série constante"
- [x] 3.2 Implementar a estimativa do atraso pelo primeiro mínimo local da informação mútua (histograma de 16 caixas) com sinalização de ausência de mínimo, e verificar com os testes "Atraso no sistema de Lorenz" (atraso entre 5 e 40) e "Ausência de mínimo local" (série com informação mútua monotônica no teto)
- [x] 3.3 Implementar a estimativa da dimensão de imersão por falsos vizinhos (razão 15, janela temporal de (m−1)τ amostras, limiar de 1%) com sinalização de não convergência, e verificar com os testes "Dimensão no sistema de Lorenz" (dimensão entre 3 e 5 e fração menor que 1%) e "Teto de dimensão insuficiente"
- [x] 3.4 Documentar a reconstrução no README, com a ressalva de que a estimativa automática falha explicitamente quando não converge, e verificar executando o exemplo documentado

## 4. Rede de transição

- [x] 4.1 Implementar a discretização em grade e em k-means e a recusa da grade acima de 3 dimensões, e verificar com os testes "Duas regiões ocupadas", "Duas nuvens separadas" e "Grade em quatro dimensões"
- [x] 4.2 Implementar a contagem de transições com defasagem Δt, a ordem superior por r-gramas e a remoção dos estados sem transição de saída, e verificar com os testes "Contagem com defasagem 1", "Contagem com defasagem 2", "Grafo de De Bruijn de ordem 2" e um teste em que o estado final de uma sequência sem revisita é removido e listado
- [x] 4.3 Implementar a distribuição estacionária, o espectro e as escalas de tempo implícitas, ignorando autovalores reais a menos de 1e-6 de 1 além do primeiro, e verificar com os testes "Medida invariante do mapa logístico" (erro menor que 0.01 em relação à fórmula do arco-seno) e "Modo lento em cadeia de dois blocos"
- [x] 4.4 Implementar os pesos de aresta por objetivo (rota mais provável e tempo mínimo), e verificar com os testes "Peso logarítmico" e "Peso de tempo"
- [x] 4.5 Implementar o diagnóstico de células bipartidas por conectividade limitada pelo maior deslocamento entre amostras, e verificar com os testes "Dois ramos na mesma célula" (trajetória em duas dimensões que contorna o estado no intervalo) e "Estado compacto"
- [x] 4.6 Implementar a exportação da rede em GraphML com centróide, probabilidade estacionária e regime nos estados e probabilidade e fluxo reativo nas arestas, e verificar com um teste que relê o arquivo com `networkx` e confere os atributos
- [x] 4.7 Documentar a rede de transição no README, incluindo os pesos por objetivo e o significado do diagnóstico de células bipartidas, e verificar executando o exemplo documentado

## 5. Validação de Markov

- [x] 5.1 Implementar o teste de Chapman-Kolmogorov com validação cruzada nas metades da trajetória, o erro por qui-quadrado reduzido e a distância de variação total, e verificar com os testes "Metades idênticas", "Cadeia markoviana" (erro menor que 1.5 até k = 5), "Não markoviana em primeira ordem" (erro maior que 100 e distância 0.5), "Linhas determinísticas" e "Rede de primeira ordem do sistema de Lorenz" (erro maior que 2)
- [x] 5.2 Implementar o veredito com tolerância (padrão 1.5) e a recomendação de ajuste, e verificar com os testes "Veredito em ordem superior" e "Recomendação de ajuste"
- [x] 5.3 Documentar no README por que o veredito usa o qui-quadrado reduzido com validação cruzada e não a distância de variação total, e verificar executando o exemplo documentado

## 6. Detecção de regimes

- [x] 6.1 Implementar a contagem de regimes pela maior razão entre escalas de tempo implícitas consecutivas, e verificar com os testes "Cadeia de dois blocos", "Cadeia de mistura rápida" e "Sistema de Lorenz" (sugestão 2)
- [x] 6.2 Implementar o PCCA+ (solução fechada para k = 2 e maximização da metaestabilidade para k maior, com pertencimentos não negativos que somam 1), e verificar com os testes "Pertencimentos válidos", "Dois blocos" e "Lados do atrator de Lorenz" (pelo menos 70% de concordância com o sinal de x)
- [x] 6.3 Integrar Infomap e Leiden do `igraph` com pesos iguais às contagens de transição, sem auto-transições e com semente fixa, e verificar com os testes "Dois blocos" para cada método e "Reprodutibilidade" do Infomap
- [x] 6.4 Implementar a validação do número de regimes, e verificar com os testes "Número de regimes insuficiente" e "Mais regimes do que modos lentos"
- [x] 6.5 Documentar os três métodos no README, e verificar executando o exemplo documentado

## 7. Caminhos ótimos

- [x] 7.1 Implementar o caminho mais provável por Dijkstra com desempate pela menor sequência de identificadores e a validação de origem e destino, e verificar com os testes "Rota ótima em uma cadeia de quatro estados" (caminho [0, 1, 3], probabilidade 0.45), "Destino inalcançável", "Origem e destino sobrepostos" e um teste de empate entre dois caminhos de mesmo custo
- [x] 7.2 Implementar o caminho de tempo mínimo por busca em largura, e verificar com o teste "Atalho de baixa probabilidade"
- [x] 7.3 Implementar a decodificação de Viterbi com emissões gaussianas isotrópicas, e verificar com os testes "Observações sem ruído" e "Vantagem sobre a decisão sem memória"
- [x] 7.4 Documentar os três tipos de caminho no README, e verificar executando o exemplo documentado

## 8. Teoria de Caminhos de Transição

- [x] 8.1 Implementar os committors progressivo e regressivo por solução do sistema esparso e a verificação de que o destino é alcançável, e verificar com os testes "Cadeia de quatro estados" (q⁺ e q⁻ com erro menor que 1e-6) e "Destino inalcançável"
- [x] 8.2 Implementar o fluxo reativo `π_i · q⁻_i · P_ij · q⁺_j`, o fluxo líquido e a taxa reativa, sem auto-transições, e verificar com os testes "Conservação do fluxo" (0.0048912 nas três arestas do caminho) e "Auto-transições excluídas"
- [x] 8.3 Implementar a decomposição em corredores por gargalo máximo e a validação dos conjuntos A e B, e verificar com os testes "Duas rotas paralelas" (capacidades 0.2 e 0.133333, cobertura 1), "Fluxo concentrado em um corredor" e "Conjuntos vazios"
- [x] 8.4 Documentar a TPT no README, e verificar executando o exemplo documentado

## 9. Ciclos e dinâmica simbólica

- [x] 9.1 Implementar a enumeração de ciclos elementares com limite de comprimento na forma canônica, e verificar com os testes "Grafo completo em dois símbolos" (5 ciclos) e "Grafo acíclico"
- [x] 9.2 Implementar o ranqueamento de ciclos por fluxo esperado, e verificar com o teste "Ordem por fluxo esperado"
- [x] 9.3 Implementar os candidatos a órbitas periódicas pela janela de menor distância de retorno, e verificar com os testes "Órbita de período 2 do mapa logístico" (erro menor que 0.001) e "Ciclo sem ocorrência nos dados"
- [x] 9.4 Implementar a partição em símbolos por limiares e o grafo de transições permitidas reutilizando a rede de transição, e verificar com os testes "Partição binária", "Limiares fora de ordem", "Partição geradora do mapa logístico" e "Sequência periódica"
- [x] 9.5 Implementar a contagem de ciclos por período mínimo e a associação com os candidatos a órbitas, e verificar com os testes "Contagem no mapa logístico" (2, 1, 2 e 3), "Órbitas do mapa logístico" (erro menor que 0.001) e "Partição arbitrária"
- [x] 9.6 Documentar ciclos e dinâmica simbólica no README, deixando explícito que os ciclos são candidatos e só correspondem a órbitas em partição geradora, e verificar executando o exemplo documentado

## 10. Grafos de visibilidade

- [x] 10.1 Implementar a construção do NVG e do HVG por varredura com poda, e verificar com os testes "Série que distingue NVG de HVG", "Amostras consecutivas" e um teste que compara a varredura com a força bruta em 200 séries aleatórias de 300 pontos
- [x] 10.2 Implementar a distribuição de graus, e verificar com o teste "HVG de uma série aleatória" (desvio menor que 0.01 para os graus 2 a 6)
- [x] 10.3 Implementar a irreversibilidade pela divergência de Kullback-Leibler entre os graus de saída e de entrada do HVG dirigido, e verificar com os testes "Série reversível" e "Mapa logístico"
- [x] 10.4 Implementar o perfil de motifs de 4 vértices, e verificar com o teste "Série monotônica"
- [x] 10.5 Verificar o desempenho com um teste que constrói o HVG e o NVG de 1 milhão de pontos aleatórios em menos de 60 segundos
- [x] 10.6 Documentar os grafos de visibilidade no README, e verificar executando o exemplo documentado

## 11. Rede de recorrência

- [x] 11.1 Implementar a construção da rede de recorrência com janela de Theiler e subamostragem automática até 20000 vértices, e verificar com os testes "Pontos em linha" e "Janela de Theiler"
- [x] 11.2 Implementar a escolha automática de ε pela densidade de arestas alvo, e verificar com o teste "Densidade alvo"
- [x] 11.3 Implementar o coeficiente de agrupamento local, a transitividade global e a lista dos vértices de maior agrupamento, e verificar com os testes "Triângulo e caminho" (transitividade 0.75), "Vértice com um único vizinho" e "Sistema de Lorenz"
- [x] 11.4 Documentar a rede de recorrência no README, sem afirmar identificação de órbitas periódicas pelo agrupamento, e verificar executando o exemplo documentado

## 12. Targeting

- [x] 12.1 Implementar o grafo de recorrências por hash espacial com células de lado ε, e verificar com os testes "Arestas por vizinhança" (cinco arestas com os pesos listados) e "Última amostra"
- [x] 12.2 Implementar a órbita sombra pelo caminho de menor número de passos com desempate pela menor perturbação total, e verificar com os testes "Desempate pela perturbação" (caminho 0→5→10, saltos 0.001 e 0.004), "Atalho no mapa de Hénon" e "Alvo inalcançável"
- [x] 12.3 Implementar a validação dos pontos de partida e de alvo, e verificar com o teste "Alvo fora da trajetória"
- [x] 12.4 Documentar o targeting no README, com a ressalva de que cada emenda exige uma perturbação de até ε, e verificar executando o exemplo documentado

## 13. Diagnósticos de caos

- [x] 13.1 Implementar o expoente de Lyapunov pelo método de Rosenstein com a região de ajuste entre 25% e 75% do caminho até o patamar, e verificar com os testes "Sistema de Lorenz" (entre 0.75 e 1.0), "Mapa logístico" (entre 0.62 e 0.78) e "Mapa de Hénon" (entre 0.35 e 0.48)
- [x] 13.2 Implementar a sinalização de ausência de crescimento exponencial, e verificar com os testes "Ruído independente" e "Sinal periódico com ruído"
- [x] 13.3 Implementar a análise de estabilidade em grade de atrasos e dimensões, e verificar com o teste "Grade no sistema de Lorenz" (dispersão relativa menor que 0.2)
- [x] 13.4 Implementar as séries substitutas embaralhada e de fase aleatória (IAAFT), e verificar com os testes "Substituta embaralhada" e "Substituta de fase aleatória"
- [x] 13.5 Implementar a significância contra substitutas (escore padrão e valor p unilateral), e verificar com os testes "Definição da estatística" (escore 4.0 e p = 0.1) e "Irreversibilidade do mapa logístico" (p = 0.005)
- [x] 13.6 Documentar os diagnósticos no README, e verificar executando o exemplo documentado

## 14. Linha de comando e relatório

- [x] 14.1 Implementar a entrada por arquivo CSV (separador vírgula, cabeçalho opcional, colunas por nome ou índice) e por sistema de referência, e verificar com os testes "Leitura de CSV sem cabeçalho" e "Valor não numérico" (código 2 e linha do problema)
- [x] 14.2 Implementar o comando `analyze`, que encadeia reconstrução, discretização, rede, regimes, caminhos, TPT e validação de Markov, e verificar com os testes "Análise do sistema de Lorenz" e "Análise com origem e destino"
- [x] 14.3 Implementar os comandos `recurrence`, `visibility`, `symbolic` e `target`, e verificar com os testes "Rede de recorrência" e "Dinâmica simbólica"
- [x] 14.4 Implementar a gravação de `results.json` (sem NaN nem infinitos), `network.graphml` e das figuras em PNG, e verificar com os testes "Arquivos da análise" e "Arquivos das análises complementares"
- [x] 14.5 Implementar o tratamento de erros da CLI (código 0 em sucesso, código 2 em falha, nada gravado em falha), e verificar com o teste "Estimativa que não converge"
- [x] 14.6 Garantir a reprodutibilidade propagando a semente a todas as etapas, e verificar com o teste "Duas execuções iguais" (dois `results.json` idênticos)
- [x] 14.7 Escrever o guia de uso do README com um exemplo de cada comando e a descrição dos arquivos de saída, e verificar executando cada comando documentado

## 15. Verificação ponta a ponta

- [x] 15.1 Rodar a suíte completa com `uv run pytest` e confirmar que passa
- [x] 15.2 Conferir a rastreabilidade: para cada cenário das 14 especificações, existe um teste com o nome do cenário, verificado listando os cenários com `grep -r "#### Scenario" openspec/changes/chaos-graph-analysis-tool/specs` e comparando com os nomes dos testes

## Workflow follow-up

- Arquivar a mudança depois da revisão do projeto.
- Verificar o resultado do arquivamento.
