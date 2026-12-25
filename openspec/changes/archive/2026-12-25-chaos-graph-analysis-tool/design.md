# Design

## Context

O projeto é novo: não há código, apenas este planejamento e o documento-fonte (ver `proposal.md` para a motivação). O ambiente disponível tem Python 3.12, 3.13 e 3.14, gerenciados pelo `uv`, e não há biblioteca científica instalada no interpretador do sistema além de `numpy`.

Para não fixar critérios de aceitação no escuro, os limiares das especificações foram calibrados com scripts descartáveis em `numpy`, executados durante o planejamento. Os resultados que embasam as decisões abaixo:

| Verificação | Resultado medido |
| --- | --- |
| Atraso por informação mútua, Lorenz (x, 0.01, 100000 amostras) | τ = 17 |
| Falsos vizinhos com critério de razão e janela (m−1)τ, Lorenz | m = 1: 99.7%, m = 2: 5.9%, m = 3: 0.0% |
| Falsos vizinhos com a segunda condição de Kennel et al. (tamanho do atrator), Lorenz | 0.0% já em m = 1 |
| Expoente de Lyapunov, Lorenz, grade τ ∈ {8, 17, 34}, m ∈ {3, 4, 5} | 0.845 a 0.883 (referência 0.9056) |
| Expoente de Lyapunov, mapa logístico e mapa de Hénon | 0.6926 (ln 2 = 0.6931) e 0.410 (0.4192) |
| HVG de série uniforme independente, graus 2 a 6 | 0.334, 0.222, 0.147, 0.100, 0.066 (teoria: (1/3)(2/3)^(k−2)) |
| Irreversibilidade do HVG (Kullback-Leibler), logístico e ruído | 0.379 e 0.00002 |
| Qui-quadrado reduzido de Chapman-Kolmogorov, cadeia de Markov verdadeira | 1.0 a 1.3 |
| Mesmo teste, rede de Lorenz (766 a 1684 estados, Δt de 5 a 40) | 5.6 a 20.8 |
| Erro de variação total bruto, mesma rede de Lorenz | 0.27 a 0.58, com piso de ruído de 0.12 a 0.47 |
| PCCA+ com k = 2 na rede de Lorenz (Δt = 20) | 82% dos estados no lado do centróide |
| Agrupamento local da rede de recorrência de Lorenz | vértices de maior agrupamento ficam mais longe dos pontos fixos (16.4 contra 11.5) |

## Goals / Non-Goals

**Goals:**

- Resultados reproduzíveis: toda aleatoriedade (sementes de k-means, Infomap, Leiden e substitutas) vem de uma semente informada.
- Biblioteca first, CLI fina: cada etapa é uma função que recebe arrays e devolve um resultado imutável, testável isoladamente.
- Cada afirmação numérica da ferramenta é ancorada em um sistema com verdade conhecida (mapa logístico, Lorenz, Hénon, cadeias de brinquedo).
- Custos compatíveis com 1 milhão de amostras e até algumas centenas de estados.

**Non-Goals:**

- Processamento distribuído ou em GPU, e séries com dezenas de milhões de amostras.
- Interface gráfica, publicação em índice de pacotes, empacotamento para Windows.
- Estimadores inéditos: cada método segue a referência citada em sua decisão.

## Decisions

### D1. Estrutura do pacote
Pacote único `chaosgraph` em layout `src/`, com um módulo por etapa (`embedding`, `network`, `regimes`, `paths`, `tpt`, `validation`, `cycles`, `symbolic`, `recurrence`, `visibility`, `targeting`, `diagnostics`, `systems`, `report`, `cli`). Funções puras sobre `numpy`, resultados em `dataclasses` congeladas.

*Alternativa rejeitada:* pipeline orientado a objetos com estado global — mais difícil de testar por etapa.

### D2. Dependências
`numpy`, `scipy`, `networkx`, `igraph` e `matplotlib`; `pytest` em desenvolvimento. O k-means vem de `scipy.cluster.vq.kmeans2` (com semente), e Infomap e Leiden vêm de `igraph` (`community_infomap` e `community_leiden`), que aceitam grafos dirigidos com pesos.

*Alternativa rejeitada:* `scikit-learn` e os pacotes `infomap` e `leidenalg` — quatro dependências a mais para o mesmo resultado.

### D3. Objeto central da rede de transição
`TransitionNetwork` reúne: identificadores e centróides dos estados, população, defasagem Δt, ordem r, contagens `C` e probabilidades `P` em formato esparso por linhas, com auto-transições, e a distribuição estacionária π. Toda análise seguinte recebe esse objeto. Estados sem transição de saída na defasagem escolhida são removidos antes de `P` e listados no resultado, porque produziriam linhas indefinidas.

### D4. Partição e ordem superior
Grade de Ulam para incorporação em até 3 dimensões; k-means nos demais casos ou sob pedido. Com ordem r, os estados passam a ser os r-gramas da sequência, e a contagem é idêntica — os algoritmos não distinguem ordem 1 de ordem superior.

### D5. Espectro e modos lentos
Autovalores por métodos esparsos quando a rede for grande. Só autovalores reais em (0, 1) definem escalas de tempo implícitas. Autovalores reais a menos de 1e-6 de 1, além do primeiro, são ignorados como modos lentos e provocam aviso de rede redutível: no protótipo eles apareceram com escalas de tempo de 1e12 passos e mascararam o modo de troca de lados do Lorenz.

### D6. Falsos vizinhos: só o critério de razão
Um vizinho é falso quando a razão entre a distância na dimensão m+1 e na dimensão m passa de 15, excluindo vizinhos afastados no tempo por até (m−1)τ amostras. A segunda condição de Kennel et al. (distância na dimensão superior comparada ao tamanho do atrator) não é usada: na calibração ela zerou a fração de falsos vizinhos já em m = 1 e esconderia a estrutura. A ausência de convergência é sinalizada, não contornada.

### D7. Regimes
A contagem sugerida descarta modos com escala de tempo menor ou igual ao intervalo entre transições — não sustentam regimes — e usa a maior razão entre escalas consecutivas (um modo lento sugere 2 regimes, nenhum sugere 1). No PCCA+, os pertencimentos são combinação linear dos autovetores dos modos lentos (à esquerda: a calibração deu 82% de concordância nos dois lados do Lorenz com o segundo autovetor de `P.T`, contra 56% com o autovetor à direita): solução fechada para k = 2 e, para k maior, maximização da metaestabilidade Σ ⟨y_c, P y_c⟩_π / ⟨y_c, e⟩_π sob as restrições de não negatividade e soma 1 (Weber e Kube), por otimização com restrições a partir de um simplex inicial factível. Infomap e Leiden recebem as contagens de transição como pesos, sem auto-transições, e com o gerador de números aleatórios do `igraph` semeado.

### D8. Caminhos e decodificação
Dijkstra próprio, com desempate determinístico pelo menor caminho em ordem lexicográfica: a implementação de `scipy` não garante qual caminho devolve em empates. O caminho de tempo mínimo é uma busca em largura. A decodificação de Viterbi trabalha em logaritmos, com emissão gaussiana isotrópica por estado, de variância estimada nos dados do estado e somada à variância do ruído informada.

### D9. Teoria de Caminhos de Transição
Os committors resolvem um sistema linear esparso no bloco intermediário; o committor regressivo usa a cadeia invertida `π_j P_ji / π_i`. O fluxo é `f_ij = π_i · q⁻_i · P_ij · q⁺_j`, sem auto-transições. Como o fluxo líquido é conservativo nos estados intermediários, a decomposição por gargalo máximo cobre 100% do fluxo quando repetida até não restar caminho. Se algum estado fora de A e B não alcança B, a análise falha com a lista desses estados, em vez de devolver committors sem sentido.

### D10. Validação de Markov com validação cruzada e qui-quadrado
A comparação usa dados disjuntos: `P(Δt)` estimada em uma metade da trajetória, contagens em k·Δt medidas na outra, e vice-versa. O erro é o qui-quadrado reduzido. A distância de variação total, que seria a escolha óbvia, é dominada pelo ruído de amostragem quando cada estado tem poucas contagens: na rede de Lorenz ela ficou em 0.27 com piso de ruído de 0.12, sem melhorar com resolução nem com defasagem. A distância de variação total continua no relatório, como medida interpretável; o veredito usa o qui-quadrado reduzido, com tolerância 1.5.

### D11. Ciclos, dinâmica simbólica e candidatos a órbitas
Os ciclos são as palavras fechadas primitivas até rotação (classes de órbitas periódicas do shift), na forma canônica que começa pelo menor identificador. Essa é a semântica que corresponde às órbitas periódicas — cada ciclo de período p é o itinerário de uma órbita de período p, com repetição de estados —, e `networkx.simple_cycles` não serve, porque só devolve ciclos sem repetição de vértices. A sequência de símbolos é tratada como uma sequência de estados comum, então o grafo simbólico é uma `TransitionNetwork` e reusa contagem, ciclos e ranqueamento. O candidato a órbita periódica de um ciclo é a janela de mesmo itinerário com a menor distância de retorno; no mapa logístico os candidatos ficaram a menos de 3e-5 das órbitas exatas.

### D12. Rede de recorrência
O número de vértices é limitado a 20000 por subamostragem automática, para manter o custo quadrático aceitável. Com ε ausente, o valor é o quantil das distâncias que produz a densidade de arestas alvo. O coeficiente de agrupamento sai de produtos esparsos de matrizes.

### D13. Grafos de visibilidade
Construção por varredura à direita a partir de cada ponto, com poda pelo máximo do sufixo, em vez de comparação de todos os pares. No HVG um ponto é visível enquanto supera o máximo corrente e esse máximo fica abaixo do valor de origem; no NVG enquanto a inclinação da reta supera a inclinação máxima corrente. Os testes comparam o resultado com a força bruta em séries pequenas aleatórias — a varredura só é aceita se coincidir com a definição.

### D14. Targeting
As arestas do grafo de recorrências são encontradas por hash espacial com células de lado ε, e não por todas as distâncias. O caminho mínimo usa o custo lexicográfico (número de passos, perturbação total). A perturbação entra só no desempate: seguir a trajetória sem perturbar tem custo zero, então minimizar a perturbação isoladamente devolveria sempre o caminho natural.

### D15. Diagnósticos de caos
No método de Rosenstein, a região de ajuste é o trecho em que a divergência média em logaritmo fica entre 25% e 75% do caminho entre o nível inicial e o patamar. A regra recuperou as três referências da tabela acima. Crescimento menor que 2 unidades em logaritmo, menos de 5 pontos na região ou R² abaixo de 0.98 marcam o expoente como não confiável. As substitutas de fase aleatória seguem o método IAAFT.

### D16. CLI e relatório
`argparse` com cinco comandos: `analyze`, `recurrence`, `visibility`, `symbolic` e `target`. A CLI traduz cada exceção do pacote em mensagem em português e código de saída 2, e só grava arquivos depois que toda a análise termina.

### D17. Idioma e erros
Código, identificadores e comentários em inglês; mensagens, ajuda e documentação em português do Brasil. Exceções próprias: `InputError` (dados ou parâmetros), `EstimationError` (estimativa automática que não converge) e `AnalysisError` (condições que impedem a análise, como destino inalcançável).

## Risks / Trade-offs

- [A rede de primeira ordem do Lorenz não é markoviana: qui-quadrado reduzido de 5.6 a 20.8 em todas as resoluções e defasagens testadas] → O veredito será "não markoviana", o que é o resultado correto; caminhos e TPT são aproximações e o relatório recomenda ordem superior. A limitação fica documentada no README, com o caso de "0011" como exemplo de correção pela ordem 2.
- [O PCCA+ com k maior que 2 depende de otimização não convexa] → Testes em cadeias de blocos conhecidos; a metaestabilidade obtida é reportada para o usuário avaliar.
- [Falsos vizinhos e Rosenstein são sensíveis a ruído] → Com ruído de desvio 1 no Lorenz, o expoente saiu 1.34 com R² 0.89 e foi marcado como não confiável; a análise de estabilidade expõe a variação.
- [Infomap e Leiden são estocásticos] → Semente fixa no gerador do `igraph`, com teste de reprodutibilidade.
- [A varredura dos grafos de visibilidade pode degenerar para custo quadrático] → Poda pelo máximo do sufixo e teste de tempo com 1 milhão de pontos.
- [O mapa logístico em ponto flutuante pode colapsar no ponto fixo 0] → O gerador aborta com erro ao atingir 0 ou 1 exatamente.
- [O documento associa agrupamento local a órbitas periódicas instáveis, e a calibração não confirmou isso] → A ferramenta entrega o perfil e o ranking sem afirmar que identificou uma órbita; a ressalva consta na proposta.
- [A rede de recorrência tem custo quadrático] → Teto de 20000 vértices por subamostragem.

## Migration Plan

Não há sistema em produção. A entrega é o pacote instalável com `uv sync`; a reversão é remover o pacote, sem dados a migrar.
