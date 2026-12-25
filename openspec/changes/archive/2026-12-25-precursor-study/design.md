# Design

## Context

O `chaosgraph` já oferece os sistemas de referência (`systems.py`), a reconstrução por atraso e a rede de transições com espectro (`embedding.py`, `network.py`), perfil de motifs e irreversibilidade (`visibility.py`), substitutas (`diagnostics.py`), a escrita de `results.json` e figuras (`report.py`) e a CLI (`cli.py`). A motivação do estudo está em `proposal.md` (recomendação T2) e o contrato observável em `specs/precursor-study/spec.md`.

Não há `openspec/specs/` preenchido (o change `chaos-graph-analysis-tool` ainda não foi arquivado); por isso a capacidade nova é autossuficiente e não há delta em capacidade existente.

## Goals / Non-Goals

**Goals:**
- Protocolo determinístico e reproduzível que mede, para uma família de séries indexadas por um parâmetro de controle, indicadores de visibilidade e clássicos e emite um veredito explícito de precursor.
- Reutilizar ao máximo o que já existe (geradores, `motif_profile`, `irreversibility`, `spectrum`, `write_results`).
- Gravar resultados numéricos, CSV e figura; nunca gravar nada em caso de erro.

**Non-Goals:**
- Ruído dinâmico ou de observação, varredura com parâmetro em rampa, réplicas estatísticas, múltiplas transições numa mesma execução e significância formal.
- Derivação de lei ou teste de T1.

## Decisions

### D1. Varredura estacionária sobre uma grade de parâmetro

Para cada ponto μ de uma grade uniforme (`from`, `to`, `steps`, extremos inclusivos) gera-se uma série de comprimento fixo do sistema de referência com o parâmetro de controle em μ (ρ do Lorenz, a do Hénon, r do logístico), descartando o transiente. Alternativa considerada: uma única série com o parâmetro variando em rampa — mais próxima de monitoramento real, mas confunde o *lead* com o atraso de bifurcação (o sistema permanece no atrator antigo após μ_c) e exige detectar o instante da transição. Fica para depois; a grade é o que a recomendação pede e é reproduzível.

Uma transição por execução (`--transition`): a linha de base é definida no início da grade, o que exige que a janela escolhida contenha uma única transição e comece longe dela. O índice é o primeiro ponto da grade com parâmetro ≥ valor informado.

### D2. Indicadores

- **Clássicos:** variância populacional e autocorrelação de lag 1 (correlação de Pearson entre `x[:-1]` e `x[1:]`), as duas medidas usuais de *early warning*.
- **Visibilidade (HVG):** entropia de Shannon do perfil de motifs (em nats), excesso de motifs (D3) e irreversibilidade do HVG dirigido (função já existente). HVG e não NVG porque a irreversibilidade existente é definida sobre o HVG dirigido; NVG pode virar opção depois.
- **Lacuna espectral:** para cada ponto, embute-se a série escalar com `delay_embed` usando atraso e dimensão informados (`--delay`, `--dim`; padrões 1 e 2), particiona-se com `partition_grid(divisões)` e monta-se a rede com defasagem (`--lag`, padrão = atraso) via `build_network`; a lacuna é `1 − λ` para o maior autovalor real λ ∈ (0, 1) de `spectrum` (modos lentos reais, conforme `network.py`). Sem modo lento real ou com rede degenerada, a lacuna é nula. Custo medido: 0,06 s por ponto no Lorenz (134 estados; atraso 17, dimensão 3, 10 divisões, defasagem 17). Alternativa descartada: usar só o espectro; regimes periódicos não têm autovalor real em (0, 1) (órbita de período 2 → nulo), o que deixaria o indicador cego justamente na parte periódica.

Valores calibrados com as funções reais (base dos cenários da spec):

| Série | variância | AC1 | entropia | excesso | irreversib. | lacuna |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| logístico r = 3.4 (2000 amostras, transiente 2000, x0 = 0.3) | 0.0381 | −1 | 0 | 0.610 | 0 | nula |
| logístico r = 4.0 (mesma geração) | 0.1257 | 0.023 | 1.004 | 0.0075 | 0.360 | 0.707 (d=1, m=2, 10 div, lag 1) |
| 2000 valores uniformes (semente 0) | 0.0845 | −0.048 | 1.011 | 0.013 | 0.0066 | 0.693 |
| Lorenz x (3000 amostras, semente 0; d=17, m=3, 10 div, lag 17) | 59.86 | 0.998 | 0.115 | 0.643 | 0.0088 | 0.330 |

Observação que o estudo deve registrar: o excesso do logístico em r = 4 é quase nulo (0.0075), da ordem do ruído uniforme (0.013): o mapa é conjugado a um *shift* de Bernoulli e o perfil de motifs de 4 vértices fica quase igual ao de valores permutados. O excesso mede estrutura temporal contra a marginal (séries suaves dão ~0.64), não "caos". Por isso o relatório compara famílias de indicadores, não um indicador isolado.

Indicadores indefinidos (série constante ou com menos de 4 valores, variância nula para a autocorrelação, ausência de modo lento real) viram `null` no JSON e campo vazio no CSV; `validate_series` lança `InputError` para série constante, então o cálculo dos indicadores de visibilidade trata a série constante antes de chamar `motif_profile`/`irreversibility`.

### D3. Excesso de motifs sobre séries embaralhadas

`motif_excess(series, kind="hvg", n_surrogates=19, seed=0)`:
- perfil observado `f` = `motif_profile(series, kind)`;
- K permutações uniformes dos valores da própria série (mesmo gerador dos testes), perfil médio `s̄`;
- excesso = `0.5 · Σ |f_c − s̄_c|` sobre a união das classes (0, 5·L1 = distância de variação total).

Por que 0,5·L1: é igual ao total de frequência acima do esperado (e ao déficit, já que ambos somam 1), trata classes ausentes sem problemas e é limitado a [0, 1]; divergência de KL falha com zeros. K = 19 e semente padrão 0 dão reprodutibilidade e custo aceitável (19 perfis por ponto; no logístico 2000 amostras, ~0,05 s por perfil). Alternativa: contar motifs com p-valor por classe — mais caro e exige limiar arbitrário.

### D4. Critério de veredito e por que ele é descritivo

Dado o índice j da transição e a série de um indicador:
- `B = max(3, ⌊j/2⌋)`: primeira metade dos pontos anteriores à transição (mínimo 3), o que dá amostra sem usar a região que já pode estar se afastando. `B ≥ j` (j ≤ 3) é erro: faltam pontos para a linha de base.
- `m = mediana(base)`, `s = max(1.4826·MAD(base), desvio padrão(base))`. A mediana e o MAD protegem contra um ponto extremo na linha de base; o desvio padrão serve de piso quando o MAD é zero mas há variação.
- Desviado: `|v − m| > z·s`, z padrão 3, dois lados. Dois lados porque o documento não fixa direção para os indicadores de visibilidade; por simetria do critério, os clássicos também são avaliados assim (o sinal fica visível na curva; a teoria clássica espera alta).
- `lead` = número de pontos desviados consecutivos imediatamente antes de j (contando para trás a partir de j − 1). Vereditos: `precursor` (lead ≥ 2), `simultâneo` (lead = 1), `ausente` (lead = 0). `indisponível` se a linha de base tiver valor nulo ou `s = 0` (linha de base constante: sem escala não há limiar).

Consequências aceitas e documentadas:
- Regimes periódicos determinísticos sem ruído têm indicadores exatamente constantes (no logístico, AC1 = −1 e entropia = 0 para toda órbita periódica): em vez de transformar zero em sensibilidade infinita, o critério responde `indisponível`. É a razão para incluir também transições em regime caótico (Lorenz) no benchmark.
- Uma tendência suave ao longo de toda a grade pode ser classificada como `precursor` com lead grande. Não há controle de placebo: um placebo na metade da janela confunde-se com precursores genuínos de lead longo, e a posição seria arbitrária. O relatório entrega a curva e o lead; o benchmark mostra a tabela completa de indicadores e transições, e a leitura honesta é feita sobre ela.

Calibração do critério (logístico, 2000 amostras, transiente 2000, x0 = 0.3): janela r 3.40–3.46 com transição 3.44949 → variância `precursor` (lead 3); AC1, entropia e irreversibilidade `indisponível` (linha de base constante); excesso `simultâneo` (lead 1, por ruído de permutação). Janela 3.47–3.55 com transição 3.54409 → variância e AC1 `precursor` (lead 2), excesso `ausente`. O critério emite vereditos variados em dado real; os testes usam vetores sintéticos nos cenários da spec.

### D5. Lorenz parametrizado e condição inicial

`lorenz(n, dt=0.01, seed=None, transient=100.0, rho=28.0, initial=None)`:
- `rho` validada (`_positive_float`, mensagem cita o parâmetro);
- `initial`, se informado, é uma sequência de 3 números finitos e tem precedência sobre a semente; sem `initial`, semente nula → (1, 1, 1) (comportamento atual preservado); com semente → uniforme na caixa atual.

Por quê: há multiestabilidade — para σ = 10 e β = 8/3, o Hopf dos pontos fixos é em ρ_H = σ(σ+β+3)/(σ−β−1) = 24.7368, e o atrator estranho nasce em ρ_A ≈ 24.06 coexistindo com C± até ρ_H. Medição: com condição inicial (0.01, 0.01, 0.01), transiente 300 e 2000 amostras, ρ ≤ 24.05 cai no ponto fixo (std ≤ 0.03) e ρ ≥ 24.10 fica no atrator caótico (std ≥ 4.8); com (1, 1, 1), o caos transiente dura mais de 300 unidades para todo ρ ≥ 23.8. Sem fixar a condição inicial, a "transição" observada num ponto da grade seria artefato de bacia e transiente, não do sistema. Alternativa descartada: parâmetros novos numa função separada — parâmetros opcionais mantêm compatibilidade e não quebram os testes atuais.

### D6. Arquitetura e saídas

- `src/chaosgraph/precursor.py`: geração da grade e das séries (`generate_sweep`), cálculo dos indicadores por ponto (`point_indicators`), veredito (`precursor_verdict`), sumário por família (`summarize_families`) e orquestração (`run_sweep`). Dataclasses para `Sweep` e `Verdict` no estilo dos módulos existentes.
- `visibility.py`: `motif_excess`.
- `systems.py`: parâmetros novos de `lorenz`.
- `report.py`: `write_indicators_csv` (uma linha por ponto; coluna `parameter` + seis indicadores; `None` → campo vazio) e `precursor_figure` (painéis por indicador contra o parâmetro, linha vertical na transição e faixa da linha de base; Agg, PNG, dpi 120; falta de dados → painel "indisponível").
- `cli.py`: subcomando `sweep`. Opções: `--system {lorenz,henon,logistic}`, `--from`, `--to`, `--steps`, `--length` (padrão 5000), `--dt` (padrão 0.01), `--transient` (padrão: o do gerador, registrado no resultado), `--seed` (padrão 0), `--initial` (`x,y,z`, só Lorenz), `--transition`, `--z` (3.0), `--min-lead` (2), `--delay` (1), `--dim` (2), `--divisions` (10), `--lag` (padrão: atraso), `--surrogates` (19), `--out` (`saida`). Tudo é calculado antes de escrever arquivos (mesmo padrão de `report.py`); erro de entrada → `InputError` → código 2, stderr, nada gravado.
- `results.json` (via `write_results`: `json_ready` já converte não finitos em `null`): `sweep` (sistema, parâmetro, grade, comprimento, dt, transiente, semente, condição inicial), `indicators`, `transition` (`value`, `index`, `grid_value`) ou `null`, `verdicts` (por indicador: `verdict`, `lead_steps`, mediana e escala da linha de base) e `summary` (`visibility`, `classical`).

### D7. Famílias do sumário

- visibilidade: `motif_entropy`, `motif_excess`, `irreversibility`, `spectral_gap`;
- clássica: `variance`, `autocorrelation_lag1`.

O veredito da família é o mais forte na ordem `precursor` > `simultâneo` > `ausente`, ignorando `indisponível`; se todos forem indisponíveis, a família é `indisponível`.

## Risks / Trade-offs

- **[Sem ruído, indicadores clássicos degeneram em regimes periódicos]** → o critério marca `indisponível` em vez de limiar artificial; o benchmark inclui transições em regime caótico (Lorenz) e o README aponta a limitação. Ruído dinâmico fica para uma mudança futura.
- **[Multiestabilidade no Lorenz]** → condição inicial explícita e transiente ficam registrados no `results.json` e no README; o benchmark usa condição inicial próxima à origem para atravessar ρ ≈ 24,06.
- **[Linha de base curta para j pequeno]** → `j ≤ 3` é erro; o README recomenda transição na segunda metade da grade.
- **[Tendência suave global pode parecer precursor]** → sem placebo por conflito com leads longos; a curva e o lead vão no relatório; o veredito é descritivo, não p-valor, e os pontos da grade não são estatisticamente independentes.
- **[Custo da lacuna espectral]** → divisões configuráveis; medido 0,06 s por ponto no Lorenz (134 estados); redes degeneradas retornam nulo.
- **[Excesso não separa caos de ruído no logístico r = 4]** → documentado na calibração; a comparação é entre indicadores/famílias, não um indicador isolado.
- **[O resultado científico pode ser negativo]** → é o ponto: vereditos `ausente`/`simultâneo` nos benchmarks são registrados como resultado, não tratados como falha da ferramenta.

## Migration Plan

Nenhuma migração de dados: módulo e comando novos; `lorenz` ganha parâmetros opcionais com o mesmo comportamento padrão. Rollback: remover `precursor.py` e o subcomando, e os parâmetros opcionais de `lorenz`; nenhum consumidor existente depende deles.

## Open Questions

Nenhuma bloqueante. Ruído dinâmico, varredura em rampa, placebo para tendências suaves e significância formal ficam para propostas futuras.
