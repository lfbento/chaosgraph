# Design

## Context

A motivação está em `proposal.md` (teste do princípio de mínima ação, T1) e o contrato observável em `specs/action-study/spec.md`. O `chaosgraph` já tem tudo o que a medição precisa isoladamente: `network.py` (partição em grade, construção da rede, distribuição estacionária), `paths.most_probable_path` (ação `S*` e número de passos), `tpt.reactive_flux` (committors, fluxo reativo e taxa) e `report.py`/`cli.py`. Como nos changes anteriores, `openspec/specs/` está vazio (os changes anteriores não foram arquivados) e a capacidade nova é autossuficiente.

## Goals / Non-Goals

**Goals:**
- Medir, para famílias de pares (A, B), a taxa reativa normalizada e a ação do caminho mais provável, e testar a lei `ln k = −S* + b` com critério determinístico registrado antes do benchmark.
- Manter o custo baixo e o comportamento observável testável (rede montada por uma função própria; pares inválidos registrados sem interromper).

**Non-Goals:**
- Derivar a lei ou propor outra noção de ação dentro deste change.
- Ruído dinâmico, rampa, significância estatística formal ou inferência causal.

## Decisions

### D1. Definição das quantidades do par

Para cada par `(A, B)`:
- **ação** `S*` = custo do caminho mais provável de A a B, soma de `−ln P_ij` ao longo do caminho (`paths.most_probable_path`); **passos** = número de arestas do caminho;
- **fluxo reativo** `F` = `tpt.reactive_flux(...).rate` (fluxo que sai de A, soma de `π_i q⁻_i P_ij q⁺_j` sem auto-transições);
- **taxa normalizada** `k = F / π(A)`, a taxa de escape por passo condicionada a estar em A. É essa que entra na regressão: `F` carrega o fator `π(A)`, que não diz respeito à ação do caminho; como o fluxo de A→B se compara à probabilidade do caminho, a normalização põe as duas grandezas em "por passo em A". O resultado reporta `rate` e `normalized_rate`; a lei é testada sobre `normalized_rate`.
- **lacuna** `g = ln k + S*`: sob a lei `k ∝ e^{−S*}`, `g` deveria ser constante (o log do prefator).

Aposta declarada da lei: `ln k = 1·(−S*) + b`, ou seja, inclinação 1 na regressão de `ln k` contra `−S*`, com resíduo pequeno.

### D2. Ordem das verificações no par

`pair_metrics(network, sources, targets)`:
1. calcula o caminho (`most_probable_path`) — se falhar (destino inalcançável), par inválido com o motivo original (`inais...` da `AnalysisError`);
2. calcula o fluxo reativo (`reactive_flux`) — se falhar (estado sem alcance, π nulo no committor regressivo, conjuntos sobrepostos), par inválido com o motivo;
3. se `F <= 0` → inválido, motivo "sem fluxo reativo"; se `π(A) <= 0` → inválido, motivo "probabilidade estacionária nula em A";
4. caso contrário, registra `S*`, `steps`, `F`, `k`, `g`.

Validaér `InputError` e `AnalysisError` nas etapas 1–2 e transformar em par inválido: num estudo de 40 alvos ou de bairros de tamanho crescente uma degenerescência não deve derrubar a família inteira. As especificações exigem pares inválidos com motivo (identificador fora da rede, conjuntos sobrepostos, inexistência de caminho ou de fluxo).

Valores exatos para os cenários (medidos com `network_from_transition`, `reactive_flux` e `most_probable_path`):

| Caso | ação `S*` | passos | fluxo `F` | `π(A)` | `k` | lacuna `g` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `P = [[.5,.5,0],[.25,.5,.25],[0,.5,.5]]`, A={0}, B={2} | 2.0794415 | 2 | 0.0625 | 0.25 | 0.25 | 0.6931472 |
| `P = [[0,1,0],[0,.5,.5],[0,.5,.5]]`, A={0}, B={2} | 0.6931472 | 2 | 0 | 0 | — | — (inválido) |
| dois blocos desconectados, A={0}, B={3} | — | — | — | — | — | — (inválido: inalcançável) |
| A={0}, B={0} | — | — | — | — | — | — (inválido: devem ser disjuntos) |

### D3. Rede de referência

- Lorenz e Hénon: a trajetória gerada (3 e 2 colunas) é o próprio espaço de pontos; `partition_grid(pontos, divisions)` e `build_network(partição, lag=lag, dt=dt)`.
- Logístico: incorporação por atraso com `delay` e `dim` (padrões 1 e 2), depois partição e rede iguais.
- Transiente padrão igual ao do gerador do sistema (Lorenz 100, Hénon 1000, logístico 0); `--transient` explícito sobrepõe.
- Alternativa descartada: estimar atraso e dimensão automaticamente para o logístico (mais custo e mais pontos de falha); os valores são explícitos e registrados no resultado.
- `nearest_states(network, anchor, k)` usa distância euclidiana entre a ancoragem e `network.centroids`, desempata pelo índice; erro se a ancoragem não tiver tantas coordenadas quanto os centróides, se `k` não for inteiro positivo ou se `k > n_estados`.

Custo medido: no Lorenz com 100000 amostras, 20 divisões e defasagem 20 (754 estados), 40 pares de alvos levam ~4,7 s (construção da rede + 40 soluções esparsas de committor + 40 Dijkstras).

### D4. Famílias de pares

- **Alvos** (`targets_family(network, source_state, n_targets, seed)`): fonte única; candidatos = todos os estados exceto a fonte, em ordem; sorteio sem reposição com `np.random.default_rng(seed)`; alvos devolvidos em ordem crescente. `n_targets` maior que o número de candidatos → `InputError`.
- **Bairros** (`neighborhoods_family(network, anchor_a, anchor_b, sizes)`): para cada `k` da lista, `A = nearest_states(anchor_a, k)` e `B = nearest_states(anchor_b, k)`. Se A e B se sobrepuserem, o par correspondente é inválido pelo próprio `pair_metrics` (conjuntos devem ser disjuntos).
- **Resoluções**: a trajetória é gerada uma única vez (`load_points`); para cada `d` da lista, refaz-se `partition_grid(pontos, divisions=d)` e a rede, e aplica-se o bairro de tamanho `neighborhood` em torno das mesmas ancoragens; cada par carrega `divisions` e `network_states`.

### D5. Regressão e veredito

Sobre os pares válidos (com `S*` finito e `k > 0`):
- `x = −S*`, `y = ln k`; mínimos quadrados ordinários: `a`, `b`, resíduos `r_i = y_i − (a x_i + b)`;
- `residual_rms` = raiz da média dos quadrados dos resíduos (em nats);
- `se(a)` = `sqrt( SSE / (n − 2) / Sxx )`, com `SSE = Σ r_i²` e `Sxx = Σ (x_i − x̄)²`, quando `n > 2` e `Sxx > 0`; senão `None`;
- `R² = 1 − SSE / SST` (None se `SST = 0`).

Veredito, nesta ordem:
1. `inconclusivo` se `n < 5` ou amplitude de `S*` (`max x − min x`) < 1;
2. `compatível` se `|a − 1| ≤ 2·se(a) + 1e-9` **e** `residual_rms ≤ 0,5`;
3. `refutada` nos demais casos.

Justificativa dos limiares: `0,5` nats = fator `e^{0,5} ≈ 1,65` de tolerância no prefator — a lei só é interessante se o prefator variar pouco; `±2` erros-padrão é um intervalo descritivo de ~95% (não é teste formal; o veredito é triagem pré-registrada). O termo `+1e-9` evita que um ajuste exato com `se = 0` falhe por arredondamento de ponto flutuante.

Calibração (antes de fixar os limiares) no Lorenz com 100000 amostras, 20 divisões, defasagem 20, rede de 754 estados, semente 0:
- **alvos**: fonte = estado 239 (mais próximo de C₋ = (−8,485; −8,485; 27), `π = 1,00×10⁻⁴`), 40 alvos amostrados. `S* ∈ [4,73; 16,99]`, `ln k ∈ [−2,41; −0,09]`, correlação `S* × ln k` = −0,36, **inclinação = 0,086**, resíduo RMS = 0,669; lacuna média 12,0 com desvio 2,8 (não constante). Pelo critério: **refutada**.
- **bairros** em torno de C₋ e C₊ (tamanhos 1, 2, 3, 5, 10, 20, 50, 100): `S*` cai de 15,51 a 1,82 enquanto `ln k` fica entre −1,26 e −1,72; inclinação −0,028, resíduo 0,109. Bairros grandes mudam a fronteira dos conjuntos sem que a taxa acompanhe a ação; o número de estados em A entra via `π(A)`.
- **defasagem** 1, 5 e 20 com 12 alvos: inclinações −0,004, −0,001 e −0,030; `|r| ≤ 0,28`.
- **brinquedo** de 3 estados: números exatos de D2.

Os resultados já apontam que a forma simples é falsa nesse regime: com mistura rápida, o hitting-probability de A a B é dominado pelo peso estacionário e pelo número de caminhos, não pelo caminho mais provável (que tem ação 5–17 e probabilidade `e^{−S*} ≪ 10⁻²`, enquanto a taxa fica em `e^{−2,4}–e^{−0,1}`). O experimento mede a lei de forma uniforme nos três sistemas e nas resoluções; o veredito provável é `refutada`, e isso será registrado no README como resultado.

### D6. API, CLI e arquivos

`src/chaosgraph/action.py`:
- `load_points(system, *, length, dt, transient, seed, delay, dim) -> np.ndarray`;
- `build_study_network(system, *, length=20000, dt=0.01, transient=None, seed=0, divisions=20, lag=1, delay=1, dim=2) -> TransitionNetwork`;
- `nearest_states(network, anchor, k) -> list[int]`;
- `targets_family(network, source_state, n_targets, seed=0)`;
- `neighborhoods_family(network, anchor_a, anchor_b, sizes)`;
- `PairMetrics` (sources, targets, action, steps, rate, normalized_rate, gap, valid, reason) e `pair_metrics(network, sources, targets)`;
- `Regression` (n, slope, intercept, slope_standard_error, residual_rms, r2, verdict, reason) e `regress_pairs(metrics)`;
- `run_action_study(...) -> dict` orquestra as três famílias (incluindo reconstrução por resolução).

`results.json`:
```
{
  "study": {"system", "family", "length", "dt", "transient", "seed", "lag", "divisions", "delay", "dim", "settings": {...}},
  "pairs": [{"sources": [...], "targets": [...], "divisions": d, "network_states": n, "action": S*, "steps": n, "rate": F, "normalized_rate": k, "gap": g, "valid": true, "reason": null}, ...],
  "regression": {"n": ..., "slope": ..., "intercept": ..., "slope_standard_error": ..., "residual_rms": ..., "r2": ..., "verdict": "compatível|refutada|inconclusivo", "reason": "..."}
}
```

CLI `chaosgraph action`: opções `--system` (obrigatório), `--length` (padrão 20000), `--dt` (0.01), `--transient`, `--seed` (0), `--lag` (1), `--divisions` (20), `--delay` (1), `--dim` (2), `--family` (obrigatório: targets, neighborhoods, resolutions), `--source-state`, `--targets` (40), `--anchor-a`, `--anchor-b`, `--sizes` ("1,2,3,5,10,20"), `--neighborhood` (5), `--resolutions` ("8,10,12,15,20,25", seis pontos para que a família tenha ao menos os 5 pares exigidos pelo veredito), `--out` ("saida"). Ancoragens e listas chegam como texto separado por vírgula e são validadas com `InputError`; falta de `--source-state` em `targets` ou de ancoragens em `neighborhoods`/`resolutions` → código 2. Tudo é calculado antes de gravar (padrão do projeto).

`report.py`: `write_pairs_csv(results, out_dir)` gera `pairs.csv` com colunas `sources, targets, divisions, network_states, action, steps, rate, normalized_rate, gap, valid, reason` (conjuntos como inteiros separados por espaço; `None` → campo vazio; `valid` como `true`/`false`). `action_figure(results, out_dir)` gera `action.png`: dispersão de `S*` (x) contra `ln k` (y) dos pares válidos, reta ajustada `y = a(−x) + b` e reta de referência de inclinação 1 `y = −x + b`, mais painel de texto com o veredito; sem pares válidos, texto "sem pares válidos".

### D7. Por que não há placebo nem p-valor

Os pares de uma família compartilham a fonte (alvos) ou a trajetória (bairros/resoluções); são dependentes entre si. O veredito é uma triagem pré-registrada sobre o ajuste (inclinação e resíduo), não um teste de hipótese com nível de significância; o relatório entrega a dispersão e o CSV para reanálise. Alternativa: bootstrap por blocos/permutação dos resíduos — fora de escopo.

## Risks / Trade-offs

- **[A lei simples provavelmente não vale nesse regime]** → é uma predição falsificável: o veredito `refutada` com inclinação e resíduo é o resultado; os limiares foram fixados antes dos benchmarks (a calibração exploratória já os violava). O README registra a leitura: a ação do caminho mais provável não é o expoente da taxa; competição entre caminhos/mistura domina.
- **[A normalização por π(A) muda a conclusão?]** → `rate` e `normalized_rate` vão nos arquivos; a lei é testada sobre a normalizada (D1). Para a família de alvos com fonte única, normalizar é só um deslocamento constante (a inclinação não muda).
- **[Regressão em pares dependentes]** → descritivo, sem p-valor; dispersão e CSV abertos; o veredito é triagem.
- **[Sobreposição de bairros ou âncora fora do espaço dos centróides]** → pares sobrepostos ficam inválidos com motivo; âncora com dimensão errada é erro de entrada; o benchmark usa ancoragens e tamanhos validados.
- **[Custo em resoluções]** → uma geração de trajetória e reconstrução da rede por resolução; o número de pares é o da lista de resoluções (padrão 4).
- **[Diferentes sistemas com defaults diferentes]** → o estudo registra todas as opções efetivas em `results.json`; no logístico o espaço é a incorporação (atraso, dimensão), nos outros é a trajetória bruta.

## Migration Plan

Nenhuma migração: módulo, comando e duas funções de relatório novos; comando e arquivos anteriores intocados. Rollback: remover `action.py`, o subcomando e as funções de `report.py`.

## Open Questions

Nenhuma bloqueante. Outras noções de ação (quase-potencial, capacidade de corte, entropia de caminhos) e ruído dinâmico ficam para propostas futuras, condicionadas ao resultado deste estudo.
