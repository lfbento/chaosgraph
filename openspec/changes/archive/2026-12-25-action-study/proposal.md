# Proposal

## Why

A pergunta de pesquisa T1 — o passo mais promissor rumo a uma relação quantitativa nova no formalismo — é se a taxa reativa de transição entre conjuntos A e B é controlada pela ação do caminho mais provável: `k_AB ≈ C·exp(−S*)`, com `S* = min Σ −ln P_ij` (os corredores da TPT seriam os instantons). O `chaosgraph` já calcula `k_AB` (TPT) e `S*` (`most_probable_path`) separadamente, mas nunca os confrontou. A calibração exploratória no Lorenz (754 estados, 40 alvos a partir do estado 239) deu sinal contrário ao esperado: ln k contra −S* tem inclinação 0,09 (não 1), e a taxa normalizada varia em −2,4 a −0,1 enquanto S* varia de 4,7 a 17 — a lei simples não parece valer nesse regime. O estudo formaliza o teste: se a relação aparecer em alguma família (alvos, bairros, resoluções), há uma lei quantitativa candidata; se não, o desvio é medido e registrado. Qualquer resultado é avanço; o plano nasce do resultado de T2 (precursor-study), que refutou a afirmação de motifs precursores.

## What Changes

- Nova capacidade `action-study`: para pares de conjuntos (A, B) de uma rede de transição, mede a ação S* (custo do caminho mais provável), o número de passos, o fluxo reativo total da TPT, a taxa normalizada k = fluxo / π(A) e a lacuna g = ln k + S*; gera famílias de pares (alvos amostrados a partir de uma fonte fixa; bairros de tamanho variável em torno de duas ancoragens; varredura de resolução da partição); ajusta ln k contra −S* com erro padrão e resíduo RMS; emite veredito determinístico (compatível, refutada, inconclusiva).
- Novo comando `chaosgraph action`, gravando `results.json`, `pairs.csv` e `action.png`.
- README com o protocolo, o critério e os resultados dos benchmarks (Lorenz, logístico e Hênon), incluindo a leitura de uma eventual refutação.

Fora de escopo: ruído dinâmico, varredura com parâmetro em rampa, outras noções de ação (quase-potencial, capacidade de corte, entropia de caminhos), derivação analítica da lei e prova formal de existência.

## Capabilities

### New Capabilities
- `action-study`: medição por par (A, B) da ação e da taxa reativa, famílias de pares e regressão com veredito do princípio de mínima ação em redes de transição de sistemas de referência.

### Modified Capabilities
- Nenhuma: os changes anteriores (`chaos-graph-analysis-tool` e `precursor-study`) ainda não foram arquivados, então `openspec/specs/` está vazio e não há specs para modificar. A rede de referência é montada por função nova desta capacidade (reutilizando gerador, incorporação e partição existentes), sem alterar o comportamento padrão de nenhum comando anterior.

## Impact

- Código: novo `src/chaosgraph/action.py`; `report.py` ganha `write_pairs_csv` e `action_figure`; `cli.py` ganha o subcomando `action`.
- Testes: novo `tests/test_action.py` e casos em `tests/test_cli.py`.
- Dependências e dados: nenhuma nova dependência; resultados sem NaN, pares inválidos registrados com motivo.
- Documentação: README com a seção do estudo de ação e tabelas de benchmarks.
