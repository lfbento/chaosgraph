# Proposal

## Why

O documento de referência (seção 3.D) afirma que motifs de grafos de visibilidade — subgrafos mais frequentes que em séries embaralhadas — funcionam como precursores de mudanças de regime. O `chaosgraph` hoje mede perfil de motifs e irreversibilidade para uma única série, num único ponto: a afirmação nunca foi testada. Ela é falsificável com o que já existe — basta varrer um parâmetro de controle através de uma transição conhecida e ver se os indicadores se afastam da linha de base antes dela. Testá-la é o passo mais barato para ir além de ferramenta: ou existe alerta antecipado sistemático e mensurável (uma lei), ou o documento é corrigido por dado. É a recomendação T2 do estudo, escolhida antes do princípio de mínima ação (T1).

## What Changes

- Nova capacidade `precursor-study`: varredura do parâmetro de controle de um sistema de referência (ρ do Lorenz, a do Hénon, r do logístico); indicadores por ponto da grade — de visibilidade (entropia e excesso de motifs, irreversibilidade, lacuna espectral) e clássicos (variância, autocorrelação de lag 1); critério determinístico de veredito de precursor (precursor, simultâneo, ausente ou indisponível) e sumário por família.
- Novo indicador de visibilidade: excesso de motifs sobre séries embaralhadas, em [0, 1].
- Novo comando `chaosgraph sweep`, com `results.json`, `indicators.csv` e figura dos indicadores contra o parâmetro.
- O gerador do Lorenz passa a aceitar ρ e condição inicial explícita, mantendo o comportamento padrão (ρ = 28; semente ou (1, 1, 1)).
- README com o protocolo e o resultado do benchmark nos sistemas de referência, qualquer que seja o veredito.

Fora de escopo: T1 (princípio de ação para transições), ruído dinâmico ou de observação, varredura com parâmetro em rampa, réplicas com ruído, refino numérico das transições e significância estatística formal.

## Capabilities

### New Capabilities
- `precursor-study`: varredura de parâmetro de sistemas de referência, indicadores clássicos e de visibilidade por ponto, excesso de motifs sobre séries embaralhadas, critério de veredito de precursor, sumário por família e comando `sweep`.

### Modified Capabilities
- Nenhuma: o change anterior (`chaos-graph-analysis-tool`) ainda não foi arquivado, então `openspec/specs/` está vazio e não há specs para modificar. As extensões do gerador do Lorenz e do indicador de excesso de motifs ficam especificadas dentro de `precursor-study`; o comportamento padrão existente não muda.

## Impact

- Código: novo `src/chaosgraph/precursor.py`; `systems.lorenz` ganha os parâmetros opcionais `rho` e `initial`; `visibility` ganha `motif_excess`; `cli` ganha o comando `sweep`; `report` ganha a figura e a escrita do CSV.
- Testes: novos `tests/test_precursor.py` e casos em `tests/test_systems.py` e `tests/test_visibility.py`; o teste de rastreabilidade continua cobrindo os cenários.
- Dados e dependências: nenhuma dependência nova; `results.json` com nulos que representam indicadores indefinidos.
- Documentação: README com protocolo, comandos e tables de benchmark.
