# Tasks

## 1. Lorenz parametrizado

- [x] 1.1 Adicionar a `systems.lorenz` os parâmetros opcionais `rho` (padrão 28.0; finito positivo, com erro que cita o parâmetro) e `initial` (três números finitos; quando informado, tem precedência sobre a semente; sem `initial`, o comportamento atual de `seed=None → (1,1,1)` e `seed → caixa uniforme` permanece), e verificar com os testes "Controle do Lorenz por ρ e condição inicial" e "Validação do ρ" em `tests/test_systems.py`, com os testes existentes do Lorenz passando sem edição

## 2. Excesso de motifs e indicadores

- [x] 2.1 Implementar `motif_excess(series, kind="hvg", n_surrogates=19, seed=0)` em `visibility.py` como 0,5·Σ|f − s̄| entre o perfil observado e a média de K permutações dos valores, e verificar com os testes "Excesso de uma órbita periódica", "Excesso do mapa logístico caótico", "Excesso de valores independentes" e "Excesso de uma série suave" em `tests/test_visibility.py`
- [x] 2.2 Implementar em `precursor.py` a grade uniforme de parâmetros e a geração das séries do sistema de referência (ρ do Lorenz, a do Hénon, r do logístico) com validação de `steps ≥ 2`, `from < to`, `rho`/`a`/`r` e condição inicial do Lorenz, e verificar com os testes "Grade uniforme" e "Parâmetros de varredura inválidos" em `tests/test_precursor.py`
- [x] 2.3 Implementar em `precursor.py` os indicadores por ponto — variância, autocorrelação de lag 1, entropia do perfil de motifs, excesso de motifs, irreversibilidade e lacuna espectral (1 − λ do maior autovalor real em (0,1) da rede de transição do atrator incorporado, com atraso, dimensão, divisões e defasagem configuráveis) — devolvendo nulo para série constante ou curta, autocorrelação com variância nula e ausência de modo lento real, e verificar com os testes "Indicadores de uma órbita periódica", "Indicadores do mapa logístico caótico", "Lacuna espectral do Lorenz" e "Indicadores indefinidos" em `tests/test_precursor.py`
- [x] 2.4 Implementar em `precursor.py` o critério de veredito de precursor (linha de base B = max(3, ⌊j/2⌋), mediana e escala s = max(1,4826·MAD, desvio padrão), desvio |v − m| > z·s com z padrão 3, lead de pontos desviados consecutivos antes de j, vereditos precursor/simultâneo/ausente/indisponível e erro quando B ≥ j), e verificar com os testes "Indicador que antecipa", "Indicador simultâneo", "Indicador ausente", "Linha de base constante", "Valor nulo na linha de base" e "Transição sem linha de base"
- [x] 2.5 Implementar em `precursor.py` o sumário por família (visibilidade: entropia, excesso, irreversibilidade e lacuna espectral; clássica: variância e autocorrelação de lag 1; mais forte entre disponíveis na ordem precursor > simultâneo > ausente; indisponível se todos forem), e verificar com os testes "Visibilidade antecipa e clássica não" e "Família sem indicadores disponíveis"

## 3. Comando de varredura, arquivos e figura

- [x] 3.1 Implementar em `report.py` a escrita de `indicators.csv` (coluna do parâmetro mais seis indicadores, nulo como campo vazio) e a figura `precursor.png` (painéis por indicador contra o parâmetro, linha da transição e faixa da linha de base, sem quebrar com indicadores nulos), e verificar com os testes "Arquivos da varredura" e "Indicador nulo nos arquivos" em `tests/test_cli.py`
- [x] 3.2 Implementar o subcomando `chaosgraph sweep` em `cli.py` com `--system`, `--from`, `--to`, `--steps`, `--length`, `--dt`, `--transient`, `--seed`, `--initial`, `--transition`, `--z`, `--min-lead`, `--delay`, `--dim`, `--divisions`, `--lag`, `--surrogates` e `--out`; calcular tudo antes de gravar e sair com código 2 sem arquivos em erro; e verificar com os testes "Varredura do logístico pela CLI", "Entrada inválida na CLI", "Varredura sem transição" e "Duas execuções iguais" em `tests/test_cli.py`
- [x] 3.3 Documentar o comando `sweep`, suas opções, o significado dos vereditos e a limitação da linha de base constante no README, e verificar executando o comando documentado como escrito

## 4. Benchmark e resultado científico

- [x] 4.1 Executar o benchmark do mapa logístico na transição 3.44949 (`uv run chaosgraph sweep --system logistic --from 3.40 --to 3.46 --steps 13 --length 2000 --transient 2000 --seed 0 --transition 3.44949 --out saida-precursor-logistic-3.449`) e na transição 3.54409 (`--from 3.47 --to 3.55 --steps 17 --transition 3.54409`), registrar no README a tabela de vereditos por indicador e família, e verificar relendo `results.json` de cada execução
- [x] 4.2 Executar o benchmark do Lorenz em ρ de 23.5 a 25.0 (`uv run chaosgraph sweep --system lorenz --from 23.5 --to 25.0 --steps 31 --length 5000 --dt 0.01 --transient 300 --seed 0 --initial 0.01,0.01,0.01 --transition 24.06 --delay 17 --dim 3 --divisions 10 --lag 17 --out saida-precursor-lorenz`) e registrar no README os vereditos e a ressalva de multiestabilidade e condição inicial, e verificar relendo `results.json`
- [x] 4.3 Escrever no README a leitura honesta dos benchmarks (o que precursor, simultâneo, ausente e indisponível significam; que em regime periódico sem ruído a linha de base é constante e o veredito é indisponível; que o excesso de motifs não separa caos de ruído no logístico r = 4), e verificar executando de novo os comandos documentados e conferindo os números da tabela contra os `results.json`

## 5. Verificação de integração

- [x] 5.1 Rodar a suíte completa (`uv run pytest tests/ -q`) e conferir a rastreabilidade de que cada `#### Scenario:` das specs tem um teste com o nome exato (`@scenario`), sem cenário órfão
- [x] 5.2 Rodar `openspec validate precursor-study --strict` e `uv run chaosgraph sweep --help`, confirmando que todos os checkboxes deste arquivo estão marcados e que a mudança está completa

## Workflow follow-up

- Arquivar a mudança `precursor-study` (e, antes dela, `chaos-graph-analysis-tool`, se ainda pendente) quando o usuário revisar e pedir.
- Se o benchmark apontar ausência de precursores, avaliar uma próxima mudança com ruído dinâmico ou varredura em rampa; se apontar precursores sistemáticos, formular o teste de uma lei (ex.: T1, princípio de mínima ação).
