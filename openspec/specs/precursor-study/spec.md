# precursor-study Specification

## Purpose

Varre um parâmetro de controle de um sistema de referência através de uma transição e emite veredito falsificável sobre se indicadores de grafos de visibilidade — e clássicos — se afastam da linha de base antes da mudança de regime.

## Requirements

### Requirement: Varredura do parâmetro de controle
O sistema SHALL gerar uma série temporal por ponto de uma grade uniforme do parâmetro de controle do sistema de referência — ρ no Lorenz, a no Hénon, r no logístico — entre dois extremos, com comprimento, intervalo de amostragem, transiente, semente e, no Lorenz, condição inicial e ρ configuráveis, preservando a ordem crescente do parâmetro. No Lorenz, condição inicial explícita SHALL ter precedência sobre a semente.

#### Scenario: Grade uniforme
- **WHEN** é pedida uma varredura do mapa logístico com r de 3.40 a 3.60 em 5 pontos e 10 amostras
- **THEN** o resultado contém os parâmetros [3.4, 3.45, 3.5, 3.55, 3.6] e, para cada um, uma série de 10 amostras gerada com aquele r

#### Scenario: Parâmetros de varredura inválidos
- **WHEN** é pedida uma varredura com menos de 2 pontos ou com o extremo inicial maior ou igual ao final
- **THEN** o sistema retorna erro nomeando o parâmetro inválido e não gera séries

#### Scenario: Controle do Lorenz por ρ e condição inicial
- **WHEN** séries de Lorenz são geradas com ρ = 28 (padrão), com ρ = 30, e com condição inicial (0.01, 0.01, 0.01) usando duas sementes diferentes
- **THEN** ρ = 28 reproduz a série padrão, ρ = 30 produz série diferente, e as duas séries com condição inicial explícita são idênticas

#### Scenario: Validação do ρ
- **WHEN** é pedido ρ não positivo ou não finito
- **THEN** o sistema retorna erro que cita o parâmetro ρ

### Requirement: Indicadores clássicos e de visibilidade por ponto
Para cada ponto da grade, o sistema SHALL calcular sobre a série escalar: variância; autocorrelação de lag 1; entropia de Shannon, em nats, do perfil de motifs HVG; excesso de motifs sobre séries embaralhadas; irreversibilidade do HVG dirigido; e lacuna espectral da rede de transição do atrator incorporado (atraso, dimensão, divisões e defasagem configuráveis), igual a 1 − λ para o maior autovalor real λ em (0, 1). Indicadores indefinidos SHALL ficar nulos, sem interromper a varredura.

#### Scenario: Indicadores de uma órbita periódica
- **WHEN** os indicadores são calculados para o mapa logístico em r = 3.4 com 2000 amostras, transiente 2000 e x0 = 0.3, atraso 1, dimensão 2, 10 divisões e defasagem 1
- **THEN** a variância é 0.0381 com erro menor que 0.001, a autocorrelação de lag 1 é −1 com erro menor que 1e-6, a entropia e a irreversibilidade são 0, e a lacuna espectral é nula

#### Scenario: Indicadores do mapa logístico caótico
- **WHEN** os indicadores são calculados para o mapa logístico em r = 4.0 com 2000 amostras, transiente 2000 e x0 = 0.3
- **THEN** a entropia do perfil de motifs fica entre 0.9 e 1.1, o excesso de motifs fica abaixo de 0.02, a irreversibilidade fica acima de 0.3, a autocorrelação de lag 1 fica entre −0.1 e 0.1 e a variância é 0.1257 com erro menor que 0.005

#### Scenario: Lacuna espectral do Lorenz
- **WHEN** a lacuna espectral é calculada para a componente x de uma série de Lorenz com 3000 amostras e semente 0, atraso 17, dimensão 3, 10 divisões e defasagem 17
- **THEN** a lacuna espectral é 0.330 com erro menor que 0.02

#### Scenario: Indicadores indefinidos
- **WHEN** os indicadores são calculados para uma série constante de 50 zeros e para uma órbita periódica de período 2 com atraso 1 e dimensão 2
- **THEN** na série constante a variância é 0 e autocorrelação, entropia, excesso, irreversibilidade e lacuna espectral são nulos, e a lacuna espectral da órbita periódica também é nula

### Requirement: Excesso de motifs sobre séries embaralhadas
O sistema SHALL medir o excesso de motifs como metade da soma das diferenças absolutas entre o perfil de motifs HVG observado e o perfil médio de K permutações aleatórias dos valores da mesma série, com K e semente configuráveis. O valor fica em [0, 1] e é zero quando o perfil observado coincide com a média das permutações.

#### Scenario: Excesso de uma órbita periódica
- **WHEN** o excesso é calculado para o mapa logístico em r = 3.4 com 2000 amostras, transiente 2000, x0 = 0.3, 19 permutações e semente 0
- **THEN** o excesso fica acima de 0.5

#### Scenario: Excesso do mapa logístico caótico
- **WHEN** o excesso é calculado para o mapa logístico em r = 4.0 com 2000 amostras, transiente 2000, x0 = 0.3, 19 permutações e semente 0
- **THEN** o excesso fica abaixo de 0.02

#### Scenario: Excesso de valores independentes
- **WHEN** o excesso é calculado para 2000 valores uniformes independentes gerados com semente 0, 19 permutações e semente 0
- **THEN** o excesso fica abaixo de 0.03

#### Scenario: Excesso de uma série suave
- **WHEN** o excesso é calculado para a componente x de uma série de Lorenz com 2000 amostras e semente 0, 19 permutações e semente 0
- **THEN** o excesso fica acima de 0.5

### Requirement: Critério de veredito de precursor
Dada a transição no índice j (primeiro ponto com parâmetro ≥ valor) e a série de um indicador, o sistema SHALL tomar os primeiros B = max(3, ⌊j/2⌋) pontos como linha de base, com mediana m e escala s = max(1,4826·MAD, desvio padrão), marcar como desviado |v − m| > z·s (z padrão 3), contar o lead como os pontos desviados consecutivos imediatamente antes de j e classificar: precursor (lead ≥ 2), simultâneo (lead = 1), ausente (lead = 0) ou indisponível (nulo na linha de base ou s = 0).

#### Scenario: Indicador que antecipa
- **WHEN** os valores são [0, 0.1, -0.1, 0.05, -0.05, 0.02, 0, 0, 1.0, 1.2, 2.0] e a transição está no índice 10
- **THEN** o lead é 2 e o veredito é precursor

#### Scenario: Indicador simultâneo
- **WHEN** os valores são [0, 0.1, -0.1, 0.05, -0.05, 0.02, 0, 0, 0, 2.0, 2.1] e a transição está no índice 10
- **THEN** o lead é 1 e o veredito é simultâneo

#### Scenario: Indicador ausente
- **WHEN** os valores são [0, 0.1, -0.1, 0.05, -0.05, 0.02, 0, 0, 1.0, 0.0, 2.0] e a transição está no índice 10
- **THEN** o lead é 0 e o veredito é ausente

#### Scenario: Linha de base constante
- **WHEN** os valores são [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 2.0, 3.0] e a transição está no índice 8
- **THEN** o veredito é indisponível

#### Scenario: Valor nulo na linha de base
- **WHEN** a linha de base contém um valor nulo e a transição está no índice 8
- **THEN** o veredito é indisponível

#### Scenario: Transição sem linha de base
- **WHEN** a transição está no índice 3
- **THEN** o sistema retorna erro informando que faltam pontos para a linha de base

### Requirement: Sumário por família
O sistema SHALL resumir os vereditos de cada indicador em duas famílias: visibilidade — entropia e excesso de motifs, irreversibilidade e lacuna espectral — e clássica — variância e autocorrelação de lag 1. O veredito de uma família é o mais forte entre seus indicadores disponíveis, na ordem precursor, simultâneo, ausente; se todos estiverem indisponíveis, a família é indisponível.

#### Scenario: Visibilidade antecipa e clássica não
- **WHEN** os vereditos são entropia ausente, excesso ausente, irreversibilidade precursora, lacuna indisponível, variância simultânea e autocorrelação ausente
- **THEN** a família visibilidade é precursora e a clássica é simultânea

#### Scenario: Família sem indicadores disponíveis
- **WHEN** todos os indicadores de uma família estão indisponíveis
- **THEN** o resumo dessa família é indisponível

### Requirement: Comando de varredura
A CLI SHALL oferecer `chaosgraph sweep` com `--system` (lorenz, henon ou logistic), `--from`, `--to`, `--steps` e opções para comprimento, intervalo de amostragem, transiente, semente, condição inicial do Lorenz, transição, z, lead mínimo, atraso, dimensão, divisões, defasagem, número de permutações e pasta de saída. Entrada inválida SHALL terminar com código 2, mensagem em stderr e nenhum arquivo gravado.

#### Scenario: Varredura do logístico pela CLI
- **WHEN** a varredura é executada para o logístico com r de 3.40 a 3.46 em 13 pontos, 500 amostras, transiente 1000, transição 3.44949 e pasta de saída
- **THEN** o comando termina com código 0, e `results.json` traz a grade, os seis indicadores por ponto, o índice 10 da transição, os vereditos e o sumário

#### Scenario: Entrada inválida na CLI
- **WHEN** a varredura é executada com `--steps` igual a 1
- **THEN** o comando termina com código 2, escreve a causa em stderr e não grava `results.json`

#### Scenario: Varredura sem transição
- **WHEN** a varredura é executada sem informar a transição
- **THEN** `results.json` traz os indicadores e os campos de transição e de vereditos nulos

#### Scenario: Duas execuções iguais
- **WHEN** a mesma varredura é executada duas vezes com a mesma semente
- **THEN** os dois arquivos `results.json` têm conteúdo idêntico

### Requirement: Arquivos de saída da varredura
Uma varredura bem-sucedida SHALL gravar na pasta de saída `results.json` com grade, parâmetros, indicadores, transição, vereditos e sumário, `indicators.csv` com uma linha por ponto da grade e uma coluna por indicador, e uma figura `precursor.png` dos indicadores contra o parâmetro com a transição marcada. Valores indefinidos SHALL aparecer como nulo no JSON e como campo vazio no CSV.

#### Scenario: Arquivos da varredura
- **WHEN** uma varredura com transição termina com sucesso
- **THEN** `results.json` é um JSON válido sem NaN, `indicators.csv` tem 13 linhas de dados e as seis colunas de indicadores, e `precursor.png` tem tamanho maior que zero

#### Scenario: Indicador nulo nos arquivos
- **WHEN** um indicador é indefinido em um ponto da grade
- **THEN** ele aparece como nulo no JSON e como campo vazio no CSV
