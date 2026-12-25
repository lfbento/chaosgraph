# phase-space-reconstruction Specification

## Purpose

Reconstrói a geometria do atrator a partir de uma série temporal escalar usando coordenadas de atraso, estimando o atraso e a dimensão de imersão a partir dos próprios dados.

## Requirements

### Requirement: Incorporação por atraso
Dada uma série escalar, um atraso τ e uma dimensão de imersão m, o sistema SHALL produzir os vetores [x(t), x(t+τ), …, x(t+(m−1)τ)], em quantidade N − (m−1)τ, preservando a ordem temporal.

#### Scenario: Incorporação exata
- **WHEN** a série [1, 2, 3, 4, 5, 6] é incorporada com τ = 2 e m = 3
- **THEN** os vetores são [1, 3, 5] e [2, 4, 6]

#### Scenario: Série curta demais
- **WHEN** o comprimento N é menor ou igual a (m−1)τ
- **THEN** o sistema retorna erro informando o comprimento mínimo necessário

### Requirement: Estimativa do atraso pela informação mútua
O sistema SHALL estimar o atraso como o primeiro mínimo local da informação mútua entre x(t) e x(t+τ), calculada por histograma com 16 caixas, para τ de 1 até um teto configurável.

#### Scenario: Atraso no sistema de Lorenz
- **WHEN** o atraso é estimado a partir da componente x de uma série de Lorenz com 100000 amostras e intervalo de amostragem 0.01
- **THEN** o atraso estimado fica entre 5 e 40 amostras

#### Scenario: Ausência de mínimo local
- **WHEN** a informação mútua não tem mínimo local dentro do teto de atrasos
- **THEN** o sistema sinaliza que o atraso não foi encontrado e informa que τ deve ser fornecido explicitamente

### Requirement: Estimativa da dimensão de imersão por falsos vizinhos
O sistema SHALL estimar a dimensão de imersão como a menor dimensão m, de 1 até um teto configurável, em que a fração de falsos vizinhos mais próximos cai abaixo de um limiar configurável (padrão 1%). Um vizinho é falso quando a razão entre sua distância na dimensão m+1 e na dimensão m excede 15, excluindo vizinhos afastados no tempo por até (m−1)τ amostras.

#### Scenario: Dimensão no sistema de Lorenz
- **WHEN** a dimensão é estimada a partir da componente x de uma série de Lorenz com 100000 amostras, intervalo 0.01 e o atraso estimado
- **THEN** a dimensão estimada fica entre 3 e 5 e a fração de falsos vizinhos nela é menor que 1%

#### Scenario: Teto de dimensão insuficiente
- **WHEN** a dimensão é estimada para a componente x de Lorenz com teto de dimensão igual a 1
- **THEN** o sistema sinaliza que a dimensão não convergiu e informa que ela deve ser fornecida explicitamente

### Requirement: Validação da série de entrada
O sistema SHALL rejeitar séries vazias, de comprimento menor que 2, com valores não finitos ou constantes.

#### Scenario: Série constante
- **WHEN** é fornecida uma série com todos os valores iguais
- **THEN** o sistema retorna erro informando que a série é constante
