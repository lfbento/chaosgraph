# reference-systems Specification

## Purpose

Fornece séries temporais de sistemas caóticos com propriedades conhecidas (Lorenz, Hénon e mapa logístico), para uso direto como entrada da análise e como verdade conhecida nos testes.

## Requirements

### Requirement: Geração dos sistemas de referência
O sistema SHALL gerar séries do atrator de Lorenz (σ = 10, ρ = 28, β = 8/3), do mapa de Hénon (a = 1.4, b = 0.3) e do mapa logístico (x ↦ 4x(1 − x)), com comprimento, intervalo de amostragem (nos sistemas contínuos) e transiente descartado configuráveis.

#### Scenario: Mapa logístico exato
- **WHEN** é gerada uma série logística de comprimento 3 a partir de x0 = 0.3
- **THEN** os valores são [0.3, 0.84, 0.5376], com erro absoluto menor que 1e-12

#### Scenario: Componentes do sistema de Lorenz
- **WHEN** é gerada uma série de Lorenz com 10000 amostras e intervalo de amostragem 0.01
- **THEN** a saída tem 10000 linhas e 3 colunas (x, y, z), todos os valores são finitos e a coluna x assume valores positivos e negativos

### Requirement: Reprodutibilidade e integridade da órbita
Séries geradas com o mesmo sistema, parâmetros e semente SHALL ser idênticas. O gerador do mapa logístico SHALL abortar com erro se a iteração atingir exatamente 0 ou 1, pois a partir daí a órbita fica presa no ponto fixo 0.

#### Scenario: Mesma semente
- **WHEN** a série de Hénon é gerada duas vezes com a mesma semente e o mesmo comprimento
- **THEN** as duas séries são elementarmente idênticas

#### Scenario: Colapso numérico
- **WHEN** a iteração do mapa logístico produz um valor exatamente igual a 0 ou a 1
- **THEN** a geração falha com uma mensagem que informa a semente e o índice em que a órbita colapsou

### Requirement: Validação dos parâmetros de geração
O sistema SHALL rejeitar comprimento não positivo e intervalo de amostragem não positivo, com mensagem que nomeia o parâmetro inválido.

#### Scenario: Comprimento inválido
- **WHEN** é solicitada uma série de Lorenz com comprimento 0
- **THEN** o sistema retorna um erro que cita o parâmetro de comprimento e não produz série
