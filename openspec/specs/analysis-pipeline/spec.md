# analysis-pipeline Specification

## Purpose

Opera a análise ponta a ponta pela linha de comando: recebe uma série temporal ou um sistema de referência, executa as etapas escolhidas e grava resultados, grafo e figuras em uma pasta de saída.

## Requirements

### Requirement: Entrada de dados
A CLI SHALL aceitar uma série em arquivo CSV (uma coluna numérica por dimensão, separadas por vírgula, com cabeçalho opcional e colunas escolhidas por nome ou por índice) ou um sistema de referência pelo nome, com comprimento e semente.

#### Scenario: Leitura de CSV sem cabeçalho
- **WHEN** é informado um arquivo com as linhas "1,2", "3,4" e "5,6", sem cabeçalho
- **THEN** a série tem 3 amostras em 2 dimensões, com os valores do arquivo

#### Scenario: Valor não numérico
- **WHEN** o arquivo contém um valor que não é número
- **THEN** a CLI termina com código 2 e uma mensagem que informa a linha do problema

### Requirement: Comando de análise da rede de transição
O comando de análise SHALL executar, em ordem: a reconstrução do espaço de fase (a menos que atraso e dimensão sejam informados), a discretização, a matriz de transição, a detecção de regimes, os caminhos e a TPT quando origem e destino forem informados, e o teste de Chapman-Kolmogorov.

#### Scenario: Análise do sistema de Lorenz
- **WHEN** a análise é executada para o sistema de Lorenz com 100000 amostras
- **THEN** o relatório contém o atraso e a dimensão estimados, a matriz de transição, a distribuição estacionária, os regimes e o erro de Chapman-Kolmogorov por defasagem

#### Scenario: Análise com origem e destino
- **WHEN** a análise é executada informando um estado de origem e um de destino
- **THEN** o relatório contém, além do cenário anterior, o caminho mais provável, os committors e os corredores de transição

### Requirement: Comandos das demais arquiteturas
A CLI SHALL oferecer um comando para cada análise complementar — rede de recorrência, grafos de visibilidade, dinâmica simbólica e targeting —, e cada um deles SHALL gravar seus resultados na pasta de saída.

#### Scenario: Rede de recorrência
- **WHEN** o comando de rede de recorrência é executado para uma série com épsilon informado
- **THEN** o resultado contém o coeficiente de agrupamento local de cada vértice e a lista dos vértices de maior agrupamento, com seus instantes de tempo

#### Scenario: Dinâmica simbólica
- **WHEN** o comando de dinâmica simbólica é executado com um limiar
- **THEN** o resultado contém o grafo de transições permitidas e os ciclos por período mínimo

### Requirement: Arquivos de saída
Cada execução bem-sucedida SHALL gravar na pasta de saída o arquivo `results.json`, com todos os resultados numéricos e sem valores NaN ou infinitos, o arquivo `network.graphml`, com os estados e as arestas da rede construída, e as figuras em PNG.

#### Scenario: Arquivos da análise
- **WHEN** a análise da rede de transição termina com sucesso
- **THEN** `results.json` é um JSON válido, `network.graphml` traz centróide, probabilidade estacionária e regime em cada estado, e nenhuma figura tem tamanho zero

#### Scenario: Arquivos das análises complementares
- **WHEN** um comando de análise complementar termina com sucesso
- **THEN** `results.json` e as figuras correspondentes existem na pasta de saída

### Requirement: Códigos de saída
A CLI SHALL terminar com código 0 em sucesso e com código 2 quando a entrada ou os parâmetros forem inválidos ou quando uma estimativa automática não convergir, escrevendo a causa em stderr. Em caso de falha, nenhum arquivo de resultado SHALL ser gravado.

#### Scenario: Estimativa que não converge
- **WHEN** a estimativa automática da dimensão de imersão não converge
- **THEN** a CLI termina com código 2, informa que a dimensão deve ser fornecida explicitamente e a pasta de saída permanece sem `results.json`

### Requirement: Reprodutibilidade
Execuções com os mesmos argumentos e a mesma semente SHALL produzir resultados numéricos idênticos.

#### Scenario: Duas execuções iguais
- **WHEN** o mesmo comando é executado duas vezes com a mesma semente
- **THEN** os dois arquivos `results.json` têm conteúdo idêntico
