# Páginas livres do banco e localizações de projeto (#77)

As duas sobras de manutenção que a aplicação da #43 deixou e que nenhum caminho
do produto alcançava. Ambas passam a existir pelas duas etapas das outras
manutenções: uma simulação que informa exatamente o que mudaria e devolve o
digest daquele relatório, e uma aplicação que recalcula a simulação e recusa um
digest que já não corresponde.

- **Issue:** #77, desdobramento da #43.
- **Comandos:** `plan-vacuum` / `vacuum` e `plan-locations` / `reconcile-locations`
  em `scripts/catalog_maintenance.py`.
- **Código:** `src/biomolexplorer/workspace_maintenance.py`.
- **Quem conferiu:** mpiress (dono do repositório), com Claude Opus 5, em 08/12/2026.

## 1. Páginas livres

O SQLite só devolve páginas livres ao sistema de arquivos num `VACUUM`, e nenhum
caminho do produto o executava. Quem apagava muito resultado ficava com o
arquivo no tamanho do pico — 15,5% de um banco de 9,16 GB depois dos quatro
passos da #43.

A simulação é somente-leitura e não constrói `WorkspaceStore`, pelo mesmo motivo
que o `assess` não constrói: construir um migra o esquema, e um relatório não
pode alterar o que relata. Ela informa páginas livres, bytes, tamanho estimado
depois, **espaço temporário necessário** e espaço livre em disco.

Medido no workspace de referência, antes de qualquer coisa desta issue:

| | |
| --- | ---: |
| Arquivo | 7.658.061.824 B |
| Páginas | 1.869.644 de 4.096 B |
| Páginas livres | **0** (0,00%) |
| `auto_vacuum` | `none` |

Zero, porque o `VACUUM` da #43 ainda valia. Isso não torna o comando inútil: o
que faltava era **poder pedir**, com os números à frente. E o caso vivo apareceu
na mesma sessão — depois da reconciliação da seção 2, que apagou 207 linhas:

| | |
| --- | ---: |
| Arquivo | 7.658.061.824 B (inalterado) |
| Páginas livres | **177** (724.992 B, 0,01%) |
| Tamanho estimado depois | 7.657.336.832 B |
| Espaço temporário necessário | 8.423.868.006 B |

É exatamente o comportamento que a issue descreve: as linhas saíram, o arquivo
não encolheu. E é exatamente por isso que o `VACUUM` **não** roda sozinho:
reescrever 7,6 GB para devolver 725 KB não se justifica, e a simulação é o que
permite ver isso antes de pedir. O `VACUUM` não foi aplicado aqui.

### Por que não `auto_vacuum=INCREMENTAL`

Considerado, como a issue pede, e respondido no relatório em vez de aplicado:
mudar `auto_vacuum` num banco existente exige ele mesmo um `VACUUM` completo, e
a partir daí todo o banco passa a reservar páginas de ponteiro. Os números para
decidir pertencem ao relatório; a troca não. O campo `incremental_note` da
simulação diz isso e informa o modo atual.

### O que a aplicação prova

`reclaim_free_pages` recusa um digest que mudou, recusa se o espaço livre não
cobrir o arquivo mais 10%, e recusa um banco que já apresenta erro de
integridade — o `VACUUM` não é o passo certo nesse caso. Ela toma a contagem de
linhas de **todas** as tabelas e o `integrity_check` antes e depois, e informa
qualquer diferença. Um `VACUUM` que movesse uma linha seria defeito do SQLite e
não desta chamada; a asserção está aqui porque a operação reescreve o arquivo
inteiro e o relatório é tudo o que o dono tem para conferir.

## 2. Localizações de projeto

`WorkspaceStore.project_dir` lê `project_locations` e, sem linha, resolve por
`<raiz>/projects/<id>`. Duas assimetrias sobreviviam ali, e nenhuma manutenção
as alcançava.

### Remover só a linha não conserta nada

A issue redige a correção como "remover a linha de um projeto excluído sem
pasta". Medido: **isso não limpa o erro**. Sem linha, a resolução cai no caminho
padrão, que também não existe, então o `dangling_location` apenas se move. Pior,
o caso deixa de ser decidível — ver abaixo. Por isso a reconciliação apaga as
linhas do projeto, pelo mesmo `purge_rows` que o fluxo de exclusão usa: um
projeto já logicamente excluído e sem nada em disco não tem o que preservar.

### A armadilha que a medição numa cópia revelou

A primeira simulação rodou contra uma cópia do banco e propôs **apagar um
projeto cujos dados estavam intactos**. Na cópia, o caminho padrão cai dentro da
cópia, que não tem arquivo nenhum, então um projeto que resolve pelo padrão
aparece como pasta ausente. É o mesmo artefato que transformou uma medição
publicada em zeros, corrigida na #74.

A classificação foi corrigida por causa disso: **sem linha e sem pasta no
caminho padrão nada é removido**, porque essa leitura é indistinguível da de uma
cópia. Só uma linha gravada que nomeia uma pasta ausente é uma afirmação sem
ambiguidade sobre o workspace que se tem à frente. Um teste cobre exatamente
isso, copiando o banco e verificando que a cópia classifica como "só relatar".

### As quatro classes

| Classe | Situação | O que faz |
| --- | --- | --- |
| `purge_rows` | excluído, linha gravada, pasta ausente | apaga as linhas do projeto |
| `record_row` | pasta existe, sem linha | grava a linha; a resolução deixa de depender do padrão |
| `report_only` | não excluído e pasta ausente, **ou** sem linha e sem pasta | só relata |
| `none` | consistente | nada |

Um projeto **vivo** cuja pasta desapareceu é só relatado: isso é decisão do
dono, não de uma manutenção.

### Medição no workspace de referência

Medido primeiro com o banco copiado pela API de backup do SQLite a partir de uma
conexão `mode=ro`, com a raiz `projects` da cópia apontando por symlink para as
pastas reais, que são apenas lidas (`is_dir`). O banco real e as pastas reais
ficaram idênticos em tamanho e `mtime`.

| Projeto | Excluído | Linha | Pasta | Ação |
| --- | --- | --- | --- | --- |
| `44701cb5` | sim | sim | existe | `none` |
| `5187a2bd` | sim | sim | existe | `none` |
| `947c3e18` | não | sim | existe | `none` |
| `ba933e6a` | sim | **não** | existe | `record_row` |
| `f55932e9` | sim | sim | **ausente** | `purge_rows` |

A simulação executada depois no workspace real deu o mesmo resultado, o que
também valida o método do symlink.

### Aplicação

Com autorização explícita do dono e backup do banco antes
(`workspace-20261208-210622.sqlite3`):

- `f55932e9`, excluído em 05/10/2026 com a pasta ausente: **207 linhas**
  removidas, entre elas 7 execuções com 394.503 B de JSON, que referenciavam
  arquivos inexistentes. Nenhum byte em disco foi tocado, porque não havia
  nenhum.
- `ba933e6a`: linha de localização gravada, apontando para a pasta que já existia
  no caminho padrão. Nenhuma pasta foi movida.

Resultado, pela própria avaliação de integridade:

| | Antes da #43 | Depois da #43 | Depois da #77 |
| --- | ---: | ---: | ---: |
| Erros | 18 | 1 | **0** |
| Informativos | — | 3 | 3 |
| `clean` | não | não | **sim** |

Os três informativos são `retained_deleted_project`: projetos excluídos que
mantêm a pasta, que é o que a retenção da ADR-010 decide, não esta manutenção.

## Critérios de aceite

| Critério | Resultado |
| --- | --- |
| Simulação e aplicação para as páginas livres, pelas duas etapas | `plan-vacuum` / `vacuum`, com digest, verificação de espaço e de integridade |
| Caminho que reconcilie `project_locations` | `plan-locations` / `reconcile-locations`, quatro classes, aplicado no workspace real |
| Decisão sobre a linha ausente de um projeto com pasta | **gravar a linha**, porque o padrão resolvendo para dentro de uma cópia já custou uma medição publicada (#74) |
| Teste que cubra as duas assimetrias | oito testes, inclusive o que copia o banco e prova que a cópia não autoriza remoção |

## Testes

`tests/test_lifecycle_integrity.py`, classe `WorkspaceMaintenanceTests`:

- a simulação mede as páginas livres de um banco onde 4.000 linhas foram
  apagadas, não altera um byte, e o `VACUUM` as devolve com `integrity_check`
  ok, zero páginas livres depois e nenhuma contagem de linha alterada; repetido,
  informa que não há nada a devolver em vez de reescrever o arquivo;
- o `VACUUM` é recusado quando o espaço temporário não está lá;
- cada assimetria recebe o seu tratamento, e as duas que não devem ser tocadas
  — o projeto vivo sem pasta e o excluído que ainda tem pasta — não são;
- remover só a linha deixa o caso sem ação possível, que é a razão de ser do
  `purge_rows`;
- um projeto que resolve pelo caminho padrão **nunca** é apagado a partir de uma
  cópia;
- uma pasta que voltou é recusada pelo digest, e a releitura sob o lock cobre a
  corrida que o digest não alcança;
- o script oferece os dois pares em duas etapas, com `plan-vacuum` sem `--yes`
  por ser somente-leitura e os outros exigindo `--yes` e `--digest`.
