# #85 — o índice do produtor que o redocking reescrevia (09/12/2026)

Medições feitas no workspace de referência com o banco aberto em `mode=ro` e
`PRAGMA query_only`, e a simulação da manutenção rodada sobre uma **cópia** do
banco. Nada foi escrito no workspace do dono *nestas medições*; a aplicação
veio depois, com autorização e backup, e está na última seção.

## O censo

`the_two_digests_of_one_execution.json`. A unidade do censo é a de sempre: um
stage, e cada batch seu.

| | unidades |
| --- | --- |
| reusáveis | 1.981 |
| com manifesto divergente | **57** |
| com entrada de manifesto apontando para arquivo ausente | 0 |
| sem manifesto | 114 |

As 57 estão sobre **três arquivos**, todos de nome `pdb_codes.csv`, todos em
pasta de artefatos de `retrieve_structures`, e **todas as 57 são batches**.

## O que o rastro mostrou, e o que ele desmentiu

Para o mesmo arquivo, na mesma execução, no mesmo instante:

* o **batch** registra `a13bdd53…` — a tabela do produtor;
* o **stage** registra `382cc9ff…` — que é o que está em disco.

Duas hipóteses caíram aqui. Não foi a curadoria de falhas (`remove_failure`):
nenhuma ação `remove_failed_redocking` consta no workspace, e nenhuma das 57
unidades está marcada como curada. E não foi a tabela de RMSD do motor da camada
`caad`: o cabeçalho do arquivo em disco não tem coluna `RMSD`.

O escritor é o próprio `perform_redocking`, na gravação que reduzia o índice aos
pares que sobreviveram à preparação. Um stage re-registra o seu manifesto a cada
reuso, então os stages passaram a carregar o arquivo reduzido; os batches ficaram
com a tabela original e nunca mais foram reusados.

## A simulação do reparo

`dry_run_on_a_copy_of_the_catalog.json`.

| | |
| --- | --- |
| arquivos divergentes | 3 |
| restauráveis | 2 |
| relatados para o dono decidir | 1 |
| unidades que voltam a ser reusáveis | **38** de 57 |
| entradas de registro corrigidas | 76 |

A reconstrução é aceita somente quando o seu sha256 é igual ao digest que as
unidades danificadas registraram — e os três conferiram. Mesmo assim um deles
**não** é restaurado: o arquivo em disco tem duas linhas que a reconstrução não
explica (`1P0I,BUA,606,A,2.0` e `2WSL,EFS,1544,A,2.0`), uma delas a estrutura
publicada naquela mesma pasta. Conferir o digest não basta; restaurar ali
descartaria dados, e o caso fica relatado.

## Reproduzir

```
python scripts/catalog_maintenance.py plan-artifact-repair --data-dir <cópia> --yes
python scripts/catalog_maintenance.py repair-artifacts --data-dir <cópia> --yes --digest <digest>
```

A simulação só lê. A aplicação escreve nos artefatos e no catálogo, exige o
digest da simulação e recusa um digest vencido.

## A aplicação (10/12/2026)

Autorizada pelo dono depois do merge da PR #87, e com backup antes de qualquer
escrita: o banco pela API de backup do SQLite (7.658.061.824 B,
`integrity_check: ok`, 45 execuções conferidas) mais cópias das três pastas de
artefato e um `manifest.json` com os digests de antes, em
`~/.local/share/biomolexplorer-backups/2026-12-10-issue-85/`. Antes de aplicar
foi confirmado que nenhuma execução estava ativa e que nenhum processo mantinha
o banco aberto.

A simulação sobre o banco real deu **o mesmo digest** da que foi revisada na
cópia (`f1be724a…`): mesmos 3 arquivos, mesmas 2 restaurações, mesmo caso
relatado, mesmas 38 unidades e 76 entradas. Essa igualdade é a garantia de que o
que foi aplicado é o que foi revisado.

| | antes | depois |
| --- | --- | --- |
| unidades reusáveis | 1.981 | **2.019** |
| com manifesto divergente | 57 | **19** |

Restaurados: `b5fd6723…` (674 B, 34 linhas) e `a13bdd53…` (78 B, 2 linhas). As
19 unidades que continuam divergentes são o terceiro arquivo — o que perderia
`1P0I,BUA,606,A,2.0` e `2WSL,EFS,1544,A,2.0` —, que não foi tocado e está byte a
byte igual ao backup.

Conferido depois, por um censo independente do relatório da ferramenta:
`integrity_check: ok`, nenhum arquivo ausente, e a ação `repair_artifacts`
gravada em `lifecycle_actions` com o digest da simulação, sob
`action_id c04250e095c44ec98c5437b11579b8f9`.
