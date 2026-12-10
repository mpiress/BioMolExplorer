# #85 — o índice do produtor que o redocking reescrevia (09/12/2026)

Medições feitas no workspace de referência com o banco aberto em `mode=ro` e
`PRAGMA query_only`, e a simulação da manutenção rodada sobre uma **cópia** do
banco. Nada foi escrito no workspace do dono.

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
