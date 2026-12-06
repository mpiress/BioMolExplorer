# Histórico: a forma compacta passa a ser o padrão de escrita — 06/12/2026

Primeiro item da [#41](https://github.com/mpiress/BioMolExplorer/issues/41). A
forma compacta do snapshot existe e é lida desde a PHASE-07, mas era opcional na
escrita: dois chamadores a pediam e todos os outros gravavam a cópia completa
das execuções. A compactação do ciclo de vida recupera o que já está no disco;
ela não interrompe o crescimento. Este documento mede onde os bytes são
escritos hoje, por evento auditado, e registra a mudança do padrão.

| Medida | Resultado |
| --- | --- |
| Snapshots do projeto grande, no disco | **211,69 GB** em 463 arquivos |
| Escritos na forma completa | **419 arquivos, 206,05 GB (97,3%)** |
| Escritos na forma compacta | **38 arquivos, 4,63 GB** |
| Escritos como referência ao evento anterior | **6 arquivos, 456 B** |
| Ação que mais escreve | `pipeline`: **143,48 GB em 318 arquivos completos — 67,8% do total** |
| Maior snapshot completo, medido arquivo por arquivo | **6.922.020.934 B → 105.400.099 B na forma compacta (98,5% menos)** |
| Cinco maiores snapshots de `pipeline`, cada um | **5.616.660.381 B → 105.364.643 B (98,1% menos)** |
| Média por arquivo na forma compacta já gravada | **105,4 MB** — o mesmo valor que `assess` calcula para os arquivos completos |
| Blobs de execução no projeto grande | **32 arquivos, 9,77 GB** — compartilhados por todos os snapshots que repetem a execução |

## Método

Leitura apenas. O banco do workspace é aberto com `mode=ro` e
`PRAGMA query_only=ON`, nenhum `WorkspaceStore` é construído, e os snapshots são
classificados pelos primeiros 200 bytes de cada arquivo — a chave
`_compact_runs`, a chave `_snapshot_reference` ou nenhuma das duas —, sem
decodificar arquivos de centenas de megabytes. Cada arquivo é atribuído à ação
do seu evento em `project_history`, que é o que diz qual caminho de código o
escreveu.

Evidência: [`snapshot_inventory.json`](snapshot_inventory.json).

## Onde os bytes são escritos, por ação

| Ação | Lado | Forma | Arquivos | Bytes |
| --- | --- | --- | ---: | ---: |
| `pipeline` | before | completa | 159 | 71.921.771.448 |
| `pipeline` | after | completa | 159 | 71.561.474.657 |
| `execution` | after | completa | 16 | 12.607.007.122 |
| `rollback` | before | completa | 2 | 12.538.680.895 |
| `rollback` | after | completa | 2 | 11.233.319.647 |
| `execution` | before | completa | 16 | 8.540.097.836 |
| `remove_stage_results` | before | completa | 3 | 7.295.687.131 |
| `remove_stage_results` | after | completa | 3 | 6.898.735.103 |
| `pipeline` | before | compacta | 19 | 2.001.822.171 |
| `pipeline` | after | compacta | 19 | 2.001.819.605 |
| `curation` | after | completa | 1 | 1.570.895.408 |
| `curation` | before | completa | 1 | 1.570.894.599 |
| `curate_pdb_ligands` | after | completa | 24 | 657.088.990 |
| `curate_pdb_ligands` | before | completa | 24 | 657.088.196 |
| `execution` | after | compacta | 6 | 632.008.746 |
| `execution_order` | — | completa | 2 | 13.698 |
| `execution` | before | referência | 6 | 456 |
| `create` | after | completa | 1 | 433 |

## O mesmo arquivo nas duas formas

A tabela acima diz em qual forma cada snapshot foi gravado; ela não compara
estados iguais. Para isso, `history_compaction.assess` foi executado, somente
leitura, nos seis maiores arquivos completos do projeto grande: ele percorre o
arquivo por `mmap`, encontra o vetor `stages` de cada execução sem decodificá-lo
e calcula exatamente quanto o mesmo snapshot ocuparia na forma compacta.

| Ação | Lado | Bytes hoje | Bytes na forma compacta | Redução | Blobs referenciados |
| --- | --- | ---: | ---: | ---: | ---: |
| `rollback` | before | 6.922.020.934 | 105.400.099 | **98,48%** | 24, somando 6.816.623.714 B |
| `pipeline` | before | 5.616.660.381 | 105.364.643 | **98,12%** | 22, somando 5.511.298.379 B |
| `pipeline` | after | 5.616.660.381 | 105.364.643 | **98,12%** | 22, somando 5.511.298.379 B |
| `pipeline` | before | 5.616.660.197 | 105.364.459 | **98,12%** | 22, somando 5.511.298.379 B |
| `pipeline` | after | 5.616.660.196 | 105.364.458 | **98,12%** | 22, somando 5.511.298.379 B |
| `pipeline` | after | 5.616.660.195 | 105.364.457 | **98,12%** | 22, somando 5.511.298.379 B |

Duas coisas nesta tabela se confirmam uma à outra. A primeira é que o custo da
forma compacta **não cresce com o histórico**: os seis arquivos convergem para
105,4 MB, que é a média exata dos 38 snapshots compactos que o projeto já tem no
disco. A segunda é que os blobs que cada um referenciaria são os mesmos: os
22 vetores de 5,51 GB aparecem em cinco arquivos diferentes, e no disco inteiro
o projeto guarda 32 blobs somando 9,77 GB. É esse conteúdo que a forma completa
repetia por evento.

Evidência: [`largest_snapshots_assessed.json`](largest_snapshots_assessed.json).

## As duas medidas que decidem a mudança



1. **`pipeline` é a ação dominante** — 67,8% de todos os bytes de snapshot, em
   159 pares de arquivos. Ela passa por `WorkspaceStore.change`, e pedia a forma
   compacta só quando o bloco editado era de dinâmica molecular (os 38 arquivos
   compactos). Editar o pipeline com um bloco de dinâmica custava 105,4 MB;
   editar qualquer outro bloco, no mesmo projeto e no mesmo estado, custava até
   5,6 GB.
2. **A forma completa não é um resíduo de versões antigas.** 97,3% dos bytes
   estão nela, e os eventos que a escrevem são os de uso normal: editar o
   pipeline, concluir uma execução, remover resultados de um bloco, curar
   ligantes, restaurar.

## O que mudou

- `project_state.snapshot` e `project_state.record` têm `compact_runs=True` como
  padrão, e `WorkspaceStore.change` repassa o valor em vez de montar o marcador.
- O marcador `_compact_runs` passou a ser escrito por `snapshot`, e não por cada
  chamador. Antes, um chamador que pedisse a forma compacta e esquecesse o
  marcador gravaria um estado compacto que não se declara como tal; havia quatro
  chamadores de `snapshot` fora de `change` e `record` nessa situação. O
  marcador continua sendo a primeira chave do arquivo, porque
  `history_compaction` e `project_archive` o procuram num prefixo em vez de
  decodificar um arquivo de gigabytes.
- A exportação `.bme.zip` passou a pedir `compact_runs=False` explicitamente. O
  pacote deixa `.history/run-stages` de fora de propósito e expande todo
  snapshot compacto que carrega; uma referência no estado do próprio manifesto
  apontaria para um blob que o pacote não leva, e a importação lê essas
  execuções como lista. Há teste para isso.
- `caad/`, `wrappers/`, `kernel/` e `pipeline.py` não foram tocados. Nenhuma
  identidade de processamento se move, nenhum checkpoint é invalidado, nenhum
  apelido auditado é necessário.

## O que não mudou

- **A forma completa continua sendo lida.** `read_snapshot` resolve as duas,
  segue cadeias de `_snapshot_reference` e confere o digest de cada blob antes
  de usá-lo. Um projeto gravado por uma versão anterior continua abrindo e
  restaurando.
- **Compactar um snapshot que já existe continua sendo opcional e confirmado.**
  É a classe `history_snapshots` do ciclo de vida (ADR-010), fora das classes
  padrão, com simulação, digest da listagem e registro auditado. A emenda à
  [ADR-009](../../adr/0009-project-migration-and-compatibility.md) separa as
  duas decisões: gravar um snapshot novo e reescrever um que já existe.
- **O ciclo de vida não lista um snapshot que não compensa.** Um projeto cujas
  execuções apareçam uma única vez não entra na classe, porque a referência
  custa mais do que devolve. Isso já era verdade e agora é o caso comum, já que
  a única forma completa que resta num projeto novo é a que nenhuma versão
  atual escreve.

## O que a #41 ainda pede

Este item cobre o primeiro critério de aceitação. Continuam abertos: migrar os
snapshots existentes pelo caminho de dois passos da ADR-010, provar a restauração
byte a byte numa amostra por tamanho de projeto, e rever o limiar de `R_storage`
para projetos sem histórico.
