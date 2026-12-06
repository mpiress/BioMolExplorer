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
| Migração aplicada numa cópia amostrada | **35 snapshots, 18,18 GB**, em três tamanhos de projeto |
| Bytes devolvidos contra bytes prometidos pela simulação | **iguais nos três projetos** |
| Reconstruções byte a byte idênticas ao original | **35 de 35** (32 de 32 também idênticas decodificadas) |
| Limiar de `R_storage` para projeto sem histórico dominante | invertido: **bytes não autoritativos ≤ 30%**; medido 27,6% e 19,3% |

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

## A migração dos snapshots que já existem, aplicada numa cópia

O segundo item da #41. O mecanismo de duas etapas da ADR-010 já existia e estava
testado, mas não tinha ponto de entrada: `lifecycle.apply` só era chamada pelos
testes. Agora a migração do histórico tem comando próprio, e **só ela**:

```bash
python scripts/catalog_maintenance.py plan --project <id> --classes history_snapshots
python scripts/catalog_maintenance.py compact-history --project <id> --digest <digest> --yes
```

`compact-history` aplica uma única classe e não apaga nada: cada snapshot é
substituído por um equivalente verificado byte a byte, ou fica como estava. Sem
`--yes` ou sem `--digest` ele recusa; com um digest que não corresponde à
listagem atual, recusa também. Cada aplicação grava a linha em
`lifecycle_actions` e o arquivo de auditoria em `.history/cleanup/`.
`lifecycle.apply` foi dividida em `apply`, com a checagem de dono para a
aplicação, e `apply_project`, sem ela, para manutenção local — o mesmo par que
`plan`/`plan_project` já formava.

### Como foi medido, sem tocar no workspace real

O banco real foi aberto com `mode=ro` e copiado por `sqlite3.backup`; os
snapshots foram copiados para dentro do scratchpad e `project_locations`
reescrito para apontar para a cópia. Nada foi escrito no workspace do usuário.
Da cópia entraram todos os snapshots dos dois projetos menores e os três maiores
do projeto grande — 18,18 GB de arquivos reais.

| Projeto | Snapshots na cópia | Listados pela simulação | Bytes que a simulação prometeu | Bytes que a aplicação devolveu | Tempo |
| --- | ---: | ---: | ---: | ---: | ---: |
| grande (3 maiores) | 3 | 3 | 11.022.588.597 | **11.022.588.597** | 479,0 s |
| médio | 61 | 23 | 1.899.451 | **1.899.451** | 1,0 s |
| pequeno | 35 | 9 | 799.277 | **799.277** | 0,4 s |

Os bytes que a aplicação devolveu são exatamente os que a simulação havia
prometido, nos três casos — já descontados os blobs de etapas que a compactação
precisou escrever. Nos três maiores arquivos do projeto grande, 18.155.341.696 B
de snapshots passaram a 316.129.385 B mais 6.816.623.714 B de blobs: 60,7% de
redução nesse recorte, e o tamanho final de cada arquivo (105.364.643 B,
105.364.643 B e 105.400.099 B) é **exatamente** o que `assess` havia previsto
antes de qualquer escrita.

Nos projetos menores a simulação listou 32 dos 96 snapshots e deixou os outros
64 como estavam. Isso é a regra da classe, não uma falha: um snapshot cujas
execuções aparecem uma única vez não compensa, porque a referência custa mais do
que devolve.

### A prova byte a byte

Para cada snapshot compactado, o sha256 do arquivo original foi registrado antes
da migração. Depois dela, os bytes originais foram **reconstruídos** a partir do
arquivo compacto e dos seus blobs — por código próprio deste relatório, não por
`history_compaction._verify` — e o sha256 comparado.

| Medida | Resultado |
| --- | ---: |
| Snapshots migrados e verificados | **35**, em três tamanhos de projeto |
| Reconstruções byte a byte idênticas ao original | **35 de 35** |
| Também comparados decodificados, via `read_snapshot` | **32 de 32 idênticos** |
| Bytes de snapshot antes | 18.177.898.572 |
| Bytes de snapshot depois | 335.610.989 |
| Blobs de etapas escritos | 6.817.000.258 |

Os três arquivos do projeto grande não entram na comparação decodificada porque
não podem ser decodificados: são de 5,6 GB e 6,9 GB, e a ADR-009 registra
justamente isso como a razão de a compactação trabalhar por `mmap` e por faixas
de bytes. Para eles a prova é a byte a byte, que é mais forte: ela não depende de
o JSON ser decodificável.

Evidência: [`migration_on_a_copy.json`](migration_on_a_copy.json).

## O limiar de `R_storage`, reformulado

O quarto item. O limiar de **≥ 40%** continua valendo para um projeto cujo
histórico domina os bytes, e é atendido: 90,7% no projeto grande. Para um projeto
cujo histórico **não** domina, a métrica foi invertida, com a aprovação do dono
em 06/12/2026:

> Os bytes que um projeto guarda e que não são autoritativos — visões derivadas,
> restos e cópias materializadas de entradas — devem ser no máximo 30% dos seus
> bytes.

Medido na PHASE-08: 27,6% no small (55 MB de 199 MB) e 19,3% no medium (391 MB de
2.027 MB). Os dois atendem. É um teto, não um piso: ele melhora quando a
arquitetura deixa de duplicar — a #40 o reduziu diretamente — e não pode ser
atingido apagando resultados autoritativos do usuário, que é a única forma de
atingir o limiar antigo. Por isso o antigo não descrevia nada.

Uma correção ao relatório da PHASE-08, medida hoje: ele diz que esses dois
projetos não têm snapshots de histórico. Têm — 61 arquivos e 16,8 MB no medium,
35 arquivos e 5,8 MB no small. A conclusão não muda e passa a ser medição em vez
de ausência de pasta: 16,8 MB são 0,8% daquele projeto, e compactar todos os
snapshots dos dois devolve 1,90 MB (0,09%) e 0,80 MB (0,40%). O histórico não é
onde estão os bytes deles.

O registro de requisitos foi emendado com isso, e com a mudança de
`REQ-STO-006` para `IMPLEMENTED`. O `REQ-PERF-002` continua `BLOCKED`: a metade
do `R_storage` está resolvida, a outra metade — `S_comp`, `CHR` e `ACR` com
motores reais fora do projeto 1ABE, e a dinâmica molecular que não roda neste
ambiente — não.

## O último caminho que ainda copiava: a auditoria da execução

Medido na tabela por ação acima, o `execution` era o que sobrava: 16 eventos com
`before` completo, 8,54 GB, contra 6 eventos de 76 bytes. A razão era uma
condição no `pipeline.py`: só execuções de `consensus`, `docking_vina`,
`docking_dock6` ou `redocking` guardavam uma **referência** ao evento anterior;
todas as outras **liam esse mesmo snapshot** e gravavam uma cópia dele embutida.

As duas pontas da condição sempre leram a mesma fonte — o `after` do evento
anterior do histórico. O conteúdo da auditoria, portanto, é idêntico nas duas; o
que diferia era o preço. A condição foi removida: o `before` de toda execução
passa a dizer **qual** evento é o seu estado anterior, em vez de copiá-lo.

| Por evento de execução, projeto grande | Antes | Depois |
| --- | ---: | ---: |
| `before` | até 5,6 GB embutidos | **76 B de referência** |
| `after` | até 5,6 GB | 105,4 MB (compacto, desde a correção anterior) |

### O custo de identidade, e por que ele é zero

`pipeline.py` é lido diretamente por `stage_cache.implementation_digest`, então
essa identidade se move. Medido antes e depois, nas dezesseis operações:
`implementation_digest` passou de `68f968c7…` para `0b1657c7…` e **nenhum**
`operation_digest` mudou. O apelido auditado
`audit_2026_12_06_issue_41_execution_audit` mapeia o novo valor no anterior, com
a razão registrada, e `tests/test_processing_identity.py` confirma que a
identidade resolvida volta a ser `68f968c7…`. Nenhum checkpoint é invalidado.

Em `workspace.py`, o pedido explícito de `compact_runs=True` na gravação do
pipeline foi removido: ele era redundante desde que a forma compacta passou a
ser o padrão. A variável `compact_md` continua, porque o que ela realmente
decide é o ramo de dinâmica molecular logo abaixo.

## O que a #41 ainda pede

Nada em código. Os quatro critérios estão cobertos. O que fica para o dono é
aplicar a migração no workspace em uso: este relatório mede numa cópia e não
altera nada do que está em uso.
