# Acesso unificado a dados e armazenamento analítico: PHASE-05 — 02/12/2026

PHASE-05 de #6 ([#12](https://github.com/mpiress/BioMolExplorer/issues/12)),
sobre o catálogo da [PHASE-01](../phase_01_identity_catalog_2026-11-28/README.md)
e o `ArtifactManager` da [PHASE-02](../phase_02_content_store_2026-11-28/README.md).
Branch `feat/phase-05-data-access`, a partir de `origin/test`.

As decisões da fase estão em
[ADR-006](../../adr/0006-analytical-dataset-storage.md) (armazenamento
analítico) e [ADR-007](../../adr/0007-unified-data-access.md) (interfaces de
acesso).

| Medida | Antes | Agora |
| --- | --- | --- |
| Testes da fase | — | **39** (`tests/test_data_access.py`) |
| Endereço de uma tabela | execução, etapa e arquivo | **ocorrência do catálogo ou entidade** |
| Equivalência com os leitores, projetos reais | — | **4.352 tabelas, 22.320 páginas, 0 divergências** (4 projetos) |
| Custo do serviço sobre o leitor | — | **1,6 a 2,6 ms por página**, constante |
| Página de tabela indexada | lê o CSV quando o leitor não tem cache | **0 bytes do CSV, 0 linhas decodificadas** |
| Formato colunar | não avaliado | **medido e recusado** (ADR-006) |
| Projeção de leitura ausente (F-14) | 29 de 52 execuções | preenchimento disponível, **não executado no workspace real** |

## O que já existia, e o que faltava

Os leitores (`CompoundTables`, `DockingResults`, `ResultTables`) e o
`ResultIndex` já serviam páginas corretas, com ordinais, nulos por último e
empates na ordem original. O catálogo da PHASE-01 já respondia por entidade,
conteúdo, produtor e linhagem, e o `ArtifactManager` já resolvia uma ocorrência
para conteúdo verificado por hash.

Faltava a camada que une as duas coisas. `data_access.QueryService` traduz um
endereço lógico para o leitor que a interface usa naquela etapa e devolve a
página dele. Não há parsing novo: a equivalência é uma propriedade da
construção, e a validação abaixo confirma que ela se mantém nos dados reais.

## Equivalência dourada nos projetos de referência

`scripts/benchmark_data_access.py` abre o workspace real **somente leitura** e
reproduz as execuções selecionadas num workspace descartável, **sob outra
raiz**: o JSON da execução, o pipeline atual do projeto, as linhas reais do
catálogo (`artifact_instances` e `artifact_entities`) e cópias dos CSV. O
pipeline é necessário porque é ele que decide quais saídas salvas a interface
mostra; sem ele, uma execução recente aparece inteira como removida. Os arquivos são copiados, não ligados,
porque um link altera o `ctime` do inode original e invalidaria os índices do
próprio usuário.

Para cada CSV publicado, `QueryService.table` é comparado com o leitor da etapa
em várias páginas: primeira, profunda, ordenada nos dois sentidos por uma
coluna numérica e por uma textual, com busca, e percorrida pelo cursor. A
primeira página também é comparada com o arquivo-fonte, e a versão com o
SHA-256 dele. Como tudo roda sob outra raiz, cada resposta igual é também uma
prova de independência do layout (AC-05-01).

| Projeto | Execuções | CSV copiados | Tabelas comparadas | `ResultTables` | `CompoundTables` | `DockingResults` | Indexadas | Não expostas | Páginas | Divergências | Divergências com a fonte | Tempo |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| small | 1 | 135 (47,9 MB) | 129 | 119 | 10 | 0 | 5 | 6 | 667 | 0 | 0 | 1 min |
| medium-history | 1 | 240 (72,5 MB) | 238 | 231 | 7 | 0 | 4 | 2 | 1.210 | 0 | 0 | 1 min |
| medium | 2 | 236 (547,9 MB) | 231 | 223 | 8 | 0 | 8 | 5 | 1.179 | 0 | 0 | 1 min |
| large | 1 | 3.771 (248,4 MB) | 3.754 | 3.737 | 12 | 5 | 54 | 17 | 19.264 | 0 | 0 | 188 min |
| **Total** | | | **4.352** | | | | | **30** | **22.320** | **0** | **0** | |

"Não expostas" são arquivos que o leitor da etapa recusa ao usuário, por
exemplo uma tabela aninhada de receptor. O serviço recusou cada uma delas
também; um serviço que as servisse contaria como divergência de exposição.

Nenhuma divergência, nem com o leitor nem com o arquivo-fonte.

## `R_query`

Mediana de 7 repetições, página de 25 linhas ordenada pela coluna de escore
quando existe. "Leitor" é a chamada direta ao leitor; "serviço", a mesma página
por ocorrência; "frio", um `QueryService` novo a cada chamada, sem nenhum cache
do processo; "localizar", a tradução de ocorrência para endereço físico.

| Projeto | Tabela | Tamanho | Leitor (ms) | Serviço (ms) | Custo do serviço (ms) | Frio (ms) | Localizar (ms) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| small | em memória | 368 KB | 3,4 | 5,2 | 1,7 | 22,1 | 1,4 |
| small | indexada | 22,2 MB | 11,5 | 13,3 | 1,8 | 46,5 | 1,4 |
| medium-history | em memória | 340 KB | 16,3 | 18,0 | 1,6 | 64,9 | 1,4 |
| medium-history | indexada | 37,3 MB | 17,0 | 18,7 | 1,7 | 64,0 | 1,4 |
| medium | em memória | 311 KB | 3,5 | 5,2 | 1,7 | 39,8 | 1,4 |
| medium | indexada | 38,9 MB | 4,0 | 5,9 | 1,9 | 21,8 | 1,4 |
| large | em memória | 491 KB | 7,2 | 9,8 | 2,6 | 2337 | 2,3 |
| large | indexada | 8,8 MB | 8,3 | 11,0 | 2,6 | 2370 | 2,3 |

Escores de docking de um composto (`docking_scores`, o composto mais docado do projeto):

| Projeto | Linhas | Completo | Tempo (ms) |
| --- | ---: | --- | ---: |
| large | 6 | sim | 2375 |

O custo do serviço é constante, cerca de 2 ms por página: a verificação de
acesso, uma consulta indexada ao catálogo e a escolha do leitor, em cache
contra a revisão da execução. Ele não cresce com o tamanho da tabela nem com o
da execução, mas só depois da correção descrita a seguir.

### Dois achados: custos por página que cresciam com a execução

A primeira rodada mediu dois desvios. No medium-history, o próprio leitor
levava cerca de 95 ms por página, tanto na tabela de 340 KB quanto na de 37 MB.
No projeto grande, o serviço somava cerca de 110 ms ao leitor, que já levava
130 ms. Nos dois casos, o tempo acompanhava a execução, e não a tabela. As
causas eram duas, independentes.

**A revisão de uma execução lia o JSON inteiro.** Toda página verifica a
revisão da execução para validar os caches, e essa consulta lê `runs.updated`.
Na linha de `runs`, essa coluna fica gravada **depois** de `stages`, o JSON da
execução, que chega a 733 MB no projeto grande. Para alcançá-la, o SQLite
percorre toda a cadeia de páginas de overflow do JSON: ler `status`, que fica
antes, custava 0 ms; ler `updated`, 101 ms. O serviço pagava isso uma vez, o
leitor de novo, e a projeção de leitura uma terceira vez nas chamadas frias.

A correção é o índice de cobertura `runs_metadata`, com todas as colunas de
`runs` exceto `stages`. As quatro consultas de revisão do caminho de leitura o
nomeiam com `INDEXED BY`, porque o planejador, sozinho, prefere a chave
primária: `QueryService._revision`, `CompoundTables._stage`,
`WorkspaceStore.result_revision` e `result_catalog.read_run`. A consulta cai de
cerca de 100 ms para 0,002 ms. O índice é criado ao abrir o workspace; num
workspace existente, a criação percorre a tabela `runs` uma única vez.

**Uma consulta ao banco por arquivo da etapa.** Para autorizar uma tabela, o
leitor confere cada arquivo publicado pela etapa com `scoped_path`, que
consultava o diretório do projeto no banco, abrindo uma conexão, a cada
arquivo. Numa etapa do medium-history com cerca de 240 arquivos, eram 238
conexões e 480 consultas por página. `scoped_path` já aceitava a raiz
resolvida para esse caso; `CompoundTables`, `ResultTables` e `DockingResults`
passam a resolvê-la uma vez por chamada.

`RevisionQueryTests` cobre os dois: rastreia as consultas de uma página e exige
o índice em toda verificação de revisão, e conta as conexões de uma página
antes e depois de a etapa ganhar 60 arquivos, exigindo o mesmo número. Os dois
testes foram verificados por mutação: sem as correções, falham, com 75
conexões contra 15 e com a consulta pela chave primária.

Antes e depois, na mesma página de cada projeto. O "antes" está em
[measurements_before_fixes.json](measurements_before_fixes.json), medido com o
mesmo script e os mesmos dados:

| Projeto | Tabela | Leitor antes (ms) | Leitor depois (ms) | Serviço antes (ms) | Serviço depois (ms) | Frio antes (ms) | Frio depois (ms) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| small | em memória | 4,5 | 3,4 | 6,3 | 5,2 | 24,9 | 22,1 |
| small | indexada | 52,6 | 11,5 | 54,4 | 13,3 | 169 | 46,5 |
| medium-history | em memória | 94,3 | 16,3 | 96,0 | 18,0 | 298 | 64,9 |
| medium-history | indexada | 95,1 | 17,0 | 96,9 | 18,7 | 298 | 64,0 |
| medium | em memória | 4,6 | 3,5 | 6,3 | 5,2 | 45,3 | 39,8 |
| medium | indexada | 4,4 | 4,0 | 6,3 | 5,9 | 22,5 | 21,8 |
| large | em memória | 130 | 7,2 | 243 | 9,8 | 3178 | 2337 |
| large | indexada | 131 | 8,3 | 237 | 11,0 | 3151 | 2370 |

Ainda resta um custo que cresce com a execução: a **primeira** chamada a uma
execução de 733 MB, com o processo sem cache, leva cerca de 2,3 s (coluna
"frio"), e `docking_scores` nela, cerca de 2,4 s. As chamadas seguintes usam a
projeção em memória. Fica para a PHASE-06, que liga a tela de resultados ao
serviço e decide o que manter em cache entre as telas.

### Comparação com o baseline

O baseline da PHASE-00 mediu consultas ao catálogo isoladas, sem autorização e
sem leitura de tabela:

| Projeto | Baseline: 50 buscas por conteúdo (ms) | Baseline: artefatos da etapa (ms) | `locate` (ms) |
| --- | ---: | ---: | ---: |
| small | 0,4 | 0,3 | 1,4 |
| medium-history | 0,8 | 0,3 | 1,4 |
| medium | 0,4 | 0,2 | 1,4 |
| large | 1,7 | 16,0 | 2,3 |

A tradução por ocorrência custa de 1,3 a 2,3 ms, contra 0,2 a 0,8 ms da
consulta isolada do baseline nos projetos menores. A diferença é a verificação de participação e de
papel, que a REQ-API-004 exige em toda chamada, e a montagem do endereço. Não é
uma regressão de consulta: os planos abaixo continuam usando índices.

## Planos de consulta (AC-05-04)

Sobre o catálogo **real**, das consultas que o serviço emite. Os planos são os
mesmos nos quatro projetos:

| Consulta | Plano |
| --- | --- |
| `locate` | `SEARCH artifact_instances USING INDEX artifacts_occurrence (project_id=? AND occurrence_id=?)` |
| `entity` | `SEARCH artifact_entities USING COVERING INDEX artifact_entities_entity (project_id=? AND entity_type=? AND entity_id=?)` |
| `entity_instances` | `SEARCH artifact_instances USING INDEX artifacts_occurrence (project_id=? AND occurrence_id=?)` |
| `stage_occurrences` | `SEARCH artifact_instances USING INDEX artifacts_project_stage (project_id=? AND stage_id=? AND indexed_run_id=?)` |
| `compound_stages` | `SEARCH artifact_instances USING COVERING INDEX artifacts_project_stage (project_id=?)` |

Nenhuma varredura completa. O `USE TEMP B-TREE FOR ORDER BY` que acompanha
`locate`, `entity_instances` e `compound_stages` ordena apenas as linhas já
encontradas pelo índice, poucas por ocorrência.

## Leitura seletiva (AC-05-02)

`SelectiveLoadingTests` conta bytes lidos e linhas decodificadas, interceptando
`io.open`, `builtins.open` e `csv.DictReader`, com um `QueryService` novo para
cada página medida, para que nenhum cache em memória mascare o resultado. Uma
página de tabela indexada lê **0 bytes** do CSV e decodifica **0 linhas**.

O teste foi verificado por mutação: com o índice desligado, ele falha, porque
cada página passa a ler 1,2 MB e decodificar 6.000 linhas. Minha primeira
versão do teste **não** falhava assim, porque usava a mesma instância do
serviço e a visão em memória do leitor escondia a ausência do índice.

## Armazenamento analítico (ADR-006)

Detalhado na ADR, com os números em [storage.json](storage.json). Em resumo:

- A página indexada da maior tabela real (10,4 MB) custa cerca de 1 ms, contra
  72 ms para ler e ordenar o arquivo. Não há latência que justifique `pyarrow`,
  ausente do ambiente.
- Construir um índice custa cerca de 0,18 s quase independente do tamanho.
  Abaixo de 512 KiB, ler o arquivo custa de 0,1 a 3,5 ms. Indexar as 4.570
  tabelas abaixo do limiar custaria cerca de 837 s e 694 MB.

As duas respostas medidas foram não: o CSV continua autoritativo e o limiar
continua em 512 KiB.

## Autorização (REQ-API-004)

`AuthorizationTests` cobre não membro, acesso revogado entre duas chamadas,
leitor tentando curar, editor curando e uma tabela somente leitura para a sua
etapa. O serviço verifica participação e papel antes de tocar o catálogo, e o
leitor verifica de novo.

## Um achado latente: curadoria e identidade no catálogo

`remove_row` usa a curadoria auditada do leitor, que regrava o CSV e atualiza o
manifesto da execução. Ela **não** atualiza o `content_sha256` da ocorrência no
catálogo. Depois de uma curadoria:

- `table`, `rows_by_id` e as consultas científicas continuam corretas, porque
  passam pelo leitor, e a versão devolvida é o SHA-256 novo.
- `content(occurrence)`, que passa por `ArtifactManager.resolve`, **recusa** a
  ocorrência, porque o hash do arquivo não confere com o catálogo. A recusa é o
  comportamento certo para uma divergência; o que falta é o catálogo registrar
  a curadoria.

Nenhum chamador de produção usa `resolve` hoje, então nada quebra. Corrigir
exige decidir se uma curadoria cria um artefato lógico novo ou uma nova versão
do mesmo, o que pertence à integridade e à proveniência. Sugiro tratá-lo na
PHASE-07. Não alterei o comportamento nesta fase.

## Projeções de leitura (F-14)

`result_catalog.backfill_projections(store, budget=N)` constrói as projeções
que faltam, ignorando execuções ativas, e `missing_projections(store)` as lista.
O custo medido, por execução real:

| Projeto | Execução | Sem projeção (ms) | Com projeção (ms) |
| --- | --- | ---: | ---: |
| small | `1f25838a` | 37,5 | 3,4 |
| medium-history | `5bf04709` | 32,9 | 2,5 |
| medium | `12ce7fcb` | 33,0 | 2,9 |
| medium | `ec8ef590` | 35,8 | 2,9 |
| large | `dad6b1f3` | 9978 | 85,1 |

**Não executei o preenchimento no workspace real.** O benchmark só o abre
somente leitura, e preencher grava no banco do usuário. Fica como passo
opcional, idempotente e retomável, a ser rodado quando o mantenedor quiser.

## Estado dos requisitos

| Identificador | Estado | Evidência |
| --- | --- | --- |
| AC-05-01 | `IMPLEMENTED` | `PathIndependenceTests`; a equivalência real roda toda sob outra raiz |
| AC-05-02 | `IMPLEMENTED` | `SelectiveLoadingTests`, verificado por mutação |
| AC-05-03 | `IMPLEMENTED` | Equivalência dourada: 4.352 tabelas e 22.320 páginas em 4 projetos reais, 0 divergências |
| AC-05-04 | `IMPLEMENTED` | Planos do catálogo real com índices; `R_query` comparado com o baseline |
| AC-05-05 | `IMPLEMENTED` | ADR-006 e ADR-007 aceitas, nos dois idiomas |
| REQ-API-001 | `IMPLEMENTED` | `artifacts`, `content`, `provenance`, `lineage`, `locate` |
| REQ-API-002 | `IMPLEMENTED` | O endereço físico fica só em `locate` |
| REQ-API-003 | `IMPLEMENTED` | Cursor fixado na versão, `rows_by_id` em lote, projeção de colunas, leitura seletiva |
| REQ-API-004 | `IMPLEMENTED` | `AuthorizationTests` |
| REQ-API-005 | `IMPLEMENTED` | Equivalência por construção, verificada nos projetos reais |
| REQ-CAT-003 | `IMPLEMENTED` | Consultas por entidade, conteúdo e produtor sem percorrer diretórios |
| REQ-CAT-005 | `IN_PROGRESS` | F-02 resolvido na camada de acesso; a gravação de `artifact_records` ainda copia; F-14 com preenchimento disponível |

## Limites desta fase

- **A tela de resultados ainda chama os leitores diretamente.** A ligação ao
  serviço é da PHASE-06, junto da recuperação de dados dos painéis (ADR-011).
- **MD e grafo** têm a interface definida na ADR-007 e a implementação na
  PHASE-06.
- **A busca exata por composto** percorre as páginas da busca por substring
  dos leitores; em códigos muito comuns custa mais, e o resultado limitado diz
  quando está incompleto.
- **Um cursor não sobrevive a uma alteração da tabela**: `StaleCursor` é
  deliberado.
- **F-07**, as varreduras recursivas de diretório, está do lado da execução e
  fica para a PHASE-06.
- A curadoria não atualiza a identidade no catálogo (achado acima, PHASE-07).
- **Outras leituras de metadados de `runs`** ainda leem a linha inteira:
  `get_review_run`, `list_review_runs` e `project_state`. Elas não estão no
  caminho de uma página de tabela; o índice `runs_metadata` já as cobre, e
  falta só nomeá-lo nelas, na PHASE-06. O mesmo vale para os `scoped_path` por
  conformação de `DockingResults`, chamados por pose e não por página.

## Reprodução

```sh
conda activate BioMolExplorer
export PYTHONPATH=src:tests PYTHONDONTWRITEBYTECODE=1
python -m unittest discover -s tests
python -m unittest test_data_access -v
python scripts/benchmark_analytical_storage.py --report docs/validation/phase_05_data_access_2026-12-02/storage.json
python scripts/benchmark_data_access.py --projects small medium-history medium --report docs/validation/phase_05_data_access_2026-12-02/measurements.json
python scripts/benchmark_data_access.py --projects large --report docs/validation/phase_05_data_access_2026-12-02/measurements.json
```

O segundo script acrescenta os projetos ao relatório existente, de modo que o
projeto grande pode rodar separado. A varredura completa dele leva cerca de
3 horas, porque compara 3.754 tabelas em 19.264 páginas. `--per-stage N`
compara em poucos minutos uma amostra estratificada e determinística: todas
as tabelas de docking, todas as indexadas e todas as das etapas com até N
tabelas; nas demais, N tabelas espaçadas uniformemente.
