# ADR-009 — Migração de projetos e compatibilidade retroativa

- **Status:** Aceita
- **Data:** 2026-12-04
- **Fase:** PHASE-07 (#14)
- **Requisitos:** REQ-MIG-001, REQ-MIG-002, REQ-MIG-004, REQ-PROV-003, AC-07-01, AC-07-04
- **Autores e revisores:** Michel

## Contexto

Todo projeto criado antes da PHASE-01 tem resultados sem entrada no catálogo, e
muitas execuções não têm descritores de artefatos (`artifact_records`). As fases
anteriores já derivam sob demanda, ao abrir o workspace, o que precisam:

- `artifact_registry.backfill` grava descritores e manifestos de execução;
- `semantic_references.migrate_project_references` reescreve as referências do
  pipeline e guarda as ambíguas em `artifact_migration_issues`;
- `naming_migrations` lê nomes antigos (`B01__…`);
- `legacy_cache` verifica o contrato de cache versão 1 sob uma política
  auditada.

A abertura não lê os bytes dos arquivos cuja execução não registrou hash.
Calcular esses hashes lê cada um deles, e o workspace de referência tem
centenas de gigabytes. A exportação também gravava cada arquivo uma vez por
nome, mesmo quando vários nomes tinham o mesmo conteúdo.

As duas investigações de testes deixadas em aberto pelas fases anteriores
faziam parte desta migração:

- **I1:** resultados do cache v1 eram recalculados embora a política os
  permitisse. A política de teste registrava digests de operação que não
  correspondiam mais ao código; os testes agora montam a política com os
  digests e o ambiente atuais. Um teste novo prova que uma operação alterada é
  recalculada.
- **I2:** um pipeline salvo por uma versão anterior se referia à saída de um
  lote como `NNN_rótulo/…`, enquanto o layout atual é
  `individual/NNN_rótulo___ação/…`. `artifact_choices.legacy_batch_selector`
  traduz o seletor antigo quando a correspondência é única, e a referência é
  reescrita na forma atual.

## Alternativas consideradas

| Alternativa | Vantagens | Desvantagens |
| --- | --- | --- |
| A — Indexar no lugar, observar o conteúdo sob pedido, adotar no armazenamento só sob pedido *(selecionada)* | Nada é movido nem reescrito; cada passo pode ser repetido; o usuário decide quando pagar a leitura | Dois tipos de hash (publicado e observado) a manter separados (ADR-012) |
| B — Copiar todo arquivo antigo para o armazenamento por conteúdo na primeira abertura | Armazenamento uniforme depois | Dobra o uso de disco de projetos grandes em sistemas de arquivos sem cópia sob escrita; horas de E/S na primeira abertura |
| C — Renomear arquivos antigos para o esquema atual | Um único esquema de nomes | Quebra caminhos registrados no JSON das execuções, nos snapshots do histórico e nas anotações do próprio usuário |
| D — Formato de arquivo v2 com `objects/` endereçados por conteúdo *(selecionada)* | Cada conteúdo guardado uma vez; o manifesto continua a autoridade sobre os nomes | Versões anteriores não leem arquivos v2 |

## Solução selecionada

### Indexação de legado

`legacy_index.index_project(store, project_id, adopt=False, batch=500, progress=None)`:

1. **Execuções.** Descritores e manifestos de execução para as execuções que
   não os têm (`artifact_registry.backfill`), depois operações, arestas e
   níveis de proveniência (`artifact_catalog.backfill_operations`), limitados
   ao projeto.
2. **Conteúdo.** Cada arquivo indexado sem hash registrado recebe hash onde
   está. O hash, o tamanho e o mtime vão para `content_observations`, nunca
   para o hash publicado (ADR-012). Um arquivo ausente ou ilegível é gravado
   com esse estado e espelhado em `catalog_backfill_issues` para revisão.
3. **Adoção** (desligada por padrão). O conteúdo cujo hash registrado confere é
   registrado no armazenamento por conteúdo do projeto por
   `ArtifactManager.register_many`. Uma recusa é informada; o arquivo fica.

A função é idempotente e retomável. O passo 1 pula execuções já descritas, e o
passo 2 pula ocorrências já observadas. O passo 2 também confirma a cada
`batch` arquivos, então uma interrupção perde no máximo um lote. O progresso é
informado como eventos `{phase, done, total}`.

O passo 1 adiciona descritores ao JSON das execuções que não os tinham, como
toda abertura já faz. Nenhum arquivo científico é movido, renomeado ou
reescrito; os testes comparam os bytes e o mtime de cada arquivo antes e
depois.

### Snapshots do histórico

Versões anteriores à 0.2.0 (commit `4b1249a`, 2026-11-12) gravavam o JSON
completo das execuções em cada snapshot do histórico (F-01: 211,7 GB em 463
snapshots). Um snapshot pode ter vários gigabytes, mais do que um processo
consegue decodificar. `history_compaction.compact` reescreve um snapshot na
forma compacta que a versão atual já lê:

- um tokenizador percorre o arquivo por `mmap` e encontra o vetor `stages` de
  cada execução sem decodificá-lo;
- os bytes literais de cada vetor viram um blob endereçado por conteúdo em
  `.history/run-stages`, referenciado com `source_root_json = "@project"`, de
  modo que `read_snapshot` não traduz nada;
- o arquivo compacto mais seus blobs precisam reproduzir o SHA-256 do original,
  e o arquivo compacto precisa decodificar, antes que o original seja
  substituído atomicamente. Vetores de até 1 KiB ficam no próprio arquivo.

A compactação é oferecida pelo ciclo de vida (ADR-010) como a classe opcional
`history_snapshots`; nada compacta um snapshot sem confirmação do usuário.

#### Emenda de 2026-12-06 (#41): a forma compacta passa a ser o padrão de escrita

A decisão acima trata de **reescrever** um snapshot que já existe, e continua
valendo: nada compacta um snapshot gravado sem a confirmação do dono. O que esta
emenda muda é a **gravação de um snapshot novo**, que era a forma completa e
agora é a compacta, sem sinalizador. A compactação opcional recuperava os bytes
já no disco, mas não interrompia o crescimento. Medido no mesmo arquivo, nas
duas formas: o maior snapshot do projeto grande tem 6.922.020.934 B e teria
105.400.099 B na forma compacta, 98,5% menos, e o custo da forma compacta não
cresce com o histórico (os seis maiores convergem para 105,4 MB).

- `project_state.snapshot` e `project_state.record` passam a ter
  `compact_runs=True` como padrão, e o marcador `_compact_runs` passa a ser
  escrito por `snapshot`, não pelos chamadores, para que nenhum chamador grave
  um estado compacto que não se declare como tal.
- A forma completa continua sendo lida: `read_snapshot` resolve as duas e
  confere o digest de cada blob, então a linha da tabela de compatibilidade
  acima permanece como está.
- A exportação `.bme.zip` pede a forma completa explicitamente
  (`compact_runs=False`), porque o pacote não leva `.history/run-stages` e
  expande todo snapshot compacto que carrega.
- A classe `history_snapshots` continua existindo e tratando do que as versões
  anteriores escreveram. Um projeto cujas execuções apareçam uma única vez não é
  listado por ela: a referência custaria mais do que devolveria.

### Exportação e importação

O `.bme.zip` versão 2 guarda cada conteúdo distinto uma vez em
`objects/<sha256>`. O manifesto liga cada nome de arquivo ao seu hash, tamanho
e mtime, e lista os objetos. A importação aceita as versões 1 e 2, confere o
hash de cada entrada uma vez e restaura cada nome a partir do seu objeto. Os
objetos restaurados no armazenamento por conteúdo do projeto ficam somente
leitura, como o armazenamento exige. `export_project(..., version=1)` ainda
grava o formato antigo para uma versão anterior.

### Declaração de compatibilidade

| Origem | Abre | Resultados visíveis | Reaproveitados automaticamente | Observações |
| --- | --- | --- | --- | --- |
| Projetos de versões anteriores à PHASE-01 (sem `artifact_records`) | Sim | Sim | Só com proveniência `full` ou `partial` (ADR-012) | Descritores derivados na abertura |
| Nomes antigos `B01__…` e seletores de lote `NNN_rótulo/…` | Sim | Sim | Como acima | Traduzidos quando únicos; referências ambíguas guardadas em `artifact_migration_issues` |
| Contrato de cache v1 | Sim | Sim | Sob a política auditada `legacy_cache` | Verificação somente leitura |
| Snapshots do histórico na forma completa (antes da 0.2.0) | Sim | — | — | A restauração lê as duas formas; a compactação é opcional |
| `.bme.zip` versão 1 | Importado | Sim | Como acima | Exportado sob pedido |
| `.bme.zip` versão 2 | Importado a partir desta versão | — | — | Versões anteriores o recusam pela versão |

## Justificativa

Indexar no lugar custa só leituras e mantém todo caminho que o histórico, o
JSON das execuções e as anotações do usuário registraram. Separar observação de
adoção permite calcular os hashes de um projeto sem dobrar o seu uso de disco.
Compactar snapshots byte a byte, conferindo o hash antes da troca, é a única
forma de migrar o histórico sem perder nada, e o registro de riscos da
PHASE-00 pedia exatamente isso.

## Compromissos

- Hashes observados detectam mudanças futuras, mas não elevam o nível de
  proveniência de um resultado; resultados antigos `none` continuam `none`.
- Um arquivo v2 não pode ser aberto por uma versão anterior a esta.
- Calcular os hashes de um projeto grande demora; a operação é retomável e
  informa o progresso.

## Implicações científicas

Nenhuma sobre valores. A correção de I1 restaura o reaproveitamento que a
política já permitia. A de I2 resolve uma referência que antes falhava.
Nenhuma muda o que um cálculo produz.

## Implicações de migração

A versão 3 do esquema é aditiva. A indexação não move nem reescreve arquivo. A
compactação de snapshots reescreve só os snapshots que o usuário seleciona, e
deixa cada um como o original ou como um equivalente verificado.

## Requisitos de validação

- `tests/test_lifecycle_integrity.py` (`LegacyIndexingTests`): indexação no
  lugar com comparação de bytes e mtime, idempotência, retomada após
  interrupção, arquivos ausentes registrados, projetos com e sem descritores e
  com nomes antigos reabertos e ainda acessíveis.
- `tests/test_lifecycle_integrity.py` (`SnapshotCompactionTests`): ida e volta
  exata, restauração após a compactação, uma verificação que falha deixa o
  original.
- `tests/test_lifecycle_integrity.py` (`ArchiveTests`) e
  `tests/test_project_portability.py`: deduplicação v2, ida e volta,
  importação v1, arquivos corrompidos das duas versões recusados, dois
  projetos que compartilham conteúdo importados num mesmo workspace.
- `tests/test_result_persistence.py` e `tests/test_analysis_origins.py`: I1 e
  I2.

## Desvios da especificação de referência

- A importação não deduplica entre projetos do workspace de destino: cada
  projeto mantém o seu armazenamento por conteúdo (ADR-003). O arquivo
  exportado em si é deduplicado.
