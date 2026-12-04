# ADR-012 — Autoridade dos metadados científicos e proveniência

- **Status:** Aceita
- **Data:** 2026-12-04
- **Fase:** PHASE-07 (#14)
- **Requisitos:** REQ-PROV-001, REQ-PROV-002, REQ-PROV-003, REQ-INT-001, REQ-INT-002, AC-07-02
- **Autores e revisores:** Michel

## Contexto

Até a PHASE-06, o mesmo fato podia ser lido em quatro lugares: o JSON das
execuções (`runs.stages`), os manifestos de execução, as tabelas do catálogo
(`artifact_instances`, operações e suas arestas) e os próprios arquivos. As
fases que criaram cada lugar disseram qual é gravado primeiro. Nenhuma disse
qual prevalece quando eles divergem. Isso importa para a recuperação (de onde
reconstruir?) e para a integridade (divergência em relação a quê?).

Projetos de versões anteriores também guardam resultados que não podem ser
ligados ao software que os calcularia hoje:

- execuções gravadas antes dos hashes de saída (`artifact_manifest`);
- execuções gravadas antes do registro do software produtor
  (`processing_version`, `producer_software`);
- resultados adotados pela antiga heurística de mtime, que aceitava como cache
  válido um arquivo mais novo que suas entradas.

Antes desta fase o planejador reaproveitava todos eles. Um resultado sem
registro do software pode ser reaproveitado em silêncio depois que o software
mudou, o que viola o REQ-PROV-002.

## Alternativas consideradas

| Alternativa | Vantagens | Desvantagens |
| --- | --- | --- |
| A — O JSON da execução é a autoridade sobre o que ela fez; os arquivos e o armazenamento por conteúdo, sobre os bytes; o catálogo é derivado *(selecionada)* | Um único caminho de reconstrução; o catálogo pode ser descartado e derivado de novo; o JSON existe para toda execução de toda versão | O JSON é grande (F-02); derivar o catálogo de um projeto grande leva tempo |
| B — O catálogo é a autoridade | As consultas rápidas já são respondidas por ele | Projetos antigos não têm catálogo; um catálogo corrompido perderia fatos que não existem em outro lugar |
| C — Cada fato com sua autoridade, escolhida por tabela | Granular | A recuperação vira um conjunto de casos especiais; ninguém consegue dizer numa frase qual é a fonte da verdade |
| D — Proveniência como nota (0 a 100) | Expressiva | Nenhum limiar é defensável; o planejador precisa de uma decisão, não de uma nota |
| E — Três níveis de proveniência decididos pelo que foi registrado *(selecionada)* | Cada nível corresponde a uma decisão do planejador; derivável do JSON | Grosseira: dois resultados `partial` podem diferir no quanto falta |

## Solução selecionada

### Autoridade de cada fato

| Fato | Autoridade | Cópias derivadas |
| --- | --- | --- |
| O que uma execução fez: operação, configuração efetiva, entradas, saídas, estado, software | JSON da execução (`runs.stages`) | `execution_manifests`, `operations`, `operation_inputs`, `operation_outputs`, `operation_provenance`, `artifact_instances` |
| Os bytes de um resultado publicado | O arquivo no caminho registrado, ou o objeto do armazenamento por conteúdo nomeado pelo hash | `content_objects` (tamanho, tipo, localização) |
| O hash publicado de um arquivo | O JSON da execução (`artifact_manifest`, `artifact_records`) | `artifact_instances.content_sha256` |
| O hash de um arquivo antigo observado hoje | `content_observations` (gravada pelo indexador de legado) | nenhuma |
| Envios e arquivos fornecidos | `assets` e o arquivo | nenhuma |
| Histórico | `project_history` e os arquivos de snapshot | nenhuma |

Duas regras decorrem disso:

1. **O catálogo é derivado.** `recovery.rebuild_catalog` apaga as linhas
   derivadas de um projeto e as deriva de novo a partir do JSON das execuções,
   numa única transação. Ela nunca altera o JSON, um arquivo ou o
   armazenamento. A integridade compara o catálogo com o JSON, nunca o
   contrário.
2. **Um hash observado não é um hash publicado.** Um hash calculado hoje a
   partir de um arquivo antigo não garante o que foi publicado naquela época;
   ele só detecta uma mudança daqui em diante. As observações ficam numa tabela
   própria e nunca preenchem `content_sha256`.

### Níveis de proveniência

`provenance.assess(stage)` devolve um nível e seus motivos. Ele é calculado a
partir do JSON para cada etapa, e para cada lote concluído de uma etapa em modo
individual.

| Nível | Registrado | Planejador |
| --- | --- | --- |
| `full` | Configuração, hashes das saídas, hashes das entradas (ou nenhuma entrada), identidade do software | Reaproveita pela chave de cache |
| `partial` | Como `full`, mas as entradas registradas só por caminho | Reaproveita só por uma verificação que restabelece as entradas: a chave recalculada sob o software registrado, os manifestos do produtor ou uma política auditada (`legacy_cache`) |
| `none` | Falta a configuração, os hashes das saídas ou a identidade do software | Nunca reaproveitado automaticamente |

Uma etapa é tão fraca quanto o seu lote concluído mais fraco. Lotes do contrato
de cache versão 1 não registravam estado; o manifesto e o software da própria
etapa são o seu registro. Uma unidade que de propósito não publicou nada (um
salto registrado) não tem conteúdo a verificar.

Um resultado `none` continua visível na tela de resultados. Ele ainda pode ser
escolhido como entrada explícita e não é apagado. Quando o planejador o recusa,
a recusa é registrada como decisão de reaproveitamento com o motivo
`insufficient_provenance`, o nível e os fatos ausentes. Assim o usuário vê por
que a etapa rodou de novo.

A verificação é aplicada em todo caminho de reaproveitamento: `_cached_stage`
(incluindo o antigo caminho por mtime para execuções sem chave de cache),
`_cached_batch`, `_reuse_stage` e o ramo de checkpoint de `published_results`.

O nível é guardado em `operation_provenance` como coluna derivada e mostrado
por `ArtifactManager.provenance` (`level`, `level_reasons`).

## Justificativa

O JSON da execução é o único registro que existe para toda execução de toda
versão, e é gravado na mesma transação que a publicação (ADR-008). Escolhê-lo
como autoridade faz do catálogo um cache no sentido preciso: ele pode ser
perdido sem perder um fato.

Níveis decididos pela presença, e não por uma nota, dão ao planejador uma
decisão que ele explica numa frase. Os três fatos que tornam um resultado
`none` são exatamente aqueles sem os quais o reaproveitamento não pode ser
verificado: sem a configuração não há chave; sem os hashes das saídas não há
como saber se o arquivo é o publicado; sem o software não há como saber se o
cálculo daria a mesma resposta hoje.

## Compromissos

- Resultados que o planejador reaproveitava agora são recalculados. No
  workspace de referência, 60 etapas publicadas são `none`: 59 nos três
  projetos excluídos (sem identidade do software registrada) e 1 de 292 no
  projeto ativo (sem hashes das saídas); as outras 297 são `full`. A política
  auditada do cache v1 (`legacy_cache`) mantém reaproveitáveis os resultados
  que ela cobre.
- Derivar o catálogo de um projeto grande lê todo o JSON das execuções. Uma
  reconstrução é um reparo, não uma operação de rotina.

## Implicações científicas

Nenhum resultado muda de valor. Algumas etapas que eram puladas rodam de novo,
o que só pode trocar um resultado não verificável por um calculado pelo
software atual. A decisão registrada diz qual e por quê.

## Implicações de migração

A versão 3 do esquema adiciona `operation_provenance`, `content_observations`
e `lifecycle_actions`. As três são aditivas, e a primeira é preenchida sob
demanda por `backfill_operations` e pelo indexador de legado (ADR-009).

## Requisitos de validação

- `tests/test_lifecycle_integrity.py` (`ProvenanceLevelTests`): cada nível e
  motivo, lotes, saltos registrados, a decisão de recusa.
- `tests/test_stage_cache.py`: um resultado antigo sem hashes de saída é
  mantido e visível, mas não adotado; a decisão é registrada.
- `tests/test_lifecycle_integrity.py` (`IntegrityAndRecoveryTests`): cada
  falha injetada é detectada; a reconstrução restaura um catálogo consistente
  sem gravar arquivo e é um ponto fixo.
- `tests/test_docking_completed_reuse.py`, `tests/test_redocking_completed_reuse.py`,
  `tests/test_result_persistence.py`: resultados com proveniência completa e o
  cache v1 auditado continuam reaproveitados.

## Desvios da especificação de referência

- Lacunas encontradas ao observar arquivos antigos são registradas em
  `content_observations` (estado `missing` ou `unreadable`) e espelhadas em
  `catalog_backfill_issues`, não em `artifact_migration_issues`. Essa tabela
  guarda referências do pipeline e é reescrita por
  `migrate_project_references`; uma lacuna de arquivo não é uma referência.
