# Integração, validação e relatório final: PHASE-08 — 05/12/2026

PHASE-08 de #6 ([#15](https://github.com/mpiress/BioMolExplorer/issues/15)),
sobre as sete fases anteriores. Branch `feat/phase-08-closeout`, a partir de
`origin/test`. Este é o relatório final exigido pelo Apêndice A.7 da #6: as
vinte seções pedidas estão abaixo, na ordem, seguidas da revisão das doze ADRs.
O estado final de cada requisito e de cada critério de aceitação está em
[requirements.md](../artifact_architecture_assessment_2026-11-26/requirements.md#status-at-the-end-of-phase-08).

| Medida | Resultado |
| --- | --- |
| `unittest discover -s tests` | **1.916 testes, OK, 2 pulos de ambiente**, 1.207 s |
| Identidades canônicas de etapa movidas pela PHASE-08 | **0** de 17 (PHASE-07 → PHASE-08), com alias auditado por PR |
| Validação com motores reais (Vina, DOCK6, Chimera, antechamber/teLeap) | **igual byte a byte** entre a passagem a frio e a morna: 46 de 52 arquivos científicos idênticos, 0 diferentes, 6 intermediários não recriados |
| `S_comp` da reexecução idêntica, motores reais | **12,6×** (95,01 s → 7,52 s) |
| `CHR` da reexecução idêntica | **100%** (24 de 24 unidades), com motivo registrado em todas |
| `CHR` da primeira execução | 4,3% (1 de 23), o esperado de um cache vazio |
| Cadeia de análise (fingerprints, similaridade, grafos, ADMET local) | 18 de 18 tabelas idênticas; 48 unidades, **100%** reaproveitadas a morno |
| Regressão em carga sem reuso, contra o código da PHASE-07 | **nenhuma**: 167,85 s contra 169,66 s, 1,1% mais rápido (3 repetições cada) |
| Motores não validados neste ambiente | dinâmica molecular (`sander`/`pmemd`) e ADMET-AI — `BLOCKED`, justificado na seção 20 |
| Identidades movidas sem alias auditado nas PHASE-05, 06 e 07 | **6, 8 e 7** — lacuna medida e relatada, não corrigida |

## Método

Cinco medições independentes, nenhuma delas gravando no workspace do usuário:

1. **Motores reais.** `scripts/validate_docking.py --prepare-inputs
   --dock6-mode denovo` sobre o receptor 1ABE e o seu ligante cristalográfico,
   distribuídos com o `ligand_sampling_demo` do DOCK6, mais o etanol a partir do
   SMILES. Duas passagens: a primeira com o cache vazio, a segunda com o mesmo
   cache e um diretório de saída novo. Preparação, Vina, DOCK6, troca de poses
   nos dois sentidos e três consensos em cada passagem.
   Evidência: [real_engines.json](real_engines.json).
2. **Cadeia de análise.** Fingerprints (Morgan, MACCS, farmacofórico),
   similaridade de Tanimoto, grafos e ADMET local com RDKit real sobre doze
   compostos, também a frio e a morno.
   Evidência: [analysis_chain.json](analysis_chain.json).
3. **Identidades de processamento.** Uma árvore de trabalho por commit de fase,
   cada uma calculando as suas próprias identidades canônicas com o seu próprio
   `processing_compatibility.json`.
   Evidência: [processing_identities.json](processing_identities.json).
4. **Regressão em carga sem reuso.** A mesma validação com motores reais, com o
   reaproveitamento recusado nos dois níveis, três repetições no código desta
   fase e três no código da PHASE-07, uma por vez e sem outra carga na máquina.
   Evidência: [no_reuse_regression.json](no_reuse_regression.json).
5. **Consulta, visualização e armazenamento.** `benchmark_data_access.py
   --per-stage 3 --repeats 7` e `benchmark_dashboards.py --repeats 5` sobre os
   quatro projetos de referência, mais a composição das páginas do banco com
   `dbstat`.
   Evidência: [data_access.json](data_access.json),
   [dashboards.json](dashboards.json), [io.json](io.json) e
   [io_dbstat.json](io_dbstat.json).

Os projetos de referência do workspace do usuário foram abertos com `mode=ro`
para as medições de consulta e de visualização, como nas PHASE-05 e 06. Nada
nesta fase gravou no banco real.

## 1. Arquitetura original

Antes da #6, um resultado era um arquivo em uma pasta de execução, e a sua
identidade era o caminho. O estado da execução era um JSON grande; a
proveniência vivia dentro dele; o reuso era decidido por cinco caches
independentes (`calculation_cache`, `stage_cache`, `preparation_cache`,
`ligand_cache`, `molecular_cache`), cada um com a sua própria chave e as suas
próprias regras; e a tela de resultados encontrava arquivos varrendo diretórios.
O diagnóstico completo, com a contagem de arquivos e de bytes, está no
[relatório da PHASE-00](../artifact_architecture_assessment_2026-11-26/README.md).

## 2. Redundância de dados encontrada

Medida na PHASE-00 e reduzida nas fases seguintes:

| Achado | O que era | Onde foi tratado |
| --- | --- | --- |
| F-01 | Snapshots do histórico com cópia completa de cada execução: 211,7 GB no projeto grande | PHASE-02 (gravação por conteúdo) e PHASE-07 (compactação verificada: 19,6 GB) |
| F-05, F-06 | Cópias idênticas de entradas e de receptores nas pastas dos jobs: 10,15 GB só de receptores | PHASE-02 e PHASE-03 (um objeto e um hard link somente-leitura por par: 37 cópias → 1) |
| F-02, F-04 | Resultados e arestas embutidos em JSON, lidos por varredura | PHASE-01 (linhas no catálogo) e PHASE-05 (acesso por consulta) |

## 3. Redundância computacional encontrada

F-11: unidades com a mesma assinatura recalculadas, sem motivo registrado — 13
recálculos e 0,92 h em uma única execução do projeto grande, e um acerto de
etapa de 82,7% onde o cenário admitia 100%. A causa não era um cache ausente:
era a impossibilidade de distinguir "não existe candidato" de "existe e o
conteúdo mudou" de "o usuário desligou o reuso". A PHASE-03 nomeou as razões, a
PHASE-04 as gravou por etapa e a PHASE-08 as gravou por **unidade**, em todos os
módulos.

## 4. Gargalos de recuperação

Medidos na PHASE-00 e atacados nas PHASE-05 e 06: abrir uma execução do projeto
grande custava 6,83 s a frio e 2,65 s a morno só para decodificar o JSON;
a descoberta de resultados varria diretórios com até 15.258 arquivos; e uma
página de uma tabela lia o CSV inteiro. Depois da PHASE-05, uma página de uma
tabela indexada lê 0 byte do CSV e decodifica 0 linha, e a PHASE-06 tirou as
varreduras das telas prioritárias.

## 5. Componentes implementados

| Componente | Papel | Fase |
| --- | --- | --- |
| `artifact_catalog`, `catalog_schema` | Catálogo versionado: conteúdo, artefatos, ocorrências, entidades, operações e arestas como linhas | PHASE-01 |
| `content_store`, `artifact_manager` | Armazenamento por conteúdo, publicação atômica, materialização compartilhada somente-leitura | PHASE-02 |
| `cache_signature`, `receptor_compatibility`, `reuse_decisions` | Assinatura por componente, recusa por dimensão, decisão registrada | PHASE-03 |
| `execution_plan`, `operation_claims` | Plano determinístico, retomada verificada, uma computação por assinatura | PHASE-04 |
| `data_access.QueryService`, `result_index` | Endereçamento lógico, cursor estável, projeção de colunas, leitura seletiva | PHASE-05 |
| `view_cache`, consultas por ocorrência | Painéis sem varredura, visões derivadas invalidadas pela origem | PHASE-06 |
| `legacy_index`, `integrity`, `recovery`, `lifecycle`, `history_compaction`, `provenance` | Indexação no lugar, avaliação de integridade, reconstrução, retenção, compactação, níveis de proveniência | PHASE-07 |
| `checkpoint_ledger` (com `SubjectIndex`), `calculation_cache.describe/explain` | Uma decisão registrada por unidade, com o componente que mudou | PHASE-08 |

## 6. Modelo ER final

As entidades do catálogo e as suas relações, como existem no esquema:

```
content_objects(sha256 PK, size, media_type, storage_ref, created)
        ▲ 1
        │ n
artifact_instances(project_id, indexed_run_id, occurrence_id, content_sha256, …)
        ▲ 1                                  │ n
        │ n                                  ▼
artifact_entities(project_id, entity_type, entity_id, occurrence_id, qualifiers)
        ▲
        │
operations(operation_id PK, project_id, operation_type, stage_id, block_id, run_id,
           signature, signature_version, parameters_digest, software_digest, state, …)
   │ 1                        │ 1                          │ 1
   ▼ n                        ▼ n                          ▼ 1
operation_outputs       operation_inputs            operation_provenance
(operation_id,          (operation_id, port,        (operation_id PK,
 occurrence_id, port)    position, occurrence_id,    level, reasons)
                         asset_id, role)
```

Em volta delas, as tabelas que registram o que não é artefato: `operation_claims`
(uma computação por assinatura), `stage_signatures` (os componentes da
assinatura de cada etapa de cada execução), `content_observations` (o digest de
um arquivo legado como a migração o encontrou, separado do que a execução
publicou), `lifecycle_actions` (cada limpeza confirmada),
`catalog_backfill_issues` e `catalog_indexed_runs` (o que a derivação não
conseguiu estabelecer, e quais execuções já foram derivadas).

Três decisões do modelo merecem destaque, porque explicam por que ele é assim:

- **O conteúdo é identificado pelos bytes, o artefato não.** Um objeto de
  conteúdo pode ser referenciado por muitos artefatos; o inverso não existe.
- **Uma entrada pode não ser um artefato.** `operation_inputs` aceita ocorrência,
  ativo do projeto ou arquivo externo, e `role` diz qual foi registrado;
  `position` dá chave primária estável a entradas repetidas na mesma porta.
- **`artifact_instances.content_sha256` referencia `content_objects` sem chave
  estrangeira declarada.** Linhas antigas podem apontar conteúdo não registrado,
  e uma restrição as tornaria ilegíveis — contra o REQ-MIG-001.

## 7. Esquema e índices finais

Quatro migrações ordenadas, idempotentes e não destrutivas
(`catalog_schema.MIGRATIONS`), com `CATALOG_VERSION = 4` como versão de
derivação independente dos números delas:

| # | Migração |
| --- | --- |
| 1 | Objetos de conteúdo, identidade da operação e arestas de dependência |
| 2 | Reivindicação única por assinatura de operação |
| 3 | Níveis de proveniência, conteúdo legado observado e auditoria do ciclo de vida |
| 4 | Componentes da assinatura de cada etapa |

Índices que atendem as consultas representativas:

| Índice | Consulta que ele serve |
| --- | --- |
| `operations_project_run`, `operations_project_stage`, `operations_signature` | As operações de uma execução, de uma etapa, e a busca por assinatura |
| `operation_outputs_occurrence`, `operation_inputs_occurrence` | Quem produziu e quem consumiu uma ocorrência |
| `artifacts_occurrence` | Se outra execução ainda detém uma ocorrência, sem ler a linha |
| `artifact_entities_entity` | As ocorrências e os qualificadores de uma entidade, com os três termos de igualdade no índice |
| `operation_claims_project`, `operation_claims_heartbeat` | Reivindicações de uma execução e as órfãs |
| `operation_provenance_project` | Operações por nível de proveniência |
| `content_observations_content` | Onde um digest observado aparece |
| `lifecycle_actions_project` | O histórico de limpezas de um projeto |
| `stage_signatures_stage` | A última assinatura de uma etapa, para dizer o que mudou |

Os planos de consulta medidos estão nos relatórios das PHASE-01 e PHASE-05. Uma
migração nunca apaga nem reescreve linha: `DROP INDEX IF EXISTS
artifact_entities_lookup` remove um índice redundante, e índice não é dado.

## 8. Mudanças de arquivos e de módulos

Esta fase, por PR:

| PR | Módulos | Arquivos de código |
| --- | --- | --- |
| 1 | Fingerprints, similaridade/grafos, ADMET | `molecular_cache.py`, `admet_descriptors.py`, `wrappers/admet.py` |
| 2 | Preparação de ligante, receptor e estrutura | `ligand_cache.py`, `structure_cache.py`, `preparation_cache.py`, `stage_cache.py`, `resources/processing_compatibility.json` |
| 3 | DOCK6 restante, consenso, validação de poses | `calculation_cache.py` (registro por unidade, `explain`), `wrappers/docking.py`, `wrappers/pose_validation.py` |
| 4 | Amber Score e dinâmica molecular | `calculation_cache.py` (`describe`), `wrappers/dynamics.py` |
| 5 | Recuperação | `crawlers/pubchem.py`, `structure_selection.py` |
| 6 (este) | Validação, benchmarks, documentação e relatório | `scripts/validate_docking.py` (opção `--dock6-mode`), `scripts/build_docs.py`, documentação |

As fases anteriores estão nos seus relatórios. O núcleo da arquitetura vive em
`artifact_catalog.py`, `catalog_schema.py`, `content_store.py`,
`artifact_manager.py`, `cache_signature.py`, `calculation_cache.py`,
`checkpoint_ledger.py`, `data_access.py`, `execution_plan.py`,
`operation_claims.py`, `legacy_index.py`, `integrity.py`, `recovery.py`,
`lifecycle.py`, `history_compaction.py`, `provenance.py` e `view_cache.py`.

## 9. Tipos de artefato

Dezesseis tipos declarados em `artifact_contracts.TYPES`, cada um com a entidade
científica que representa, os metadados obrigatórios e as colunas esperadas:
`compounds`, `chembl`, `fingerprints`, `similarity`, `structures`,
`prepared_structures`, `receptor_pdb`, `molecular_poses`, `vina`, `dock6`,
`scores`, `dynamics`, `zinc_urls` e `other`. O tipo é o que o consumidor
entende; o sufixo do arquivo é assunto do adaptador e não aparece na definição
das portas.

Cada tipo tem um contrato de conteúdo (`CONTENT_CONTRACTS`) implementado em
`artifact_validation`: `table`, `structure`, `prepared`, `pose`,
`download_list` ou `present`. O contrato roda na publicação e **de novo** antes
do reuso: conteúdo que falha não entra no armazenamento e não sai dele como
acerto de cache. `other` — a importação sem tipo declarado — é conferido só pela
presença, porque um arquivo cujo tipo o usuário não declarou não tem esquema
contra o qual ser conferido.

## 10. Regras de compatibilidade

| Nível | Regra |
| --- | --- |
| Porta | Tipos declarados em `INPUT_PORTS`/`OUTPUT_PORTS`; cardinalidade e obrigatoriedade (inclusive condicional) em `INPUT_RULES` |
| Formatos | **Continência**: mais formatos do que o consumidor pede serve; menos, não |
| Receptor | Onze dimensões comparadas valor por valor (`receptor_compatibility`); a recusa nomeia a dimensão |
| Unidade | Assinatura por componente (ADR-004); a recusa nomeia o componente e o campo |
| Proveniência | `full`, `partial`, `none`; um resultado `none` continua visível e baixável, e nunca é adotado como acerto |
| Versões anteriores | Chaves antigas são **mapeadas**, nunca reescritas; identidades de processamento que mudam sem mudar o método recebem alias auditado |

## 11. Comportamento do cache

Dois níveis, e a distinção importa quando algo não é reaproveitado: a **etapa**
(o resultado publicado de um bloco) e a **unidade** (o menor cálculo que vale
guardar). Medido nesta fase, com motores reais:

| Passagem | Unidades | Reaproveitadas | `CHR` | Segundos gastos | Tempo total |
| --- | --- | --- | --- | --- | --- |
| A frio (cache vazio) | 23 | 1 | 4,3% | 12,80 s de motor | 95,01 s |
| A morno (reexecução idêntica) | 24 | 24 | **100%** | 0,00 s | 7,52 s |

`S_comp = 12,6×`. O `ACR` da passagem morna é informado como **desconhecido**
pelo próprio resumo (`unknown_units = 24`): os segundos que um acerto evitou
nunca foram gastos, e a estimativa pela mediana da mesma operação não existe
quando *todas* as unidades foram reaproveitadas. Cruzando as duas passagens, que
executam as mesmas unidades, os segundos evitados são os 12,80 s medidos a frio,
o que dá `ACR = 100%` para o cenário de reexecução idêntica. Essa é a conta que
o Apêndice A.5 pede, e ela é feita aqui entre passagens, não dentro de uma.

O registro também explica as recusas **dentro** de uma mesma execução, que são
legítimas: na passagem a frio, quatro unidades de preparação de ligante
aparecem como `signature_changed` com a diferença
`parameters.options.minimize: true ≠ false`, porque o bloco de preparação
minimiza o ligante e o bloco de docking pede a mesma molécula sem minimizar. A
assinatura não deveria ser a mesma, e o registro diz por quê em vez de dizer
"chave diferente".

Na cadeia de análise, 36 unidades de fingerprint e 12 de descritores ADMET: 0
acertos a frio, **100%** a morno, com as 18 tabelas publicadas idênticas byte a
byte entre as duas passagens.

## 12. Dependência e invalidação

As arestas de entrada e de saída de cada operação são linhas
(`operation_inputs`, `operation_outputs`), e o plano de execução
(`execution_plan`) diz, antes de começar, o que cada bloco vai fazer e por quê:
reaproveitar, recalcular, ignorar o cache ou ficar bloqueado por falta de
entrada. O plano é uma previsão conservadora — um bloco cuja entrada vai ser
recalculada é planejado como recálculo, porque as entradas dele ainda não são
conhecidas — e a decisão registrada diz o que de fato aconteceu. Um acerto onde
o plano previa recálculo é um resultado melhor, não uma contradição.

Invalidar **marca** e nunca apaga conteúdo. Forçar um bloco força os
descendentes dele (REQ-CACHE-004), porque um resultado novo muda as entradas
deles; ignorar o cache de um bloco não tem cascata. Os dois estão disponíveis
pelo serviço, não pela interface — limite registrado na seção 20.

## 13. Estratégia de migração do legado

Nada é convertido às escondidas e nada é adivinhado:

- um projeto de uma versão anterior abre e funciona; o catálogo é preenchido a
  partir do que as execuções registraram, de forma idempotente e retomável;
- um arquivo que não existe mais ou não pode ser lido é **registrado** como
  lacuna (`content_observations`, `catalog_backfill_issues`), não inventado;
- um resultado sem hash de saída continua visível e baixável, e não é adotado
  como acerto, porque não há como verificá-lo;
- `.bme.zip` v2 desduplica o conteúdo e verifica na importação; a v1 continua
  sendo lida e pode ser exportada a pedido;
- chaves de cache antigas são mapeadas, e o que não puder ser mapeado é
  recalculado, nunca aproveitado por semelhança.

## 14. Resultados da regressão científica

**Entre as duas passagens desta fase** (a mesma pergunta científica, uma com
cache vazio e outra com cache cheio): o `validation.json` das duas é idêntico, e
dos 52 arquivos científicos da passagem a frio, 46 são idênticos byte a byte na
morna, 0 diferem, e 6 não são recriados — todos intermediários de trabalho
(cópias de entrada do footprint e os `Molecules/*.lig.mol2` de uma troca de
poses), nenhum deles citado por tabela publicada. É esse o resultado que a
arquitetura promete: o reuso não muda a ciência.

**Contra a evidência de 09/10/2026** (`docking_2026-10-09.json`), a comparação
mostra diferenças, e todas têm causa determinada — nenhuma delas nas fases da
#6:

| Medida | 09/10/2026 | 05/12/2026 | Causa |
| --- | --- | --- | --- |
| Vina, REF | −6,408 | −6,388 | Vina é estocástica e a validação usa `exhaustiveness=1` sem semente fixa; diferença de 0,02 kcal/mol |
| Vina, ETHANOL | −2,672 | −2,682 | A mesma |
| DOCK6 independente, REF | −5,578 | −39,239 | Os modos de operação DOCK6 (`dock6_protocol`, 11/11/2026, anterior à PHASE-00) mudaram o arquivo de execução gerado: o modo `denovo` orienta e minimiza o ligante, e encontra uma pose muito melhor do que a busca anterior |
| DOCK6 independente, ETHANOL | −15,502 | −15,755 | A mesma mudança de protocolo; diferença pequena porque a molécula tem um grau de liberdade |
| Troca Vina→DOCK6, REF | −24,128 | −33,669 | A pose de entrada difere (Vina estocástica) e o modo `guided` passa a minimizar a pose antes de pontuar |
| Consenso | colunas `z-score` e `min-max` | `normalized_score`, `consensus`, `consensus_model = target-balanced-ecr-v1` | A metodologia de consenso foi substituída pelo ECR por ranks, com cobertura multialvo; a mudança está documentada em [consenso de docking](../../docking_consensus.md) e as colunas antigas constam como descontinuadas em `current_reference.md` |

Duas descobertas da própria validação, ambas anteriores a esta fase, ficam
registradas:

**O modo `auto` do DOCK6 recusa um composto sem pose em um lote misto.** Com
`--dock6-mode auto`, um lote que tem um composto com pose ligada (o ligante
cristalográfico) e outro só com coordenadas geradas a partir do SMILES é inteiro
encaminhado pelo caminho de pose: o composto de SMILES perde a marca
`prepared_origin`, ganha `receptor_id`, o seu modo resolve para `guided`, a sua
conformação não é recentrada no sítio e o DOCK6 recusa pontuá-la com
`Conformation not completely within grid box` — o composto desaparece da tabela
de resultados. A causa está em `wrappers/docking.py` (o `pose_input` do lote) e
em `biomolexplorer/dock6_protocol.mode_for_row`, de 11/11/2026, anterior à
PHASE-00. A validação desta fase usa `--dock6-mode denovo`, que é o modo
correto para um lote de candidatos sem pose, e a opção foi acrescentada ao
script. O comportamento do modo `auto` não foi alterado: mudá-lo muda qual
protocolo DOCK6 roda, o que é decisão científica do dono.

**Duas leituras do validador estavam desatualizadas** em relação ao código: ele
exigia as colunas `z-score` e `min-max` do consenso, substituídas pelo ECR. O
script foi corrigido para ler as colunas atuais; nenhuma mudança no código
científico.

## 15. Resultados dos testes automatizados

A suíte inteira passa: **1.916 testes, OK**, em 1.207 s, com os 2 pulos de
ambiente esperados (as ferramentas que eles exigem não estão instaladas aqui).
Nenhuma falha, nenhum erro.

Os testes desta fase, por PR: 12 (fingerprints, similaridade/grafos, ADMET), 18
(preparações), 17 (DOCK6, consenso, poses), 4 (Amber Score e dinâmica) e 5
(recuperação), todos em `tests/test_module_signatures.py`, mais a trava de
identidades em `tests/test_processing_identity.py`.

Os testes com mock **não** validam motores científicos. A validação com motores
reais é a da seção 14, feita e relatada separadamente, como o REQ-TEST-004 exige.

## 16. Benchmarks de linha de base e otimizados

Os limiares foram derivados da linha de base da PHASE-00 e aprovados em
28/11/2026 ([seção 10 da avaliação](../artifact_architecture_assessment_2026-11-26/README.md#limiares-de-aceitação-propostos-para-revisão--req-perf-003)).
Esta seção confronta cada um deles com o que foi medido, e diz qual não foi
atingido.

| Limiar aprovado | Linha de base | Medido | Resultado |
| --- | --- | --- | --- |
| `R_storage`, projeto grande, mantendo todo o histórico restaurável: ≥ 80% | 234,4 GB, 211,7 GB em snapshots | 211,7 → 19,6 GB, **90,7%** | **atingido** (medido, não aplicado) |
| `R_storage`, projetos small e medium: ≥ 40% | 0,199 / 2,027 GB | 3,5% e 6,2% nas classes padrão; 27,6% e 19,3% com as opcionais | **não atingido**, ver abaixo |
| JSON gravado por uma execução totalmente reaproveitada: ≤ 5% da origem | 675,7 MB | sem mudança: a execução continua copiando os `artifact_records` da origem | **não atingido** (REQ-CAT-005, `BLOCKED`) |
| Abrir essa execução, projeto grande: ≤ 10% da linha de base | 6,83 s a frio, 2,65 s a morno | 0,1115 s com projeção de leitura | **atingido** (1,6% do frio, 4,2% do morno) |
| `CHR` no nível da etapa, reexecução idêntica: 100% das etapas elegíveis | 82,7% histórico | 100% (24 de 24 unidades, motores reais); 100% na cadeia de análise | **atingido** |
| `ACR`, reexecução idêntica: 100%, com motivo registrado para toda recusa | 94,9% histórico | 100%, com motivo em todas as unidades das duas passagens | **atingido** |
| `IO`: não crescer com o número de reusos, reportado por projeto | ver seção 6.2 da linha de base | 0,60% no projeto grande com todo o catálogo atribuído a ele, ~0% nos menores, independente do reuso; cresce com o número de execuções indexadas | **atingido quanto ao reuso**; o crescimento por execução indexada é o REQ-CAT-005 |
| Descoberta de resultados nas telas prioritárias: sem varredura recursiva, latência ≤ a da linha de base a frio | ver seção 6.4 | 0 varreduras de resultados em 76 chamadas de painel; latências na seção 18 | **atingido** |
| Regressão em cargas sem reuso: ≤ 5% ou dentro de 2 desvios-padrão | ver seção 6.4 | 167,85 s contra 169,66 s do código da PHASE-07 na mesma carga: **1,1% mais rápido** | **atingido** |

Além dos limiares, o ganho de computação da reexecução idêntica com motores
reais é `S_comp = 12,6×` (95,01 s → 7,52 s, seção 11), e a cadeia de análise
reaproveita 48 de 48 unidades a morno publicando as mesmas 18 tabelas.

### Por que o `R_storage` dos projetos small e medium não atinge 40%

| Projeto | Projeto | Classes padrão | Com as classes opcionais | Protegido |
| --- | ---: | ---: | ---: | ---: |
| small (`5187a2bd`) | 199 MB | 7 MB (3,5%) | 55 MB (27,6%) | 155 arquivos, 52 MB |
| medium (`44701cb5`) | 2.027 MB | 125 MB (6,2%) | 391 MB (19,3%) | 487 arquivos, 759 MB |

O limiar de 40% foi proposto na PHASE-00 por analogia com o projeto grande, onde
a duplicação está nos snapshots do histórico. Nesses dois projetos não há
snapshots: quase todo o volume são tabelas CSV publicadas, que a ADR-006 mantém
autoritativas e que a retenção nunca apaga. O que sobra para recuperar são
visões derivadas e restos, e eles não chegam a 40% do projeto. O limiar está
errado para projetos sem histórico, não a implementação — mas a decisão de
revisá-lo é do dono, e até lá o REQ-PERF-002 fica `BLOCKED`, com este número
como justificativa.

### Benchmarks de linha de base e otimizados, por tamanho de projeto

As medições de consulta e de visualização da seção 18 cobrem os quatro projetos
de referência, do small ao grande, com os mesmos scripts da linha de base
(`benchmark_data_access.py` e `benchmark_dashboards.py`). As de computação (`S_comp`, `CHR`, `ACR`)
foram feitas no projeto de validação 1ABE, com motores reais: repetir o pipeline
grande com motores reais leva horas por execução e a dinâmica molecular não roda
neste ambiente — é o limite declarado na seção 20.

### Regressão em carga sem reuso (REQ-PERF-004)

A carga é a mesma validação com motores reais, sempre com cache vazio e com o
reaproveitamento **recusado** (`BIOMOL_REUSE_RESULTS=0`,
`BIOMOL_REUSE_PREPARATIONS=0`): nenhuma unidade pode ser reaproveitada, e a
maquinaria de assinatura, verificação e registro roda inteira sem poder ajudar.
Três repetições por configuração, uma por vez, na máquina sem outra carga.
Evidência: [no_reuse_regression.json](no_reuse_regression.json).

| Configuração | Repetições (s) | Mediana | Média | Desvio |
| --- | --- | ---: | ---: | ---: |
| Código da PHASE-07, sem reuso (linha de base) | 173,15 / 168,09 / 169,66 | 169,66 s | 170,30 s | 2,59 s |
| Código desta fase, sem reuso | 169,39 / 167,35 / 167,85 | **167,85 s** | 168,20 s | 1,06 s |
| Código desta fase, com reuso | 93,17 / 93,26 / 92,59 | 93,17 s | 93,01 s | 0,36 s |

A carga sem reuso ficou **1,1% mais rápida** que a linha de base (−1,06% na
mediana, −1,24% na média), bem dentro do limiar de ≤ 5% e dos 2 desvios-padrão
da linha de base (5,17 s, 3,0%). **Não há regressão**: as cinco PRs de
integração não custaram tempo a quem não reaproveita nada. O limiar está
atingido e o REQ-PERF-004 fica `VALIDATED`.

O registro das três execuções sem reuso mostra o que se espera dele: 22 unidades
em cada uma, todas com desfecho `recomputed` e motivo **`reuse_disabled`**, e
12,5 s de motor somados — contra 23 unidades e os mesmos 12,5 s de motor nas
execuções com reuso. Ou seja, o tempo de motor por unidade não muda; o que muda
é o trabalho de etapa que o reuso evita dentro da mesma execução.

Esse efeito é o terceiro número da tabela: com o reuso ligado e o cache ainda
vazio, a mesma execução cai de 167,85 s para 93,17 s, `S_comp = 1,80×`. O ganho
vem de dentro da própria execução — a grade e o sítio do DOCK6, o receptor
preparado e os ligantes preparados são calculados uma vez e aproveitados pelas
três invocações de DOCK6 e pelas trocas de poses. É um ganho que não depende de
haver execução anterior nenhuma.

## 17. Redução de armazenamento

| Medida | Antes | Depois | Fase |
| --- | --- | --- | --- |
| 37 pares de um receptor | 41.373.696 B | 1.118.208 B (−97,3%) | PHASE-03 |
| Snapshots do histórico do projeto grande | 211,69 GB | 19,63 GB (192,06 GB recuperáveis) | PHASE-07, compactação medida e não aplicada |
| Classes padrão de limpeza, projeto grande | — | 2,00 GB em 73.352 arquivos, 0 arquivo protegido listado | PHASE-07, simulação |
| Checkpoints desta validação | — | 33,97 MB de cache para 74,16 MB de saída | PHASE-08 |

O `R_storage` do projeto grande mantendo todo o histórico restaurável é de
**90,7%** sobre os snapshots (211,69 → 19,63 GB), acima do limiar de ≥80%
derivado da linha de base. Ele continua **medido e não aplicado**: compactar é a
classe opcional `history_snapshots` e não roda sem a confirmação do dono.

## 18. Desempenho de consulta e de visualização

Medido nos quatro projetos de referência do workspace real, abertos com
`mode=ro` e reproduzidos em cópia, com `scripts/benchmark_data_access.py
--per-stage 3 --repeats 7` e `scripts/benchmark_dashboards.py --repeats 5`. Os
dados brutos estão em [data_access.json](data_access.json) e
[dashboards.json](dashboards.json). A PHASE-08 não mudou código de acesso a
dados nem de visualização: estas medições servem para confirmar que as fases de
integração não regrediram o que as PHASE-05 e 06 entregaram.

### Latência de página

Mediana de 7 repetições, página de 25 linhas. "Leitor" é a chamada direta ao
leitor; "serviço", a mesma página por ocorrência; "frio", um `QueryService` novo
a cada chamada; "localizar", a tradução de ocorrência para endereço físico.

| Projeto | Tabela | Tamanho | Leitor (ms) | Serviço (ms) | Custo do serviço (ms) | Frio (ms) | Localizar (ms) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| small | em memória | 377 KB | 3,7 | 5,6 | 1,8 | 21,2 | 1,5 |
| small | indexada | 23,3 MB | 12,9 | 14,8 | 1,9 | 47,3 | 1,6 |
| medium-history | em memória | 348 KB | 18,8 | 20,6 | 1,8 | 68,0 | 1,6 |
| medium-history | indexada | 39,1 MB | 19,4 | 21,3 | 2,0 | 66,9 | 1,6 |
| medium | em memória | 318 KB | 3,7 | 5,5 | 1,8 | 38,7 | 1,6 |
| medium | indexada | 40,7 MB | 4,3 | 6,3 | 2,0 | 20,1 | 1,5 |
| large | em memória | 502 KB | 7,8 | 10,5 | 2,7 | 1.120 | 2,4 |
| large | indexada | 9,3 MB | 9,1 | 11,8 | 2,7 | 1.108 | 2,3 |

Os escores de docking de um composto no projeto grande (`docking_scores`, 6
linhas, completo) saem em 1.076 ms, contra 2.375 ms na PHASE-05: o caminho frio
do projeto grande ficou cerca de duas vezes mais rápido com os índices da
PHASE-06 e com a projeção preenchida na cópia. As demais linhas estão de 0,2 a
2,5 ms acima das da PHASE-05, dentro da variação entre execuções, e o custo do
serviço continua constante, cerca de 2 ms por página, sem crescer com o tamanho
da tabela nem com o da execução.

### Equivalência leitor ↔ serviço

| Projeto | Tabelas | Indexadas | Páginas | Não expostas | Divergências | Divergências contra o CSV |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| small | 12 | 5 | 68 | 3 | 0 | 0 |
| medium | 14 | 8 | 86 | 5 | 0 | 0 |
| medium-history | 15 | 4 | 83 | 2 | 0 | 0 |
| large | 95 | 54 | 617 | 17 | 0 | 0 |
| **Total** | **136** | **71** | **854** | **27** | **0** | **0** |

As 27 tabelas não expostas são recusadas pelo leitor ao usuário (por exemplo uma
tabela aninhada de receptor); o serviço recusou cada uma delas também.

### Planos de consulta

Nos quatro projetos, as cinco consultas do caminho de leitura usam índice, sem
varredura de tabela:

| Consulta | Plano |
| --- | --- |
| `locate` | `SEARCH artifact_instances USING INDEX artifacts_occurrence` |
| `entity` | `SEARCH artifact_entities USING COVERING INDEX artifact_entities_entity` |
| `entity_instances` | `SEARCH artifact_instances USING INDEX artifacts_occurrence` |
| `stage_occurrences` | `SEARCH artifact_instances USING INDEX artifacts_project_stage` |
| `compound_stages` | `SEARCH artifact_instances USING COVERING INDEX artifacts_project_stage` |

### `R_query`

Abrir a execução do projeto grande (`dad6b1f3`) lendo o JSON inteiro leva
**13,686 s**; com a projeção de leitura, **0,1115 s** — `R_query = 99,2%`. O
limiar derivado da linha de base era ≤ 10% dela (6,83 s a frio, 2,65 s a morno):
0,1115 s é 1,6% do frio e 4,2% do morno. Nos projetos menores a leitura sem
projeção já é rápida, e a projeção ainda a divide por cerca de dez (33,8 → 3,1 ms
no small; 31,6 → 2,3 ms no medium-history; 32,1 → 3,2 ms e 35,4 → 2,8 ms nas duas
execuções do medium).

### Painéis de resultados

76 chamadas de painel medidas nos quatro projetos (38 no grande, 15 no
medium-history, 11 no medium, 11 no small), cada uma com a primeira chamada e a
mediana de 5 repetições mornas.

| Projeto | Chamadas | 1ª chamada, mediana | Morna, mediana | Morna, máximo | Varreduras de resultados |
| --- | ---: | ---: | ---: | ---: | ---: |
| small | 11 | 31 ms | 11 ms | 35 ms | 0 |
| medium | 11 | 35 ms | 10 ms | 78 ms | 0 |
| medium-history | 15 | 24 ms | 10 ms | 52 ms | 0 |
| large | 36 | 642 ms | 518 ms | 6,91 s | 0 |

Nenhuma chamada varre diretórios de resultados do projeto. As nove varreduras
contadas são todas fora desse escopo: cinco `glob` de bibliotecas lendo os seus
próprios dados (os estilos do matplotlib) e quatro `iterdir` do diretório de
cache descartável, que existe para limitar o seu tamanho.

Duas chamadas do projeto grande falham, antes e depois, com "Execução não
encontrada": as listagens de arquivos do consenso e da dinâmica citam saídas de
execuções que a reprodução não copia. É o mesmo achado da PHASE-06, e continua
pendente: uma listagem cuja origem cita uma execução ausente falha por inteiro,
em vez de mostrar o arquivo sem rótulo de origem.

As três chamadas mais lentas do projeto grande continuam sendo a listagem de
arquivos do DOCK6 (6,91 s), a abertura da aba de resultados (5,74 s) e a
listagem do Vina (3,12 s), contra 6,55 s, 5,40 s e 2,95 s na PHASE-06 — de 3% a
6% acima, na mesma ordem de grandeza da variação entre repetições. A aba de
resultados do projeto grande era a pendência que a PHASE-06 deixou para esta
fase; ela **não** foi resolvida: o tempo restante está na cópia profunda de
`adopted` e em `accounted_preparation_exclusions`, que fazem parte da semântica
de reaproveitamento, e mexer nelas é mudar essa semântica. Fica registrada como
pendência na seção 20.

### `IO`

Catálogo e índices sobre o tamanho do projeto, no workspace real. O banco tem
9,158 GB em arquivo e 7,960 GB em páginas usadas, medidos com `dbstat`
([io_dbstat.json](io_dbstat.json)); as páginas se dividem assim:

| Componente | Bytes | Do banco |
| --- | ---: | ---: |
| `runs` (o JSON de execução das versões anteriores) | 6.382.477.312 | 80,2% |
| Catálogo: tabelas de identidade e os seus índices | 1.394.208.768 | 17,5% |
| Projeções de leitura (`result_read_*`) | 183.271.424 | 2,3% |

O catálogo é compartilhado pelos quatro projetos, e o projeto grande responde
por 405.919 das 409.000 linhas de `artifact_instances` (99,2%). Atribuindo-lhe
todo o catálogo, que é a leitura pessimista:

| Projeto | Projeto (B) | Catálogo atribuído (B) | Índice de resultados em arquivo (B) | `IO` | Linhas em `artifact_instances` |
| --- | ---: | ---: | ---: | ---: | ---: |
| small | 199.276.569 | — | 0 | ~0% | 144 |
| medium | 2.027.322.873 | — | 0 | ~0% | 471 |
| large | 234.393.732.149 | 1.394.208.768 | 21.893.120 | **0,60%** | 405.919 |

O projeto medium-history foi excluído e já não tem pasta; as suas 2.408 linhas
de catálogo continuam no banco. Os três projetos que existem em disco somam
236,6 GB, e o banco inteiro — incluindo os 6,38 GB de JSON das versões
anteriores, que o catálogo substitui e não acrescenta — é 3,9% disso.

O `IO` não cresce com o número de reusos, como o limiar pede, mas **cresce com o
número de execuções indexadas**: as 405.919 linhas do projeto grande cobrem
122.572 ocorrências distintas em 23 execuções indexadas, porque cada execução
indexada registra as suas próprias linhas. É o REQ-CAT-005, que continua
`BLOCKED` e está na seção 20.

## 19. Compromissos

| Compromisso | O que ganhamos | O que pagamos |
| --- | --- | --- |
| Chaves mapeadas, não reescritas | Nenhum resultado científico já calculado foi invalidado por esta fase (0 identidades movidas) | Três assinaturas mantêm `schema_version` implícito, e o modelo carrega a tradução |
| Identidade do processamento no digest dos arquivos | Uma mudança de método invalida o que depende dela, automaticamente | Uma mudança que não é de método também invalida, e precisa de alias auditado; arquivos de chave crua não podem ser editados |
| Registro por unidade em arquivo JSONL | `CHR` e `ACR` medidos, e toda recusa explicada | Uma escrita por unidade e um arquivo a mais por execução |
| `SubjectIndex` derivado e descartável | Uma recusa nomeia o componente que mudou | Apagá-lo custa a explicação, e um assunto mal escolhido confunde os motivos |
| Proteção calculada por referência, não contada | Nenhum arquivo citado por execução ou catálogo é apagado | Cada simulação de limpeza recalcula o conjunto protegido (174 s no projeto grande) |
| CSV autoritativo, índice derivado | Compatibilidade total com as versões anteriores e com ferramentas externas | O índice é sobrecusto de armazenamento (`IO`), medido por projeto |

## 20. Limitações, trabalho futuro e requisitos `BLOCKED`

Nada aqui está marcado como concluído. Cada item diz o que existe, o que falta e
por quê.

### Validações bloqueadas pelo ambiente

| Item | Estado | Justificativa |
| --- | --- | --- |
| Dinâmica molecular com motor real | `BLOCKED` | `sander`, `pmemd` e `parmchk2` não estão instalados neste ambiente. O cache de pares, os seus componentes e o registro por unidade estão implementados e cobertos por testes (`DynamicsCheckpointTests`), e a preparação Amber é exercida com `antechamber` e `teLeap` reais |
| ADMET-AI | `BLOCKED` | O modelo não está instalado (`scripts/setup_admet_ai.py` o instala). O caminho de regras locais foi validado com RDKit real: 12 unidades, 100% reaproveitadas a morno |

### Lacunas de implementação encontradas nesta fase

| Lacuna | Efeito | Por que não foi corrigida aqui |
| --- | --- | --- |
| A aplicação de uma limpeza de retenção não tem ponto de entrada na interface: `lifecycle.apply` só é chamada pelos testes | O dono vê a simulação pelo script e não consegue aplicá-la pela aplicação | É trabalho de interface, fora do escopo da #15; registrado como desvio na [ADR-010](../../adr/0010-artifact-lifecycle-and-retention.md) |
| Forçar um bloco e ignorar o cache de um bloco existem no serviço, não na interface | O usuário só tem a pergunta de reaproveitamento, que vale para a execução inteira | Mesma razão; já registrado nos requisitos de validação da ADR-005 |
| A unidade de sítio do DOCK6 registra o reuso, não o primeiro cálculo | Essa unidade entra no `CHR` só com acertos (1 de 24 nesta validação) e os seus segundos evitados ficam desconhecidos | A verificação prévia que pula o `restore` está em `dock6_cache.py`, e a chamada em `caad/docking.py`: os dois têm digest de chave crua, sem alias possível. Corrigir invalidaria todas as grades DOCK6 já calculadas. Registrado como desvio na [ADR-004](../../adr/0004-cache-signature-model.md) |
| O modo `auto` do DOCK6 em lote misto (seção 14) | Um composto sem pose ligada pode desaparecer da tabela de resultados | Mudar a resolução de modo muda qual protocolo DOCK6 roda; é decisão científica do dono, e a causa é anterior à #6 |

### Identidades movidas sem alias auditado

Medido com uma árvore de trabalho por commit de fase:

| Transição | Identidades canônicas movidas | Alias auditado |
| --- | --- | --- |
| PHASE-01 → 02 → 03 → 04 | 0 | sim, por fase |
| PHASE-04 → PHASE-05 | 6 | **não** |
| PHASE-05 → PHASE-06 | 8 | **não** |
| PHASE-06 → PHASE-07 | 7 | **não** |
| PHASE-07 → PHASE-08 | 0 | sim, um por PR |

O efeito é recálculo, não ciência errada: etapas cujo método não mudou perderam
o reuso nas três fases do meio. Restaurar esse reuso exige um alias auditado, e
um alias auditado exige revisar arquivo por arquivo o que mudou no escopo de
cada digest entre a PHASE-04 e a PHASE-07, para afirmar que o método é o mesmo.
Essa revisão não foi feita, e sem ela um alias afirmaria o que ninguém
verificou. Fica como trabalho futuro, com o método de medição já pronto neste
relatório.

### Decisões pendentes do dono, herdadas da PHASE-07

- tornar a forma compacta do histórico o padrão de gravação (hoje ela é
  verificada e opcional) — [#41](https://github.com/mpiress/BioMolExplorer/issues/41);
- no workspace real: reconstruir o catálogo das duas execuções divergentes,
  aplicar a retenção aos três projetos excluídos, compactar os snapshots
  (192 GB recuperáveis, medidos) e rodar `backfill_projections`, que está
  disponível e nunca foi executada ali —
  [#43](https://github.com/mpiress/BioMolExplorer/issues/43).

As quatro continuações desta fase estão abertas como issues, com o critério de
aceite de cada uma: remover as raízes de cache redundantes
([#40](https://github.com/mpiress/BioMolExplorer/issues/40)), o padrão compacto
do histórico e a revisão do limiar de `R_storage`
([#41](https://github.com/mpiress/BioMolExplorer/issues/41)), auditar as
identidades que as PHASE-05 a 07 moveram
([#42](https://github.com/mpiress/BioMolExplorer/issues/42)) e a manutenção do
workspace de referência
([#43](https://github.com/mpiress/BioMolExplorer/issues/43)).

### Limites de medição desta fase

- O `S_comp`, o `CHR` e o `ACR` com motores reais foram medidos no projeto de
  validação 1ABE, que é pequeno por construção. Repetir o pipeline grande com
  motores reais leva horas por execução, e a dinâmica molecular não roda neste
  ambiente. As métricas de consulta e de visualização cobrem os quatro projetos
  de referência, dos pequenos ao grande.
- As passagens a frio e a morna são uma repetição cada, não uma série: o que
  elas estabelecem é a identidade dos resultados e o acerto de 100%, não um
  intervalo de confiança do tempo.
- O "frio" das medições de consulta despeja do cache de páginas os arquivos
  envolvidos, não os metadados de diretório, que exigiriam root — a mesma
  limitação declarada na PHASE-00.

## Revisão das ADR-001 a ADR-012

As doze ADRs do plano estão aceitas, nos dois idiomas, e cada uma declara os
seus requisitos de validação e os seus desvios da especificação de referência.
Esta revisão conferiu três coisas em cada uma: se as evidências que ela cita
existem no checkout, se os desvios declarados continuam verdadeiros, e se a
PHASE-08 criou algum desvio novo.

**Todas as referências de teste das doze ADRs resolvem** no checkout atual —
módulos, classes e métodos nomeados existem; os scripts citados existem.

| ADR | Assunto | Revisão |
| --- | --- | --- |
| ADR-001 | Identidade do artefato científico | Sem mudança. Os quatro desvios declarados (colunas extras em `operations`, `operation_inputs` com `position`/`asset_id`/`role`, as duas tabelas adicionais e a ausência de chave estrangeira em `content_sha256`) continuam exatos e estão refletidos na seção 6 |
| ADR-002 | Tecnologia do catálogo | Sem desvio, como ela própria declara. SQLite com WAL, conexões curtas e o fallback existente |
| ADR-003 | Armazenamento por conteúdo | Os três desvios continuam válidos: sem reflink neste sistema de arquivos, resultados publicados fora do armazenamento nesta etapa, `preparation_cache` roteado na PHASE-03 |
| ADR-004 | Assinatura de cache | **Atualizada nesta fase**: a tabela de módulos migrados cobre agora todos os módulos da #15, e um desvio novo foi registrado — a unidade de sítio do DOCK6 registra o reuso e não o primeiro cálculo (seção 20) |
| ADR-005 | Dependência e invalidação | Sem mudança. O desvio da "previsão em vez de simulação" é exatamente o comportamento descrito na seção 12. A limitação do bypass/força pelo serviço já constava dos requisitos de validação |
| ADR-006 | Armazenamento analítico | Sem desvio. As duas respostas medidas (formato colunar não se justifica; o limiar não desce) continuam as mesmas, e esta fase não tocou o caminho |
| ADR-007 | Interfaces de acesso | Os três desvios continuam válidos. O cursor posicional com versão permanece a escolha; MD e grafos foram implementados na PHASE-06, como a ADR previa |
| ADR-008 | Publicação transacional | Sem desvio. Os seis testes de interrupção citados existem e cobrem os dois lados da confirmação |
| ADR-009 | Migração e compatibilidade | Sem mudança. O desvio declarado (importação não desduplica entre projetos do destino) é deliberado e aparece no guia do usuário |
| ADR-010 | Ciclo de vida e retenção | **Atualizada nesta fase**: a afirmação "aplicar uma limpeza é uma ação do dono na aplicação" não se sustenta no checkout — `lifecycle.apply` não é chamada por nenhum caminho da aplicação. O mecanismo existe e é testado; falta a ligação à interface |
| ADR-011 | Recuperação para visualização | Sem mudança. Os três desvios (tela de resultados não migrada, sem prefetch, cache só das imagens) continuam exatos |
| ADR-012 | Autoridade dos metadados e proveniência | Sem mudança. O desvio sobre `content_observations` em vez de `artifact_migration_issues` continua correto e aparece na seção 13 |

Duas observações que valem para o conjunto, e que esta revisão registra em vez
de esconder:

1. **Nenhuma ADR declara a lacuna de alias das PHASE-05 a 07.** A ADR-004 agora
   diz que ela existe e quantas identidades foram movidas; a correção depende da
   revisão arquivo por arquivo descrita na seção 20.
2. **Três ADRs descrevem comportamento disponível pelo serviço e não pela
   interface** (ADR-005 para força e bypass, ADR-010 para a aplicação da
   limpeza, ADR-011 para a tela de resultados). Em todos os três casos isso está
   agora escrito na própria ADR, e não só no relatório da fase.
