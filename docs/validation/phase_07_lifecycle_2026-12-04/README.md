# Migração, integridade e ciclo de vida: PHASE-07 — 04/12/2026

PHASE-07 de #6 ([#14](https://github.com/mpiress/BioMolExplorer/issues/14)).
Branch `feat/phase-07-lifecycle`, a partir de `origin/test`. As decisões da fase
estão em [ADR-009](../../adr/0009-project-migration-and-compatibility.md),
[ADR-010](../../adr/0010-artifact-lifecycle-and-retention.md) e
[ADR-012](../../adr/0012-metadata-authority-and-provenance.md).

| Medida (workspace de referência, somente leitura) | Resultado |
| --- | --- |
| Snapshots do histórico do projeto grande, compactação medida | **211,7 GB → 19,6 GB** (192,1 GB recuperáveis; 463 snapshots, 37 blobs de etapas) |
| Limpeza padrão (derivados e restos), simulação no projeto grande | 2,0 GB em 73.352 arquivos; 0 arquivo protegido listado |
| Classes opcionais (cópias de entrada e intermediários), simulação | mais 4,1 GB |
| Conjunto protegido do projeto grande | 122.785 arquivos, 3,7 GB |
| Etapas publicadas com proveniência `none` | **60** de 357 (59 nos três projetos excluídos; 1 de 292 no projeto ativo) |
| Avaliação de integridade de todo o workspace (sem hash) | 41,9 s; 18 erros e 3 avisos informativos, detalhados abaixo |
| Investigações de testes I1 e I2 | **resolvidas**; os três `expectedFailure` foram removidos |
| Testes da fase | **24** em `test_lifecycle_integrity`, mais os ajustes listados em [Testes](#testes) |

## Método

Nada nesta fase gravou no workspace do usuário. O banco foi aberto com
`mode=ro`; a data de modificação de `workspace.sqlite3` é a mesma antes e
depois (29/11). Três medições:

1. **Compactação.** Um script percorreu todos os snapshots de cada projeto com
   `history_compaction.assess`, que lê o arquivo por `mmap` e calcula o tamanho
   compacto e os blobs sem gravar nada. Os blobs repetidos entre snapshots
   foram contados uma vez, e os blobs já existentes em `.history/run-stages`,
   descontados. Levou 35 min no projeto grande (cerca de 100 MB/s).
2. **Integridade e proveniência.** `scripts/catalog_maintenance.py assess`
   sobre o banco real (`mode=ro`), e `provenance.assess` sobre o JSON de cada
   execução.
3. **Simulação da limpeza.** O banco foi copiado para uma área temporária pela
   API de backup do SQLite, só a cópia recebeu a migração 3 do esquema, e
   `lifecycle.plan_project` rodou sobre ela. As pastas dos projetos foram só
   lidas. A cópia foi apagada ao final. `WorkspaceStore` não foi construído
   sobre o banco real, porque a sua construção migra o esquema e repete
   diários pendentes.

## Resultados

### Compactação do histórico

| Projeto | Snapshots | Hoje | Depois | Recuperável |
| --- | --- | --- | --- | --- |
| Projeto grande (ativo) | 463 | 211,69 GB | 19,63 GB | 192,06 GB |
| Excluído `44701cb5` | 61 | 16,8 MB | 14,9 MB | 1,9 MB |
| Excluído `5187a2bd` | 35 | 5,8 MB | 5,0 MB | 0,8 MB |

No projeto grande, 37 vetores de etapas distintos se repetem nos 463
snapshots. Depois da compactação sobram 9,8 GB de snapshots (os mapas de
arquivos e os estados que não são execuções) e 9,8 GB de blobs. Um snapshot de
5,6 GB vira 105 MB.

A compactação é a classe opcional `history_snapshots` e não roda sem
confirmação do dono. A medição não substitui nenhum arquivo; o teste de ida e
volta exata e a restauração após a compactação estão em
`SnapshotCompactionTests`.

### Simulação da limpeza

| Projeto | Padrão | Opcional (`materialized_inputs`, `unreferenced_run_files`) | Protegido | Tempo |
| --- | --- | --- | --- | --- |
| Projeto grande | 2,00 GB | 4,06 GB | 122.785 arquivos, 3,70 GB | 174 s |
| Excluído `ba933e6a` | 0 | 56 MB | 340 arquivos, 91 MB | 1,6 s |
| Excluído `44701cb5` | 125 MB | 266 MB | 487 arquivos, 759 MB | 1,6 s |
| Excluído `5187a2bd` | 7 MB | 48 MB | 155 arquivos, 52 MB | 0,9 s |

No projeto grande, a parte padrão são 73.338 arquivos de visões de entrada em
`.input-cache` (153 pastas nomeadas por digest, que nenhuma execução cita) e 14
índices de tabela em `cache/result-index`. O workspace não tem envios (a tabela
`assets` está vazia), então o conjunto protegido é formado pelos caminhos que
as execuções e o catálogo citam.

### Integridade

| Achado | Gravidade | Quantidade | Leitura |
| --- | --- | --- | --- |
| `catalog_divergence`, motivo `run_absent` | erro | 4 | Duas execuções do projeto grande não existem mais em `runs`, mas cerca de 30.200 linhas de `artifact_instances` e 18 manifestos de cada uma continuam no catálogo. `rebuild_catalog` as descarta |
| `missing_content` | erro | 8 | Arquivos de uma dessas execuções ausentes (`.biomolexplorer/jobs/d8cb…/artifacts`); a pasta do job não existe mais |
| `dangling_reference`, motivo `project_absent` | erro | 5 | Linhas derivadas de dois projetos que não existem mais (8.365 instâncias, 38.861 entidades, 769 manifestos). A eliminação anterior de projetos não apagava as tabelas derivadas; `purge_rows` agora apaga |
| `dangling_location` | erro | 1 | F-15: o projeto excluído `f55932e9` aponta para `~/Downloads/BioMol`, que não existe |
| `retained_deleted_project` | informativo | 3 | F-09: projetos excluídos mantidos no disco; elegíveis para `purge_deleted_projects` após 30 dias |

Nenhum hash divergente foi verificado nesta passada (`--content` não foi usado;
ele leria cada byte do workspace).

### Proveniência

| Projeto | Execuções | `full` | `none` | Motivo dominante |
| --- | --- | --- | --- | --- |
| Projeto grande (ativo) | 23 | 291 | 1 | `missing_output_hashes` |
| Excluído `f55932e9` | 7 | 6 | 0 | — |
| Excluído `ba933e6a` | 14 | 0 | 42 | `missing_software_identity` |
| Excluído `44701cb5` | 6 | 0 | 13 | `missing_software_identity` |
| Excluído `5187a2bd` | 2 | 0 | 4 | `missing_software_identity` |

As execuções `none` foram criadas entre 03/10/2026 e 09/11/2026. No projeto
ativo, a mudança de comportamento atinge uma etapa.

## Defeitos encontrados pela medição real

A medição real encontrou três defeitos que os testes não cobriam, corrigidos
antes deste relatório:

1. **Checkpoints de cálculo na limpeza padrão.** `calculation_cache` cria
   `.calculation-cache` dentro do destino que recebe, inclusive
   `.input-cache`. A classe `input_views` listava o índice e os bloqueios desse
   cache. Agora nada abaixo de `.calculation-cache` ou de
   `.biomolexplorer/cache/calculations` é listado por classe nenhuma, e o teste
   de propriedade cobre os dois lugares (sem a correção, as cinco sementes
   falham).
2. **Contabilidade da compactação.** A simulação descontava os blobs novos e a
   aplicação não. As duas agora informam o ganho líquido. Snapshots cujas
   execuções aparecem uma só vez quase não ganham com a compactação, então a
   classe não lista nada quando o ganho total não é positivo.
3. **Linhas de execuções que não existem mais.** A integridade só comparava as
   execuções existentes com o catálogo. Agora ela também informa as linhas
   indexadas por execuções ausentes.

## I1 e I2

- **I1** (`test_result_persistence`, dois testes do cache v1): a política de
  teste registrava digests de operação antigos. Os testes agora montam a
  política com os digests e o ambiente atuais. Um teste novo prova que uma
  operação alterada depois da auditoria é recalculada.
- **I2** (`test_analysis_origins`): o pipeline salvo por uma versão anterior
  citava `NNN_rótulo/…`. `artifact_choices.legacy_batch_selector` traduz para
  `individual/NNN_rótulo___ação/…` quando a correspondência é única, e a
  referência é reescrita. A busca do teste passou a exigir as duas linhas
  esperadas.

## Testes

- `tests/test_lifecycle_integrity.py` (24): níveis de proveniência; cada falha
  injetada detectada e a reconstrução como ponto fixo que não grava arquivo;
  avaliação somente leitura (banco com `mode=ro`, bytes iguais); serviço e
  script; indexação no lugar com comparação de bytes e mtime, idempotente e
  retomada após interrupção; projetos com e sem descritores e com nomes
  `B01__` reabertos; limpeza com cinco populações aleatórias (simulação igual
  à aplicação, protegidos intactos, digest desatualizado não apaga nada); dono
  e execução ativa; compactação exata, com restauração e falha de
  verificação; eliminação de projetos excluídos; exportação v2 deduplicada, ida
  e volta, importação v1 e dois projetos com conteúdo comum.
- Ajustes por causa do bloqueio de proveniência: `test_stage_cache` (o teste
  de adoção de legado agora espera a recusa registrada),
  `test_docking_completed_reuse`, `test_redocking_completed_reuse` e
  `test_consensus_completion` (fixtures com identidade do software).
- `test_project_portability` (arquivos corrompidos das versões 1 e 2),
  `test_clear_all_results`, `test_md_result_deletion`,
  `test_global_artifact_names`, `test_import_files`: passam.
- Suíte completa: ver a descrição do PR.

## Pendências

- **O histórico continua crescendo na forma completa.** Só as execuções de
  docking, redocking e consenso gravam o evento na forma compacta. As 14
  chamadas de `WorkspaceStore.change` (salvar o pipeline, remover resultados e
  outras), a curadoria, a ordem de execução, a importação, a restauração, os
  convites e as demais execuções ainda gravam o JSON completo das execuções.
  A compactação recupera o que já existe, mas não impede o crescimento. Tornar a forma compacta o padrão na gravação é uma mudança no
  caminho de escrita do histórico, que fica para decisão do mantenedor.
- A limpeza e a avaliação não têm tela; estão disponíveis como serviço
  (`lifecycle.plan`/`apply`, `WorkspaceStore.integrity_report`) e pelo script.
- A importação não deduplica entre projetos do workspace de destino (cada
  projeto mantém o seu armazenamento por conteúdo, ADR-003).
- No workspace real, nada foi reparado nem limpo. A reconstrução do catálogo do
  projeto grande e a eliminação dos projetos excluídos são decisões do dono.
