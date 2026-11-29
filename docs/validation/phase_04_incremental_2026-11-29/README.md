# Execução incremental, recuperação e concorrência: PHASE-04 — 29/11/2026

PHASE-04 de #6 ([#11](https://github.com/mpiress/BioMolExplorer/issues/11)),
sobre o grafo da [PHASE-01](../phase_01_identity_catalog_2026-11-28/README.md),
o armazenamento da [PHASE-02](../phase_02_content_store_2026-11-28/README.md) e
as decisões de reuso da [PHASE-03](../phase_03_receptor_reuse_2026-11-28/README.md).
Branch `feat/phase-04-incremental`, a partir de `origin/test`.

A decisão da fase está em [ADR-005](../../adr/0005-dependency-invalidation.md).

| Medida | Antes | Agora |
| --- | --- | --- |
| Testes da fase | — | **26** (`test_execution_plan`, `test_operation_claims`, `test_incremental_execution`) |
| Escolha de reuso | global: tudo ou nada | **por bloco**, com bypass e força em cascata |
| Previsão antes de executar | nenhuma | **plano por bloco**, gravado com a execução |
| Concorrência por assinatura | duplicava a computação | **uma computação, os demais esperam** |
| Retomada de execução interrompida | inexistente | **opt-in explícito**, verificada por hash |
| Identidades de cache deslocadas | — | **1, depois 0 de 26** com equivalência auditada |

## O que já existia, e o que faltava

Vale registrar o que não precisou ser construído, porque o contrário levaria a
duplicar mecanismo:

- `execution_order.ordered` já ordena o DAG a partir de `bindings.dependencies`.
- `workspace.save_pipeline` **já recusa** salvar uma alteração que invalide
  resultados sem confirmação explícita, e poda os resultados afetados quando a
  confirmação vem.
- Execuções interrompidas **já eram candidatas** a reuso numa nova submissão,
  verificadas por hash: a consulta de candidatos exclui apenas execuções ativas
  (`pipeline.py`, `status NOT IN ('queued','running','awaiting_input')`). É por
  isso que `test_restart_reuse` passa desde antes desta fase.

O que faltava era a previsibilidade e o controle fino: nenhuma previsão por
bloco, nenhum bypass por operação, nenhuma força em cascata, nenhuma proteção de
concorrência por assinatura, e nenhuma prestação de contas sobre o que uma
retomada adota.

## O planejador

`execution_plan.plan` produz, para cada bloco e em ordem de execução, um de
quatro desfechos: `reuse` (com a origem), `recompute` (com o motivo),
`bypassed` ou `blocked`. É determinístico para um dado estado — a função que
consulta os caches é um parâmetro, e é isso que o torna testável sem workspace —
e o plano é **gravado com a execução**, de modo que o previsto fica legível ao
lado do que a execução decidiu.

### A previsão é conservadora, e isso é deliberado

Um bloco cujo ancestral vai ser recomputado é previsto como `recompute`, porque
as entradas dele ainda não são conhecidas. Mas a assinatura cobre o **conteúdo**
das entradas: se o ancestral produzir bytes idênticos, a execução ainda encontra
acerto. O plano nunca promete um reuso que não pode garantir, e um acerto onde
ele previu recomputação é um resultado melhor, não uma contradição.

Prever pela chave de etapa completa foi recusado por impossibilidade: a chave
depende do conteúdo das saídas a montante, isto é, exigiria executar.

### Dois erros meus, os dois de explicação

**Forçar não é o mesmo que recomputar.** Minha primeira versão propagava
`forced` para os descendentes, e então um bloco que o usuário nunca mencionou
aparecia com o motivo "recomputação pedida para este bloco". A cascata já
acontecia pela propagação em ordem topológica; removi a linha extra, e cada
descendente passou a relatar `upstream_recomputed`, que é a causa real.

**Um lote concluído na própria execução não é acerto de cache.** Eu havia
gateado também a busca entre os lotes concluídos da execução corrente pelo
bypass e pelo reuso global. O teste `test_repeated_pause_keeps_completed_batches_even_with_reuse_disabled`
pegou: isso faria uma pausa refazer o que já rodou, e um bloco forçado entraria
em laço a cada pausa. Trabalho já feito é adotado sempre; o bypass e a força
recusam a **busca histórica**, que é o que eles significam.

## Concorrência: uma computação por assinatura

`operation_claims` registra no catálogo quem está computando uma assinatura. O
segundo chamador não computa: espera e reaproveita o que for publicado — a
economia é a computação, não a espera. Oito submissões simultâneas da mesma
assinatura elegem **um** vencedor e sete esperam.

**Um erro meu que o teste pegou, e era o mais sério da fase.** Eu havia
documentado que uma reivindicação de outro host é julgada pelo heartbeat, mas o
código também desapossava um processo **local e vivo** que ficasse silencioso.
Isso é exatamente a duplicação que REQ-CACHE-005 existe para impedir: uma
operação científica fica minutos dentro de código nativo sem tocar o catálogo.
Agora a verificação de processo decide sempre que pode responder — um processo
verificadamente vivo mantém a reivindicação por quanto tempo for, um processo
morto a perde na hora, e o tempo limite governa apenas o que não se pode
verificar. A abertura do workspace limpa as órfãs.

## Retomada de execução interrompida

Aprovada pelo mantenedor em 29/11/2026 como **opt-in explícito, com o padrão
inalterado**. Uma execução interrompida permanece interrompida até alguém pedir.

`continue_interrupted` **não retoma a execução no mesmo lugar**, e o relatório
diz isso em vez de sugerir o contrário: ela inicia uma execução nova que adota as
saídas que ainda verificam por hash e recomputa o resto, forçando os blocos não
adotados para que o que depende deles também seja refeito. O plano de retomada
diz, bloco por bloco, o que foi adotado e por que o restante não foi.

Nada é adotado pela força do estado registrado: um bloco que terminou com
sucesso mas cujo conteúdo publicado foi editado depois é recomputado, com o
motivo `content_changed`. É o que `test_an_output_edited_after_the_run_is_not_adopted`
verifica.

## Uma observação sobre a prévia

A prévia compara a **configuração** de cada bloco com a da última execução
bem-sucedida, porque a assinatura não é computável antes da execução. Isso tem
uma consequência que vale registrar: quando uma invalidação é confirmada, a
plataforma **poda** os resultados afetados, e então a prévia relata
`no_candidate` em vez de `configuration_changed`. O segundo cobre uma mudança
cujos resultados foram mantidos. O teste afirma o comportamento real, não o que
eu esperava antes de medir.

## Identidades de cache

`pipeline.py` é lido diretamente por `stage_cache.implementation_digest`, de modo
que **uma** identidade se deslocou, registrada como equivalência auditada em
`resources/processing_compatibility.json`
(`audit_2026_11_29_incremental_execution`, 83 → 84 aliases). Nada da computação
muda: a chave de etapa é intocada, um lote já concluído continua sendo adotado,
a invalidação marca em vez de apagar, e as regras de contabilidade de exclusões
seguem iguais. Medido depois do registro: **as 26 voltaram ao valor anterior**.

## Estado dos requisitos

| Identificador | Estado | Evidência |
| --- | --- | --- |
| AC-04-01 | `IMPLEMENTED` | `test_execution_plan`, `test_incremental_execution` — montante e irmãos seguem reaproveitando |
| AC-04-02 | `IMPLEMENTED` | `ResumeTests` — adoção verificada por hash; saída editada não é adotada |
| AC-04-03 | `IMPLEMENTED` | `test_operation_claims` — um vencedor entre oito submissões |
| AC-04-04 | `IMPLEMENTED` | ADR-005 aceita; a mudança de comportamento aprovada e documentada nos dois idiomas |
| REQ-CACHE-004 | `IMPLEMENTED` | Bypass por bloco e força com cascata, pelo serviço |
| REQ-CACHE-005 | `IMPLEMENTED` | Reivindicação por assinatura, com recuperação de órfã |
| REQ-DEP-002 | `IMPLEMENTED` | A invalidação marca; a poda segue sendo a confirmação já existente de `save_pipeline` |
| REQ-DEP-003 | `IMPLEMENTED` | Plano determinístico, gravado com a execução |
| REQ-DEP-001 | `IN_PROGRESS` | Operações que publicam artefatos registram arestas; as que não publicam seguem fora do grafo |
| REQ-INT-003 | `IMPLEMENTED` nesta fase | A continuação adota apenas saídas verificadas |

## Limites desta fase

- **Operações que não publicam artefato continuam fora do grafo.** A derivação
  parte dos artefatos publicados, e registrar execuções sem saída exigiria
  observar a execução em vez de reconstruí-la. REQ-DEP-001 segue
  `IN_PROGRESS`.
- **A prévia não simula a assinatura**, pelo motivo acima.
- **A reivindicação é por host**, que é o limite documentado de ADR-002.
- **A retomada é uma execução nova**, não a mesma.
- A espera do segundo chamador por uma assinatura reivindicada ainda não está
  ligada ao executor: o mecanismo e a recuperação estão prontos e testados, e a
  integração ao laço de execução fica para a PHASE-08, junto da medição final.
- Fora de #6, segue aberta a investigação do passo 1 da triagem: topologia ou
  tipos atômicos MOL2 respondem por 694 compostos excluídos.

## Reprodução

```sh
conda activate BioMolExplorer
export PYTHONPATH=src:tests PYTHONDONTWRITEBYTECODE=1
python -m unittest discover -s tests
python -m unittest test_execution_plan test_operation_claims test_incremental_execution -v
```
