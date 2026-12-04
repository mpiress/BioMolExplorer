# ADR-005 — Rastreamento de dependências e invalidação

- **Status:** Aceita
- **Data:** 2026-11-29
- **Fase:** PHASE-04 (#11)
- **Requisitos:** REQ-DEP-001, REQ-DEP-002, REQ-DEP-003, REQ-CACHE-004, REQ-CACHE-005, REQ-INT-003, AC-04-01, AC-04-02, AC-04-03, AC-04-04
- **Autores e revisores:** Michel

## Contexto

O grafo de operações e as arestas existem desde a PHASE-01, e a decisão de
reuso passou a registrar o seu motivo na PHASE-03. Faltava a pergunta que o
usuário realmente faz antes de executar: **o que isto vai recalcular?**

O que já existia:

- `execution_order.ordered` ordena o DAG a partir de `bindings.dependencies`.
- `PipelineService` reaproveita etapas concluídas pela chave de etapa, e o
  diálogo de reuso pergunta se deve reaproveitar — uma escolha **global**.
- `workspace.save_pipeline` já recusa salvar uma alteração que invalide
  resultados sem confirmação explícita, e poda os resultados afetados quando a
  confirmação vem.
- Execuções interrompidas **já são candidatas** a reuso numa nova submissão,
  verificadas por hash: a consulta de candidatos exclui apenas execuções
  ativas.

O que faltava:

| Lacuna | Consequência |
| --- | --- |
| Nenhuma previsão por bloco | A escolha de reuso é global; o usuário não vê o que será refeito antes de pagar por isso |
| Nenhum bypass por operação | Só existe "reaproveitar tudo" ou "nada" |
| Nenhuma recomputação forçada com cascata | Forçar um bloco não força o que depende dele |
| Nenhuma proteção de concorrência por assinatura | Duas submissões da mesma assinatura calculam duas vezes |
| Retomada de execução interrompida sem ação explícita nem prestação de contas | O trabalho validado é reaproveitado, mas ninguém diz o que foi adotado e o que não foi |

## Alternativas consideradas

| Alternativa | Vantagens | Desvantagens | Evidência |
| --- | --- | --- | --- |
| A — Planejador determinístico que prevê por bloco, com bypass e força em cascata, mais reivindicação por assinatura *(selecionada)* | O usuário vê o custo antes; a invalidação continua sendo marcação, nunca remoção; a decisão real segue registrada | A previsão não é a decisão: pode haver acerto onde ela previu recomputação | AC-04-01, REQ-CACHE-004 |
| B — Invalidar apagando os artefatos a jusante | Simples de raciocinar | REQ-DEP-002 proíbe: invalidação marca como obsoleto e nunca apaga conteúdo | 01.4 |
| C — Prever pela chave de etapa completa | Precisão máxima | A chave depende do **conteúdo** das saídas a montante, que não existem antes da execução; a previsão só seria possível executando | `stage_cache.stage_key` |
| D — Travar a assinatura com arquivo, como o `calculation_cache` | Mecanismo já existente | O lock é por chave de cache daquele módulo, não por assinatura de operação, e não cruza os workers do workspace pelo catálogo | REQ-CACHE-005 |

## Solução selecionada

### O planejador

`execution_plan.plan` produz, para cada bloco e em ordem de execução, um de
quatro desfechos:

| Desfecho | Quando |
| --- | --- |
| `reuse` | Há resultado adotável, com a origem |
| `recompute` | Não há, com o motivo |
| `bypassed` | O usuário ignorou o cache deste bloco |
| `blocked` | Algo de que ele depende não está no pipeline ou está bloqueado |

Ele é **determinístico** para um dado estado, e a função que consulta os caches
é um parâmetro — é isso que o torna testável sem workspace. O plano é gravado
com a execução, de modo que o que foi previsto fica legível ao lado do que a
execução decidiu.

### A previsão é conservadora, e o motivo importa

Um bloco cujo ancestral vai ser recomputado é previsto como `recompute`, porque
as entradas dele ainda não são conhecidas. Mas a assinatura cobre o
**conteúdo** das entradas: se o ancestral produzir bytes idênticos, a execução
ainda encontra acerto. **O plano nunca promete um reuso que não pode garantir**,
e um acerto onde ele previu recomputação é um resultado melhor, não uma
contradição.

Por isso a alternativa C foi recusada: prever pela chave completa exigiria o
conteúdo das saídas a montante, isto é, exigiria executar.

### Forçar não é recomputar

Um bloco que o usuário **força** entra em recomputação, e o que depende dele
também — o resultado dele será produzido de novo, então um descendente que
reaproveitasse o anterior ficaria obsoleto (REQ-CACHE-004). Mas a cascata
acontece pela propagação em ordem topológica, e não marcando os descendentes
como "forçados": cada um relata `upstream_recomputed`, que é a causa real, em
vez de afirmar que o usuário pediu um bloco que ele nunca mencionou.

### Um lote concluído na própria execução não é acerto de cache

É trabalho feito. Ele é adotado mesmo com o reuso desligado ou o bloco forçado,
porque o contrário faria uma pausa refazer o que já rodou, e um bloco forçado
entraria em laço a cada pausa. O bypass e a força recusam a **busca
histórica**, que é o que eles significam.

### Concorrência: uma computação por assinatura

`operation_claims` registra no catálogo quem está computando uma assinatura. O
segundo chamador não computa: espera e reaproveita o que for publicado — a
economia é a computação, não a espera.

Uma reivindicação deixada por um processo morto não pode travar a assinatura
para sempre, então a linha guarda o host e o processo. **A verificação de
processo decide sempre que pode responder**: um processo verificadamente vivo
mantém a reivindicação por quanto tempo for, porque uma operação científica fica
minutos dentro de código nativo sem tocar o catálogo, e desapossá-la faria dois
workers calcularem o mesmo — exatamente a duplicação que REQ-CACHE-005 existe
para impedir. O tempo limite governa apenas o que não se pode verificar, que são
as reivindicações de outro host. A abertura do workspace limpa as órfãs.

### Retomada de execução interrompida

Aprovada pelo mantenedor em 2026-11-29 como **opt-in explícito, com o padrão
inalterado**. Uma execução interrompida permanece interrompida até alguém pedir.

`continue_interrupted` **não retoma a execução no mesmo lugar**: ela inicia uma
execução que adota as saídas que ainda verificam por hash e recomputa o resto,
forçando os blocos que não puderam ser adotados — de modo que o que depende
deles também é refeito. É o que o cache de etapas já fazia, tornado deliberado e
prestando contas: o plano de retomada diz, bloco por bloco, o que foi adotado e
por que o resto não foi.

Nada é adotado pela força do estado registrado: um bloco que terminou com
sucesso mas cujo conteúdo publicado foi editado depois é recomputado, com o
motivo `content_changed`.

## Justificativa

A alternativa B é o que a intuição sugere e o que 01.4 proíbe: apagar resultados
científicos para manter o catálogo coerente. A C é mais precisa e impossível
antes da execução. A D já existe e resolve outro escopo.

O que esta decisão acrescenta é previsibilidade sem promessa falsa: o usuário vê
o que vai ser refeito, por bloco e com motivo, e pode agir sobre um bloco só.

## Compromissos

- **A previsão não é a decisão.** O plano pode prever recomputação onde a
  execução encontra acerto. O inverso não acontece por construção.
- **A prévia compara configuração, não assinatura.** Uma invalidação confirmada
  poda os resultados afetados, e então a prévia relata `no_candidate` em vez de
  `configuration_changed`; o segundo cobre uma mudança cujos resultados foram
  mantidos.
- **A reivindicação é por host.** Uma reivindicação de outro host é julgada pelo
  heartbeat, o que é o limite documentado de ADR-002.
- **A retomada é uma execução nova.** Não há retomada no mesmo identificador de
  execução, e o relatório diz isso em lugar de sugerir o contrário.

## Implicações científicas

Nenhum algoritmo, protocolo ou tolerância muda. A invalidação **marca**, nunca
apaga: nenhum conteúdo científico é removido por esta decisão. As regras de
contabilidade de exclusões seguem intactas — uma exclusão nunca se torna
sucesso.

A retomada adota apenas saídas cujo conteúdo verifica por hash, de modo que
nenhum resultado científico não verificado entra numa execução continuada.

## Implicações de migração

Aditiva. A migração 2 do catálogo cria `operation_claims`; o plano e a decisão
são campos novos nas etapas, gravados com a execução. Uma versão anterior da
aplicação ignora os campos e a tabela.

O comportamento documentado do ciclo de tarefas muda em um ponto, com aprovação
do mantenedor: uma execução interrompida passa a poder ser continuada por ação
explícita. `docs/architecture.md` registra isso nos dois idiomas.

## Requisitos de validação

| Critério | Verificação |
| --- | --- |
| AC-04-01 | `test_execution_plan`, `test_incremental_execution` — mudança localizada deixa montante e irmãos reaproveitando |
| AC-04-02 | `test_incremental_execution.ResumeTests` — adoção verificada por hash; saída editada não é adotada |
| AC-04-03 | `test_operation_claims` — oito submissões simultâneas elegem um vencedor |
| REQ-CACHE-004 | Bypass por bloco e força com cascata, pelo serviço |
| REQ-CACHE-005 | Recuperação de reivindicação órfã; processo vivo não é desapossado |
| REQ-DEP-002 | A invalidação não apaga conteúdo; a poda de resultados segue sendo a confirmação já existente de `save_pipeline` |

## Desvios da especificação de referência

| Desvio | Razão |
| --- | --- |
| A prévia é uma previsão de invalidação, não uma simulação da assinatura | A assinatura depende do conteúdo das saídas a montante; simulá-la exigiria executar |
| A retomada inicia uma execução nova em vez de continuar a mesma | O reaproveitamento verificado já existe por submissão; retomar o mesmo identificador exigiria reabrir o ciclo de vida das tarefas, sem ganho científico |
