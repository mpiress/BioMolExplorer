# ADR-010 — Ciclo de vida e retenção de artefatos

- **Status:** Aceita
- **Data:** 2026-12-04
- **Fase:** PHASE-07 (#14)
- **Requisitos:** REQ-MIG-003, REQ-STO-005, REQ-STO-006, REQ-INT-001, AC-07-03
- **Autores e revisores:** Michel

## Contexto

A PHASE-00 mediu para onde vai o disco do workspace de referência:

- snapshots do histórico com o JSON completo das execuções em cada evento,
  211,7 GB em 463 arquivos (F-01);
- projetos excluídos mantidos no disco sem política de retenção, cerca de
  2,6 GB em quatro projetos (F-09);
- uma localização de projeto apontando para uma pasta que não existe mais
  (F-15).

A única exclusão disponível antes desta fase era `clear_results`, que remove os
resultados de um projeto ou de uma etapa. Caches derivados, objetos órfãos do
armazenamento por conteúdo e restos de operações interrompidas não tinham
limpeza nenhuma.

Uma limpeza que apaga uma entrada fornecida, um resultado final ou o conteúdo
de que um snapshot do histórico precisa destrói trabalho científico que talvez
não possa ser refeito. Por isso a limpeza precisa saber o que é protegido antes
de saber o que é recuperável.

## Alternativas consideradas

| Alternativa | Vantagens | Desvantagens |
| --- | --- | --- |
| A — Conjunto protegido calculado a cada plano, classes recuperáveis, simulação com digest, aplicação confirmada pelo diário de transações de resultados *(selecionada)* | O usuário vê exatamente o que sai; um projeto que mudou no meio é recusado; seguro contra queda | Cada plano lê todo o JSON das execuções do projeto |
| B — Contagem de referências guardada no catálogo e decrementada na exclusão | Planos baratos | Um decremento perdido apaga conteúdo protegido; o catálogo é derivado (ADR-012) e não serve de base para apagar |
| C — Expiração por tempo de tudo que não foi tocado em N dias | Simples | Resultados finais raramente são tocados; seriam apagados |
| D — Apagar projetos excluídos imediatamente | Recupera o F-09 | Uma exclusão não pode ser desfeita; não há janela de retenção |

## Solução selecionada

### O que nunca é apagado

O conjunto protegido é calculado a cada plano a partir das autoridades
(ADR-012):

- envios e arquivos fornecidos (`assets`), e resultados fornecidos de versões
  anteriores que não têm entrada na biblioteca (`lifecycle.protected_originals`,
  usado também por `clear_results`);
- todo caminho que qualquer JSON de execução menciona (resultados publicados,
  entradas obtidas, manifestos de entrada, logs), de toda execução, inclusive
  as ativas, e todo caminho que o catálogo indexa ou que o indexador de legado
  observou. Um diretório referenciado protege tudo abaixo dele, e um caminho
  também é reconhecido pelo trecho após `/runs/<id da execução>/`, de modo que
  uma pasta de projeto movida por uma versão anterior continua protegida;
- conteúdo do histórico referenciado por um snapshot;
- `.exports`, e os checkpoints de cálculo de `calculation_cache` e
  `preparation_cache`, que são trabalho científico reaproveitável.

### Classes recuperáveis

| Classe | Padrão | O quê |
| --- | --- | --- |
| `derived_views` | Sim | `.biomolexplorer/cache/views` e `cache/result-index`, refeitos sob demanda |
| `input_views` | Sim | Entradas de `.input-cache` que nenhuma execução referencia |
| `orphaned_objects` | Sim | Objetos do armazenamento por conteúdo que nenhuma linha do catálogo usa nem registra |
| `interrupted_leftovers` | Sim | Pastas `.clear-*`, `restore-*`, `.cleanup-*` sem diário vivo; temporários `pending-*` e `.compact-*` |
| `orphaned_history` | Não | Blobs do histórico que nenhum snapshot referencia (lê todos os snapshots) |
| `history_snapshots` | Não | Snapshots na forma completa reescritos na forma compacta verificada (ADR-009) |
| `materialized_inputs` | Não | Cópias de entradas nas pastas das execuções que nenhuma execução referencia |
| `unreferenced_run_files` | Não | Outros arquivos intermediários de execuções concluídas que nenhuma execução referencia |

A política padrão só seleciona dados derivados e restos. As outras classes
aparecem na simulação com seus tamanhos e só são aplicadas quando o usuário as
seleciona.

### Duas chamadas

`lifecycle.plan(store, token, project_id, classes)` é a simulação. Só o dono
pode chamá-la. Ela devolve, por classe, o número de arquivos, os bytes, até 20
exemplos, o tamanho do conjunto protegido e um SHA-256 da lista exata.

`lifecycle.apply(store, token, project_id, digest, classes)` calcula o plano de
novo e recusa se o digest diferir ou se houver execução ativa. Depois:

1. compacta os snapshots selecionados um a um (cada troca é atômica e
   verificada, então não precisa de diário);
2. move todos os outros arquivos listados para `.history/.cleanup-<id>` por uma
   `ResultTransaction` com escopo `lifecycle` (ADR-008). O banco confirma e
   então a pasta temporária é removida. Uma interrupção antes ou depois da
   confirmação é recuperada na próxima abertura;
3. registra a ação em `lifecycle_actions` e grava um arquivo de auditoria em
   `.history/cleanup/<id>.json` com a lista completa.

`clear_results` usa os mesmos originais protegidos e registra suas próprias
ações (`clear_results`, `remove_results`) em `lifecycle_actions`.

### Projetos excluídos

Versões anteriores ao fluxo de exclusão atual só marcavam o projeto como
excluído. `lifecycle.deleted_projects` lista os projetos do dono nesse estado,
com tamanho e idade. Um projeto é elegível após uma retenção de 30 dias,
contados da última atualização. `purge_deleted_projects` exige o digest dessa
simulação e remove a pasta e as linhas de cada projeto elegível pelo diário de
exclusões pendentes de `project_folders`.

### Integridade

`integrity.assess` é a contraparte somente leitura: informa conteúdo ausente,
hash divergente, objetos órfãos, referências e localizações pendentes,
divergência do catálogo e transações interrompidas, com uma gravidade para
cada um. Ela não repara nada. `WorkspaceStore.integrity_report` a oferece ao
dono do projeto, e `scripts/catalog_maintenance.py assess` a executa sobre um
banco aberto com `mode=ro`.

## Justificativa

Calcular o conjunto protegido a partir das autoridades a cada plano significa
que um erro no catálogo não causa uma exclusão. O pior que um erro numa tabela
derivada pode fazer é proteger demais. O digest fecha a distância entre o que o
usuário viu e o que é apagado. Passar pelo diário existente reaproveita um
caminho de recuperação que a PHASE-02 já testa.

## Compromissos

- Um plano lê todo o JSON das execuções do projeto: segundos no projeto grande
  de referência. A limpeza é ocasional, então isso é aceito.
- `orphaned_history` e `history_snapshots` leem todos os snapshots. Por isso
  são opcionais.
- Projetos excluídos só são eliminados sob pedido; nada roda por temporizador.

## Implicações científicas

Nada que uma execução referencia pode ser apagado. Uma limpeza que remove uma
visão derivada ou uma visão de entrada só custa tempo na próxima vez que ela
for necessária.

## Implicações de migração

`lifecycle_actions` é adicionada pela versão 3 do esquema. Diários gravados
antes desta fase não têm escopo e são lidos como `results`.

## Requisitos de validação

- `tests/test_lifecycle_integrity.py` (`LifecycleTests`): para várias
  populações aleatórias, os arquivos listados são exatamente os removidos, os
  protegidos mantêm seus bytes, um digest desatualizado não remove nada, a ação
  é auditada, um segundo plano vem vazio; planos só pelo dono; execuções
  ativas bloqueiam a aplicação.
- `tests/test_lifecycle_integrity.py` (`SnapshotCompactionTests`,
  `DeletedProjectRetentionTests`).
- `tests/test_clear_all_results.py`, `tests/test_md_result_deletion.py`.
- A avaliação somente leitura e a simulação no workspace de referência
  ([relatório](../validation/phase_07_lifecycle_2026-12-04/README.md)).

## Desvios da especificação de referência

- A proteção é calculada a partir das referências, não guardada como contagem
  (alternativa B). A issue pedia contagem de referências a partir das arestas
  do catálogo; as arestas são usadas, mas como parte do conjunto protegido e
  não como contadores.
- Aplicar uma limpeza é uma ação do dono na aplicação. O script só imprime a
  simulação.
- **Revisto na PHASE-08 (#15):** no checkout atual, `lifecycle.apply` não é
  chamada por nenhum caminho da aplicação — só pelos testes. A simulação está
  disponível por `scripts/catalog_maintenance.py plan`; a aplicação pelo dono,
  descrita acima, ainda não tem ponto de entrada na interface. O mecanismo (duas
  etapas, confirmação por digest, conjunto protegido, diário e auditoria) está
  implementado e coberto por testes de propriedade; o que falta é a ligação à
  interface. A limpeza de resultados que existe na interface ("Remover todos os
  resultados" e "Limpar tudo") é o fluxo anterior, de `result_files`, e não
  aplica as classes de retenção desta ADR.
- **Emenda de 06/12/2026 (#41):** a migração do histórico ganhou ponto de
  entrada, e só ela. `scripts/catalog_maintenance.py compact-history` aplica uma
  única classe, `history_snapshots`, pelas duas etapas desta ADR: exige o digest
  da simulação da mesma classe, grava a linha em `lifecycle_actions` e o arquivo
  de auditoria, e recusa a aplicação se o projeto mudou. Ele **não apaga nada** —
  cada snapshot é substituído por um equivalente verificado byte a byte ou fica
  como estava —, então o desvio acima continua valendo para as classes que
  removem conteúdo: essas seguem sem ponto de entrada fora da aplicação.
  `lifecycle.apply` foi dividida em `apply` (com a checagem de dono, para a
  aplicação) e `apply_project` (sem ela, para manutenção local), espelhando o
  par `plan`/`plan_project` que já existia.
- **Emenda de 06/12/2026 (#59):** com a [ADR-013](0013-published-result-management.md),
  um resultado publicado é um nome do seu objeto, então apagar o nome publicado
  não libera byte nenhum. As três ações em que o usuário **pede** a remoção —
  a curadoria de um complexo com falha, a poda de resultados invalidados ao
  salvar o pipeline e o Clear All — passam a descartar também os objetos que
  nenhuma linha do catálogo referencia mais, e relatam quantos saíram. Isso não
  abre exceção ao princípio acima: o que continua sem rodar sozinho é a
  manutenção das classes desta ADR, que remove o que **ninguém** pediu para
  remover. Aqui a varredura é a segunda metade de uma remoção pedida, pelo mesmo
  critério de referência que a classe `orphaned_objects` usa, no momento em que
  os nomes desaparecem em vez de ficar para depois. Uma varredura que falha é
  registrada e não desfaz a remoção já efetivada.

- **Emenda de 07/12/2026 (#59): como os bytes passam a ser contados.** A
  [ADR-013](0013-published-result-management.md) dá dois nomes a cada resultado
  publicado, e isso separa duas perguntas que antes tinham a mesma resposta.
  *Quanto apagar este nome libera* continua sendo zero quando o inode tem outro
  nome: é a regra das classes recuperáveis, correta desde a #40 para as visões
  de entrada, e nenhuma classe a muda. *Quanto um conjunto de arquivos ocupa*
  é outra coisa, e é o que vale para o conjunto protegido e para a pasta de um
  projeto excluído, onde **todos** os nomes saem juntos: ali cada inode é
  contado uma vez. Aplicar a primeira regra ao segundo caso relataria um projeto
  cheio de resultados como não ocupando byte nenhum, e prometeria zero para uma
  purga que libera tudo. O conjunto protegido passa a informar também `inodes` e
  `shared` — a parte cujos bytes o armazenamento guarda sob o seu próprio
  endereço, paga uma vez para os dois nomes juntos.

- **Emenda de 07/12/2026 (#59): a migração dos resultados já em disco.** Os
  resultados de qualquer versão anterior à #59 são arquivos comuns com
  `storage_ref` nulo. `store_adoption.plan` e `store_adoption.apply` os trazem
  para a gestão pelas mesmas duas chamadas desta ADR: a simulação só lê e
  devolve o SHA-256 da lista exata; a aplicação recalcula a lista, recusa se o
  digest diferir ou se houver execução ativa, adota em lotes confirmados,
  registra a ação `adopt_published` em `lifecycle_actions` e grava a auditoria
  em `.history/adoption/<id>.json`. Nada é copiado e nada é apagado: um
  resultado passa a ser um nome do seu próprio objeto, e um resultado cujos
  bytes divergem da identidade registrada é **recusado e deixado como está** —
  a migração é o momento errado para decidir o que uma divergência significa.
  Ela não precisa de diário, e isso vale ser dito em vez de deduzido: cada passo
  é atômico e os dois desfechos são consistentes, porque um resultado não adotado
  resolve pelo caminho publicado com o digest verificado lá, que é o que toda
  versão anterior fazia com todos eles. Uma interrupção deixa o projeto meio
  migrado e inteiramente utilizável, e repetir a migração a termina. A entrada é
  `scripts/catalog_maintenance.py plan-adoption` e `adopt-results`, como a
  `compact-history` da #41.

- **Emenda de 07/12/2026 (#40): o segundo passo ganhou porta de entrada.** O
  desvio revisto na PHASE-08 era real e sobreviveu a duas emendas: `plan` tinha
  entrada, `apply` não tinha nenhuma a não ser por uma classe. O
  `scripts/catalog_maintenance.py clean` é essa entrada, pelas duas etapas desta
  ADR e sem nada novo no mecanismo: exige o digest que a simulação imprimiu,
  refaz a simulação, recusa se o digest não confere mais ou se há execução
  ativa, remove pelo diário de transações e grava a linha em
  `lifecycle_actions` e a auditoria em `.history/cleanup/`. A seleção de classes
  faz parte da listagem que o digest cobre, então pedir a aplicação com outra
  seleção é recusado pelo digest e não precisa de uma segunda conferência. O que
  continua em aberto é a **ligação à interface**, e por uma razão que vale
  registrar em vez de tratar como pendência: um comando pode exigir o digest de
  uma simulação revisada, um botão não. A limpeza de resultados que existe na
  interface continua sendo o fluxo anterior, de `result_files`, e não aplica
  estas classes.

  A medida que motivou a ordem desta decisão: no projeto vivo do workspace de
  referência, as raízes de cache somam 41 MB de um projeto de 220 GiB — 0,019% —,
  enquanto `.history/snapshots` sozinho ocupa 198 GiB. Remover uma raiz de cache
  recomputaria trabalho científico válido para devolver um décimo de milésimo do
  projeto; o que o dono precisava era poder aplicar o que a simulação já listava.

  **Emenda de 08/12/2026 (#77): duas sobras que nenhuma classe alcançava.** As
  classes desta decisão operam **dentro** da pasta de um projeto, e por isso
  duas coisas ficavam fora de qualquer manutenção. A primeira é o banco: apagar
  linhas não devolve espaço, porque o SQLite guarda as páginas livres até um
  `VACUUM`, e nenhum caminho do produto executava um — quem apagava muito
  resultado ficava com o arquivo no tamanho do pico. `plan-vacuum` e `vacuum`
  passam a oferecê-lo pelas mesmas duas etapas, com o digest da simulação, a
  verificação de que há espaço temporário da ordem do banco, e a contagem de
  linhas de todas as tabelas antes e depois. Não roda sozinho, e a simulação é o
  que mostra por quê: depois da reconciliação abaixo, o workspace de referência
  tinha 177 páginas livres, 724.992 B — reescrever 7,6 GB para devolver isso não
  se justifica, e agora isso é visível antes de pedir. `auto_vacuum=INCREMENTAL`
  foi considerado e deixado de fora: mudá-lo num banco existente exige ele mesmo
  um `VACUUM` completo e passa a reservar páginas de ponteiro em todo o banco; a
  simulação informa o modo atual e o custo, e a troca não é feita.

  A segunda é `project_locations`. `plan-locations` e `reconcile-locations`
  classificam cada projeto e tratam cada caso pelo que ele é. Remover só a linha
  de um projeto excluído sem pasta **não** conserta o diagnóstico: a resolução
  cai no caminho padrão, que também não existe, e o `dangling_location` apenas
  se move — então as linhas do projeto saem, pelo mesmo `purge_rows` do fluxo de
  exclusão, já que um projeto logicamente excluído e sem nada em disco não tem o
  que preservar. Um projeto cuja pasta existe mas que não tem linha ganha uma,
  para que a resolução deixe de depender do padrão. Um projeto **vivo** cuja
  pasta desapareceu é só relatado: isso é decisão do dono.

  E uma regra que a medição impôs: sem linha e sem pasta no caminho padrão,
  **nada é removido**. Essa leitura é indistinguível da que uma cópia do banco
  produz, onde o padrão cai dentro da cópia, que não tem arquivo nenhum — a
  primeira simulação desta issue, rodada numa cópia, propôs apagar um projeto
  cujos dados estavam intactos. Só uma linha gravada que nomeia uma pasta
  ausente é afirmação sem ambiguidade sobre o workspace à frente. Aplicado no
  workspace de referência, com autorização e backup: a avaliação de integridade
  passou de 1 erro a **zero**, dos 18 iniciais. Ver
  `docs/validation/workspace_maintenance_2026-12-08`.

  **Emenda de 09/12/2026 (#85): um artefato que outra etapa reescreveu na pasta
  do produtor.** `perform_redocking` gravava `pdb_codes.csv` na pasta de onde lia
  os complexos, e essa pasta é a pasta de artefatos de quem buscou as estruturas.
  Gravava o índice reduzido aos pares que sobreviveram à preparação, de modo que
  **uma única preparação com falha truncava a tabela do próprio produtor**, e o
  manifesto do produtor nunca era re-registrado. Como uma unidade cujo manifesto
  não confere nunca mais é reusada, 57 unidades do workspace de referência
  ficaram irreusáveis sobre três arquivos. O wrapper não grava mais ali: devolve
  o índice exatamente como o encontrou, na falha também. Isso impede dano novo e
  não desfaz o que já está registrado.

  `plan-artifact-repair` e `repair-artifacts` são o desfazer, pelas mesmas duas
  etapas. A decisão que importa é **restaurar, não abençoar**: re-registrar o
  manifesto contra o que estiver em disco tornaria as unidades reusáveis
  gravando o dano no registro como se fosse a saída do produtor. Em vez disso a
  tabela é reconstruída dos dois arquivos intactos ao lado dela —
  `ligand_candidates.csv` e `retrieval_report.json`, que a mesma execução
  escreveu e nada reescreveu — pela regra de seleção e pelo escritor do próprio
  produtor, e é aceita **somente** quando o seu sha256 é igual ao digest que as
  unidades danificadas registraram. Uma restauração é provada, não argumentada.
  As unidades que registraram os bytes *danificados* são a outra metade do mesmo
  defeito — um stage re-registra o manifesto a cada reuso, então foram os stages
  que carregaram o arquivo truncado —, e por isso as suas entradas passam para o
  digest restaurado no mesmo passo.

  E uma segunda regra que a medição impôs, como em #77: conferir o digest não
  basta. Dos três arquivos do workspace de referência, um tinha em disco duas
  linhas que a reconstrução não explica, uma delas a estrutura publicada naquela
  mesma pasta; o digest conferia de todo modo. Restaurar ali descartaria dados,
  então **um reparo que perderia linhas não é um reparo**: só um arquivo cujo
  conteúdo é subconjunto da reconstrução é restaurado. A simulação no workspace
  de referência: 38 das 57 unidades voltam a ser reusáveis com 76 entradas
  re-registradas, e 19 ficam relatadas para o dono decidir.

  **Aplicado no workspace de referência em 10/12/2026, com autorização e
  backup:** a simulação sobre o banco real reproduziu exatamente o digest da
  que havia sido revisada numa cópia, o que é a melhor garantia de que nada
  mudou no caminho. Dois arquivos foram restaurados (674 B com 34 linhas e
  78 B com 2 linhas) e 76 entradas de registro passaram para o digest
  restaurado. Medido por um censo independente, não pelo relatório da
  ferramenta: as unidades reusáveis passaram de 1.981 a **2.019**, e as
  divergentes de 57 a **19**. As 19 que ficam são o arquivo que perderia
  linhas, intacto e byte a byte igual ao backup, como a regra acima exige. A
  ação está em `lifecycle_actions` com o digest da simulação. Ver
  `docs/validation/artifact_repair_2026-12-09`.

- **Emenda de 10/12/2026 (#89): a entrega "read-only" passou a ser read-only.**
  O critério 4 da #85 pedia um teste provando que um consumidor **não consegue**
  alterar a pasta de artefatos de um resultado concluído, *ou* que a alteração é
  detectada e nomeada. A emenda acima entregou o segundo ramo: corrigiu um
  escritor e construiu a manutenção que nomeia o dano. Esta trata a classe.

  `Pipeline._materialize_inputs` entrega a entrada de um consumidor de três
  formas. `redocking` e `prepare_structures` recebem uma **cópia**, justamente
  porque a rotina legada filtra e apaga arquivos na pasta de entrada; estruturas
  são **materializadas** em `.input-cache`; e uma tabela única idêntica ao
  artefato do produtor é entregue **por referência** — o `base_input_path` do
  consumidor *é* a pasta de artefatos do produtor. O comentário ali dizia
  `A read-only handoff references the original artifact` e nada tornava isso
  verdade. É a entrega de `admet`, `fingerprints`, `similarity`, `graphs`,
  `retrieve_pubchem` e `expand_similar_compounds` sempre que um bloco lê um
  arquivo só, que é a forma comum de um pipeline linear.

  **Por que não é permissão de arquivo.** Medido, não suposto: o próprio
  caminho de publicação do produto — temporário na mesma pasta e `os.replace` —
  sobrescreve um artefato `0444` sem erro nenhum, e o arquivo ainda sai com o
  modo do temporário. `os.replace` precisa de permissão de escrita no
  *diretório* e não sabe nada do modo do arquivo que substitui; é por isso que o
  `pdb_codes.csv` da #85, que estava `0444`, foi reescrito de qualquer maneira.
  Tornar a *pasta* read-only recusaria a escrita e quebraria o pipeline, porque
  um consumidor legitimamente **cria** arquivos dentro da pasta de onde lê os
  complexos (`Prepared/`). A linha que importa é entre criar e sobrescrever, e
  essa distinção o sistema de arquivos não sabe fazer.

  **A regra.** `artifact_barrier` é armada somente enquanto uma operação
  científica executa, no processo do worker: numa pasta que a operação não é
  dona, um arquivo que já estava lá não pode ser sobrescrito nem removido;
  criar arquivo novo continua permitido; e dentro da saída da própria operação
  não há restrição. O dono **não é consumidor** e nunca é armado — a curadoria
  de ligantes (`result_files.set_pdb_ligands`) reescreve `pdb_codes.csv` de
  propósito e re-registra o manifesto na mesma transação, a manutenção acima
  restaura bytes contra uma prova, e a republicação de nomes roda no processo da
  interface.

  **Duas linhas, porque uma não basta.** A recusa vale no ponto de escrita do
  produto (`storage.py`, por onde o `kernel.fileHandling` publica e por onde
  passou a escrita da #85). Uma escrita que chega aos bytes por outra rota — um
  `open` cru, um motor externo, `shutil` — não pode ser recusada ali, então a
  barreira também faz um censo de `stat` das pastas que observa ao ser armada e
  o compara quando a operação retorna: o estágio falha nomeando o arquivo
  **antes** de o resultado ser gravado no catálogo, em vez de deixar uma
  divergência para uma auditoria futura encontrar. O limite declarado:
  `content_store.clone_or_copy` ficou sem a pergunta de propósito, porque
  editá-lo moveria a identidade de quatorze operações, e o censo cobre o caso.
