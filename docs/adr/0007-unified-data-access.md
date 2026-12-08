# ADR-007 — Interfaces unificadas de acesso a dados

- **Status:** Aceita
- **Data:** 2026-12-02
- **Fase:** PHASE-05 (#12)
- **Requisitos:** REQ-API-001, REQ-API-002, REQ-API-003, REQ-API-004, REQ-API-005, REQ-CAT-003, AC-05-01, AC-05-02, AC-05-03, AC-05-04, AC-05-05
- **Autores e revisores:** Michel

## Contexto

Os leitores de resultados estão corretos, e são endereçados fisicamente: uma
execução, uma etapa e um nome de arquivo. É isso que prende cada tela ao layout
do armazenamento.

| Leitor | O que serve | Política |
| --- | --- | --- |
| `CompoundTables` | Tabelas de compostos | Só tabelas de resumo e integradas; busca no código e no SMILES; curadoria auditada |
| `DockingResults` | Docking e consenso | Só a tabela de resumo de cada lote; disponibilidade de footprint por linha |
| `ResultTables` | Qualquer outro CSV publicado | Busca em todas as colunas; somente leitura |
| `ResultIndex` | Páginas de tabelas de 512 KiB ou mais | Ordinais, nulos por último, empates na ordem original, carimbo verificado |

O catálogo da PHASE-01 já responde *qual artefato é este*: por entidade, por
conteúdo, por produtor e pela linhagem. O `ArtifactManager` da PHASE-02 já
resolve uma ocorrência para conteúdo verificado por hash. Faltava a camada que
une as duas coisas: perguntar por uma ocorrência ou por uma entidade e receber
as linhas que o leitor serviria.

A avaliação da PHASE-00 deixou dois pontos para esta fase: resolver referências
na camada de acesso antes de mudar a gravação de `artifact_records` (F-02), e a
projeção de leitura de todas as execuções (F-14), presente em 23 de 52.

## Alternativas consideradas

| Alternativa | Vantagens | Desvantagens | Evidência |
| --- | --- | --- | --- |
| A — Um serviço de consulta que traduz endereço lógico para o leitor existente *(selecionada)* | Nenhum parsing duplicado; equivalência por construção, verificada em projetos reais; a autorização de cada leitor continua valendo | O serviço herda as limitações dos leitores, por exemplo a busca por substring | REQ-API-005 |
| B — Uma camada nova de leitura sobre o índice, sem os leitores | Uma única implementação | Duplicaria o parsing e as políticas de exposição; a equivalência passaria a ser uma promessa a testar, não uma propriedade | Issue: "wrap, do not duplicate" |
| C — Paginação keyset por valor da coluna de ordenação | Estável sob inserções no meio | O CSV muda por inteiro (acréscimo, curadoria); um keyset por valor esconderia a troca de versão em vez de reportá-la, e exigiria reimplementar o contrato ordinal | Contrato de `ResultIndex` |
| D — Cursor posicional fixado na versão do conteúdo *(selecionada)* | O contrato ordinal torna a ordem total, logo a posição é uma chave; uma mudança é reportada, nunca absorvida | Uma alteração entre páginas obriga a recomeçar | `StaleCursor` |

## Solução selecionada

`data_access.QueryService`, com três camadas.

### Repositório de artefatos

| Chamada | Resposta |
| --- | --- |
| `artifacts(entity=… \| content=… \| producer=…)` | Ocorrências do catálogo (REQ-CAT-003) |
| `content(occurrence)` | Caminho com o hash verificado contra o catálogo, do armazenamento por conteúdo ou da publicação (`ArtifactManager.resolve`) |
| `provenance(occurrence)`, `lineage(occurrence, direction)` | Operação produtora, entradas, software, linhagem a montante ou a jusante |
| `locate(occurrence)` | O endereço físico — **a única função que sabe que execução, etapa e arquivo existem** |

### Tabelas

| Chamada | O que acrescenta ao leitor |
| --- | --- |
| `table(occurrence, offset, limit, query, sort_by, ascending, columns, cursor)` | Endereço lógico, projeção de colunas e cursor; o resto é a página do leitor |
| `rows_by_id(occurrence, identifiers)` | Busca em lote, exata, na ordem pedida; recusa mais de 100 identificadores em vez de truncar |
| `remove_row(occurrence, index, expected_version)` | A curadoria auditada do leitor, endereçada logicamente |

O leitor é o que a interface usa para a etapa (`ui/stage_results.py`):
`DockingResults` para `docking_vina`, `docking_dock6` e `consensus`;
`CompoundTables` para as tabelas de compostos que ele autoriza; `ResultTables`
para qualquer outro CSV. A escolha fica em cache contra a revisão da execução.

**O cursor.** Com nulos por último e empates na ordem original, a ordem de uma
visão é total e fixada pela versão do conteúdo, pela busca e pela ordenação; a
posição nessa ordem é, portanto, uma chave. O cursor carrega a ocorrência, a
versão (SHA-256 do CSV), a busca, a ordenação e a posição. Uma página servida de
outra versão levanta `StaleCursor`: um acréscimo ou uma curadoria entre duas
páginas é **reportado**, e nenhuma linha é pulada nem repetida em silêncio.

### Consultas científicas

| Chamada | Fonte |
| --- | --- |
| `compounds(target=…, source=…)` | Tabelas de compostos das etapas de recuperação, pelo termo buscado e pela fonte (`chembl`, `pubchem`, `import`); devolve ocorrências para paginar |
| `docking_scores(compound, receptor=…, engine=…)` | Linhas das tabelas de docking que mencionam o composto |
| `consensus_rows(compound, receptor=…)` | Linhas das tabelas de consenso |
| `poses(compound, receptor=…)` | Linhas de docking com arquivo de conformação, com ordinal e versão, que é o que `DockingResults.pose` recebe |
| `entity_rows(compound, operations, where)` | O mecanismo comum: o catálogo diz quais tabelas mencionam o composto e o leitor de cada uma devolve as linhas |

Toda consulta por composto é **exata**: os leitores buscam por substring
(`CHEMBL1` também encontra `CHEMBL10`), então as páginas da busca são percorridas
até o fim e só as correspondências exatas ficam. Resultados limitados dizem se
estão completos.

Os pares e resultados de dinâmica molecular e os nós e comunidades do grafo têm
a interface definida aqui, mas a implementação fica para a PHASE-06: os únicos
consumidores são os painéis, cuja recuperação de dados é objeto da ADR-011, e
`MDResults.pairs` já é autorizado por etapa.

### Autorização

Toda chamada verifica participação e papel antes de tocar o catálogo; a leitura
da tabela verifica de novo, no leitor. A edição exige o papel de editor, checado
pelo leitor antes de qualquer leitura. Uma tabela somente leitura para a sua
etapa continua somente leitura.

### Projeções de leitura (F-14)

`result_catalog.backfill_projections` constrói a projeção das execuções que
nunca foram abertas desde que ela existe, com orçamento por chamada. É
idempotente, retomável, só lê o JSON autoritativo e deixa as execuções ativas
para o executor. Não roda na abertura do workspace: uma execução grande custa
segundos, e isso não pode bloquear a abertura.

**Emenda de 08/12/2026 (#76).** Retomar não bastava. Uma exceção em uma única
execução propagava e parava o backfill inteiro: quem chamou não recebia nada,
nem a lista do que já tinha sido construído, nem o identificador da execução que
falhou — e como o obstáculo é determinístico, repetir o comando voltava a parar
na mesma execução, então uma execução ilegível bloqueava todas as seguintes para
sempre. A execução que falha passa a entrar numa lista de recusadas, com o
motivo, e o backfill termina as demais, como o `rebuild_catalog` já faz com
`unreadable_runs`. O retorno traz as duas listas. Um erro do banco **não** é
capturado: engoli-lo por execução relataria um backfill que nada fez como um
backfill que achou tudo ilegível.

## Justificativa

A equivalência com os leitores (REQ-API-005) é a exigência mais forte da fase,
e a única forma de garanti-la sem promessa é não reimplementar a leitura. O
serviço traduz endereços e delega. Na validação, ele devolveu, página a página,
o mesmo que o leitor nos quatro projetos de referência, e o leitor devolveu o
mesmo que o arquivo-fonte.

A independência do layout (REQ-API-002) vem de concentrar o endereço físico em
`locate`. Mover o conteúdo e atualizar o catálogo não muda a resposta de nenhuma
pergunta; a validação em projetos reais faz exatamente isso, porque reproduz
cada execução sob outra raiz.

## Compromissos

- O serviço herda a busca por substring dos leitores. A consulta exata é feita
  percorrendo as páginas da busca; custa mais em códigos muito comuns, e o
  resultado limitado diz quando está incompleto.
- Um cursor não sobrevive a uma alteração da tabela. É deliberado: a
  alternativa é servir páginas de versões diferentes sem avisar.
- O custo medido do serviço sobre o leitor é de cerca de 2 ms por página (uma
  consulta indexada ao catálogo, mais a escolha do leitor), em qualquer tamanho
  de execução. Isso depende de a revisão da execução vir do índice
  `runs_metadata`: lida da linha de `runs`, ela percorre o JSON da execução e
  custava cerca de 100 ms numa execução de 733 MB.
- MD e grafo ficam para a PHASE-06, documentados acima.

## Implicações científicas

Nenhuma. Os valores, a ordem e os totais são os do leitor, que lê o CSV
autoritativo; a validação compara também com o arquivo-fonte e com o seu
SHA-256.

## Implicações de migração

Nenhuma gravação muda. As projeções de leitura são derivadas e descartáveis; o
preenchimento só as cria onde faltam. A mudança da gravação de
`artifact_records` (F-02) pode agora ser feita numa fase seguinte, porque a
leitura por ocorrência já não depende das cópias.

## Requisitos de validação

- `tests/test_data_access.py`: equivalência com cada leitor, cursor e acréscimo
  concorrente, leitura seletiva medida, mudança de layout, autorização
  (não membro, leitor tentando editar, acesso revogado), consultas científicas
  e preenchimento de projeções.
- `scripts/benchmark_data_access.py`: equivalência dourada e `R_query` nos
  projetos de referência, com os planos de consulta do catálogo real
  ([relatório](../validation/phase_05_data_access_2026-12-02/README.md)).
- A suíte completa passa sem falha nova.

## Desvios da especificação de referência

- A issue pede paginação keyset. O cursor é posicional dentro de uma versão;
  pelo contrato ordinal, a posição é a chave, e a versão no cursor dá a
  estabilidade que o keyset daria, com a vantagem de reportar a mudança.
- MD e grafo: interface definida, implementação na PHASE-06, pelo motivo acima.
- A integração da tela de resultados ao serviço também é da PHASE-06; nesta
  fase os leitores continuam sendo chamados diretamente pela interface.
