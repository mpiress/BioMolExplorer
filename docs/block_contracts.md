# Declarar um bloco novo: contratos, assinaturas e validadores

Este guia é para quem vai acrescentar uma operação científica ao pipeline. Ele
percorre os pontos em que um bloco se declara — portas, tipos de artefato,
contrato de conteúdo, assinatura de cache e registro da decisão de reuso — e diz
o que cada um garante. Os nomes citados são do código: cada seção aponta o
arquivo onde a declaração vive.

As decisões por trás deste modelo estão nas
[ADRs](architecture_decisions.md), em especial a
[ADR-001](adr/0001-artifact-identity-model.md) (identidade),
a [ADR-004](adr/0004-cache-signature-model.md) (assinatura de cache) e
a [ADR-005](adr/0005-dependency-invalidation.md) (invalidação).

## O caminho completo, em uma tabela

| Passo | Arquivo | O que a declaração garante |
| --- | --- | --- |
| 1. A operação existe | `biomolexplorer/operations.py` | O módulo e a função que executam, com parâmetros obrigatórios, opcionais e enumerações |
| 2. As portas de entrada e de saída | `biomolexplorer/artifact_contracts.py` | O que o bloco aceita e publica, por tipo científico; o canvas só oferece conexões compatíveis |
| 3. A cardinalidade e a obrigatoriedade | `INPUT_RULES`, `OUTPUT_CARDINALITY` | Uma entrada exigida não deixa executar sem ela; uma porta `one_or_many` aceita lote e individual |
| 4. O papel de cada arquivo publicado | `ROLE_PORTS` | Cada saída vai para a porta correta sem adivinhar pelo nome do arquivo |
| 5. O contrato de conteúdo | `CONTENT_CONTRACTS` + `biomolexplorer/artifact_validation.py` | Conteúdo inválido não é publicado nem devolvido como acerto de cache |
| 6. A assinatura da unidade | `biomolexplorer/cache_signature.py` | Duas execuções equivalentes têm a mesma chave, e uma diferença é nomeada por componente |
| 7. O registro da decisão | `biomolexplorer/checkpoint_ledger.py` | Toda unidade reaproveitada ou recalculada deixa um registro com o motivo |
| 8. A identidade do processamento | `biomolexplorer/stage_cache.py` e `resources/processing_compatibility.json` | Mudar o código invalida o que depende dele; um alias auditado preserva o que não mudou de método |

## 1. Registrar a operação

`OPERATIONS` associa o nome da operação a uma `OperationSpec`: o módulo, a
função, os parâmetros obrigatórios, os opcionais e as enumerações aceitas.

```python
'pose_validation': OperationSpec('wrappers.pose_validation', 'validate_poses',
    ('base_input_path', 'target'),
    ('base_selected_mols', 'pose_inputs', 'strict_filter', 'vdw_clash_scale', ...)),
```

Parâmetros com regras próprias ganham um validador dedicado em
`validate_parameters`, no mesmo arquivo — é onde `pose_validation` confere as
suas tolerâncias antes de qualquer execução começar.

A partir daí a CLI, o serviço de tarefas e o editor enxergam a operação. Nada
mais é necessário para executá-la, e é exatamente por isso que os passos
seguintes existem: sem eles o bloco executa, mas não participa do reuso nem da
proveniência.

## 2. Declarar as portas

`OUTPUT_PORTS` e `INPUT_PORTS` nomeiam as portas e os **tipos científicos** de
cada uma. O tipo é o que o consumidor entende, não o sufixo do arquivo: um
`.mol2` pode ser `prepared_structures`, `molecular_poses` ou `compounds`, e a
diferença decide quem pode consumi-lo.

```python
OUTPUT_PORTS['docking_vina'] = {'docking_results': ('vina','molecular_poses'),
                                'compounds': ('compounds',), 'receptors': ('receptor_pdb',)}
INPUT_PORTS['docking_vina']  = {'base_input_path': ('structures','prepared_structures'),
                                'base_selected_mols': ('compounds','vina','dock6')}
```

Se o bloco produz um artefato de um tipo que ainda não existe, acrescente-o a
`TYPES` com a entidade científica que ele representa (`entity_kind`), os
metadados obrigatórios e as colunas esperadas. O `entity_kind` é o que liga o
artefato à entidade no catálogo — é por ele que uma busca por um composto
encontra todas as suas poses.

`INTERNAL_PORTS` existe para o caso em que uma saída é publicada, baixável e
listada, mas **não** deve ser conectada no canvas: é o que o redocking faz com a
pose de controle do próprio protocolo.

## 3. Cardinalidade e obrigatoriedade

`INPUT_RULES` declara, por porta, a cardinalidade e se a entrada é obrigatória.
A obrigatoriedade pode ser condicional, expressa como `campo=valor`:

```python
'retrieve_pubchem': {'base_input_path': ('one_or_many','reference_source=compounds')},
```

Essa entrada só é exigida quando o usuário escolhe `reference_source=compounds`.
A validação acontece antes de executar, com a mensagem apontando a porta.

## 4. O papel de cada saída

Um worker que grava `morgan_<entrada>.csv` e `maccs_<entrada>.csv` publica dois
arquivos na mesma operação. `ROLE_PORTS` diz a que porta cada papel pertence, e
é essa tabela — não o nome do arquivo — que decide o destino. Declare o papel
junto com a saída; a inferência pelo nome existe apenas para resultados legados
e é a última tentativa, nunca a primeira.

## 5. O contrato de conteúdo

`CONTENT_CONTRACTS` nomeia, para cada tipo, o validador implementado em
`artifact_validation`: `table`, `structure`, `prepared`, `pose`,
`download_list` ou `present`. O contrato roda **duas vezes**: na publicação,
para que conteúdo inválido não entre no armazenamento, e antes do reuso, para
que não saia dele como acerto de cache.

Cada contrato é tão profundo quanto o seu tipo justifica. Uma tabela de escores
é conferida pelas colunas declaradas, não linha a linha: ler quinze mil linhas
para publicar custaria mais do que protege. Uma entrada preparada de motor é
conferida pelos validadores que já existem para ela, porque o Vina nativo
aborta o processo diante de um PDBQT malformado em vez de levantar erro.

Um tipo novo precisa de uma função em `artifact_validation` e de uma entrada em
`CONTRACTS`. Ela levanta `InvalidContent` com a mensagem que o usuário vai ler.

## 6. A assinatura da unidade

Uma **unidade** é o menor cálculo que vale reaproveitar: um par
receptor–ligante, um ligante preparado, uma resposta de serviço. A assinatura
dela é construída por componente:

```python
from biomolexplorer.cache_signature import components, signature, difference

request = components(operation='pose_validation', operation_version=2,
                     parameters={'tolerance': 0.25}, inputs={'pose_sha256': digest},
                     tools={'rdkit': version}, implementation=implementation_digest(),
                     schema_version=1)
key = signature(request)
```

Os sete componentes são `operation`, `operation_version`, `parameters`,
`inputs`, `tools`, `implementation` e `schema_version`. A separação não é
estética: ela é o que permite dizer **o que** mudou. `difference(disponível,
pedido)` devolve uma lista de `{component, field, available, requested}`, e é
dessa lista que sai a frase que o usuário lê — "o modelo de cargas difere:
publicado `gas`, solicitado `am1bcc`" — em vez de "a chave mudou".

Três regras aprendidas nas fases anteriores:

- **Entradas entram por conteúdo, não por caminho.** Um digest de arquivo
  sobrevive a uma cópia, a uma mudança de pasta e a uma migração de projeto; um
  caminho absoluto não.
- **O código que lê a resposta não é parte da resposta.** Numa unidade cujo
  produto vem de um serviço externo, `tools` nomeia o serviço e `implementation`
  fica vazio — porque é o que a chave já significava.
- **Chaves existentes são mapeadas, não reescritas.** Reescrever invalidaria
  resultados científicos já calculados. Quando a chave antiga não carrega um
  componente, ele fica implícito, e a ADR-004 registra a diferença intencional.

`CalculationCache` é a implementação pronta dessa mecânica para quem grava
arquivos: `restore(key, targets)` tenta o reuso, `remember(key, files)`
publica, `explain(key, components, subject)` diz por que não houve acerto. Um
cache cujo módulo não pode ser editado — porque o seu digest entra cru na chave
— usa `describe(key, components, subject)` antes do `restore`, e o wrapper
registra a decisão no lugar dele.

## 7. Registrar a decisão

O registro é um arquivo JSONL nomeado por `BIOMOL_CHECKPOINT_LEDGER`:

```python
from biomolexplorer.checkpoint_ledger import record
record('pose_validation', key, 'recomputed', reason='signature_changed',
       seconds=elapsed, difference=difference(available, request), subject=code)
```

O desfecho é `reused` ou `recomputed`; o motivo é `reused`, `no_candidate`,
`signature_changed`, `content_changed` ou `reuse_disabled`.
`checkpoint_ledger.summarize` lê o arquivo e devolve, por módulo, as unidades,
os acertos, os segundos gastos, os segundos evitados e a contagem por motivo;
`reuse_decisions.checkpoints` transforma esse resumo em `CHR` e `ACR` por módulo
e no total. As métricas do Apêndice A.5 saem daí, não de uma estimativa.

Duas obrigações que o modelo impõe e que é fácil deixar passar:

- **Uma unidade, um registro.** Se o wrapper registra, o cache não registra de
  novo (`cache.ledger = False`). Dois registros da mesma unidade estragam o
  `CHR`.
- **O tempo gasto é medido, não estimado.** Sem `seconds` na unidade executada,
  o `ACR` não é calculável, e o resumo informa `unknown_units` em vez de
  inventar um número.

`SubjectIndex` guarda os componentes **por assunto** (`<raiz>/.subjects/…`) para
que a próxima execução possa comparar pedido a pedido. Escolha o assunto com
cuidado: ele é a pergunta, não o objeto. Duas perguntas distintas sobre a mesma
molécula são dois assuntos; se compartilharem um, cada uma apaga a memória da
outra e o motivo registrado passa a ser `signature_changed` quando deveria ser
`no_candidate`. O índice é derivado e descartável: apagá-lo custa uma
explicação, nunca um recálculo.

## 8. A identidade do processamento

`stage_cache.implementation_digest()` resume os arquivos que implementam o
processamento; `operation_digest(op)` resume o fecho de importação da operação.
Mudar qualquer um deles invalida o que depende dele — que é o comportamento
correto quando o método mudou, e um recálculo desnecessário quando não mudou.

Quando a mudança **não** altera o método — um registro acrescentado, um
comentário, uma função auxiliar — acrescente uma entrada auditada a
`resources/processing_compatibility.json`, mapeando o digest novo ao anterior, e
atualize a trava `tests/test_processing_identity.py`. A entrada auditada
carrega o motivo e o escopo de cada identidade movida; é ela que separa "o
método é o mesmo" de "ninguém conferiu".

Duas regras do mapa, que a #42 descobriu violadas e que os testes agora exigem.
`compatible_processing_digest` resolve **exatamente um salto**: se o destino que
você escolher já for chave de outro alias, todo resultado que gravou o seu
digest para um salto antes do canônico, e é recalculado — aponte para o canônico,
não para o elo anterior. E um resultado grava o literal da identidade de quem o
produziu: é `audited_identity` que reconcilia esse literal com o instalado, e é
por isso que a entrada auditada precisa existir para cada valor histórico que se
queira reusar, não só para o mais recente.

Uma terceira regra, da #78: um digest pode ser a identidade de **várias
operações ao mesmo tempo**, porque os fechamentos de import delas são os mesmos
arquivos — em 07/11/2026 um único valor era o que `retrieve_structures`,
`retrieve_compounds`, `retrieve_zinc` e `expand_similar_compounds` calculavam.
Um valor assim não pode ser aliasado no mapa plano, que teria de nomear quatro
canônicos. Para esses existe `operation_aliases`, indexado por operação e depois
por digest, consultado antes do mapa plano: a entrada diz de qual operação o
audit está falando, e não vale para nenhuma outra. O mapa plano continua
significando o que sempre significou — este valor, para qualquer operação que o
tenha calculado — e não é reescrito, porque a ordem dele é a história do
arquivo.

Há arquivos cujo digest entra **cru** na chave de um checkpoint, sem alias
possível: a lista está em `RAW_KEYED`, em `tests/test_processing_identity.py`.
Editá-los invalida resultados já calculados. Se o bloco novo precisa de algo
deles, acrescente o comportamento em outro módulo.

### A largura do fecho

O caminhamento do fecho é sintático: `ast` sobre o arquivo inteiro, não sobre o
ramo que executa. Um `import` escrito dentro de um `if` entra no fecho mesmo
quando a condição nunca é verdadeira para aquela operação. Como
`input_validation` está semeado no fecho de **toda** operação, um import
assim, escrito ali, espalha um motor por dezoito identidades.

Foi o que aconteceu com o GNINA (#149) e, depois, com todas as outras espécies
(#154). `validate_file` é um despachante: um ramo por espécie de artefato, cada
ramo importando localmente o leitor daquela espécie — `md_inputs` para o
receptor, `zinc_retrieval` para a lista de downloads, `visualizations` para a
imagem, `structure_selection` para o `.cif`, `gnina_engine` para a pose. Sem
regra nenhuma, toda identidade carrega o leitor de toda espécie: um comentário
no leitor do ZINC movia a identidade do `admet`, que só pode receber uma tabela
de compostos. Medidos antes da regra, 23 arquivos moviam 16 ou mais das 18
identidades.

Quem decide é o contrato, não o nome de uma operação. `INPUT_PORTS`, em
`artifact_contracts.py`, declara o que cada operação aceita, `output_kind` o que
ela produz, e `kind_readers`, em `stage_cache.py`, transforma um conjunto de
espécies na lista de quem pode ler uma. Dois mapas dizem o que serve a que
espécie:

- `KIND_MODULES` é por módulo: arquivos que existem só para servir as suas
  espécies, e que por isso ficam fora do fecho de quem não as recebe, seja qual
  for a porta que leve até eles. É o caso da família `md_*` e do `gnina_engine`.
- `DISPATCH_READERS` é por porta: arquivos que servem também a outros fins, e
  dos quais só o ramo do despachante é fechado. Fechá-los por módulo esconderia
  uma dependência verdadeira em outra porta, que é a falha que serve resultado
  velho como novo. `visualizations`, por exemplo, continua movendo a identidade
  de tudo que desenha: o `admet` o importa pelo próprio wrapper.

Um import novo no despachante, declarado em nenhum dos mapas, fica no fecho de
todo mundo. O padrão erra para o lado de invalidar demais, e
`tests/test_stage_cache.py` (`DispatcherClosureTests`) falha até alguém declarar
de propósito a espécie que ele serve — ou, em `UNGATED`, por que ele não pode ser
fechado.

Três coisas a respeitar ao mexer nisso. A primeira é que fechar uma porta só é
sólido quando o ramo não pode executar: `md_inputs.validate_structure` devolve
`structures` ao despachante, mas recusa o que não for `.pdb` antes disso, e
`read_selected` só é importado para `.cif`/`.mmcif`. Confira a cadeia no
chamador, não o nome. A segunda é que há ramo alcançável por fora das portas da
operação: `validate_bundle` manda qualquer imagem dentro de um pacote de
qualquer espécie para o ramo da visualização, e é por isso que `visualizations`
está em `UNGATED`, declarado e aberto, com o motivo escrito. A terceira é que o
caso de fronteira se decide lendo o código: o `consensus` parecia só atravessar o
motor do GNINA pela validação de entrada, e não é o caso — com uma pasta de poses
sem tabela ao lado, `consensus_io.read_scores` cai em
`docking_data.read_results(pasta,'gnina')`, e o número que entra no ranqueamento
sai de `pose_metrics`. Na dúvida, mantenha a operação na lista: invalidar demais
custa um recálculo, e servir resultado velho como novo custa a confiança no
resultado.

A regra conserta também a direção contrária, que é a pior. Enquanto a exclusão
da família `md_*` esteve presa ao nome `dynamics_dock6`, ela cobria menos do que
o código executa: `gnina_rescoring` e `pose_validation` aceitam `receptor_pdb` e
`molecular_poses`, as duas espécies caem no ramo que chama
`md_inputs.validate_structure`, e endurecer aquela validação não invalidava um
rescoring feito sob a regra frouxa. Uma exclusão dirigida pela espécie cobre as
duas direções de uma vez.

## O que testar

| Verificação | Onde ela mora hoje |
| --- | --- |
| A assinatura cobre os componentes e é determinística | `tests/test_module_signatures.py` |
| Uma diferença nomeia o campo que divergiu | o mesmo arquivo, um teste por dimensão |
| A unidade é registrada uma vez, com o motivo | o mesmo arquivo, um teste por cache |
| As identidades do processamento não se movem sem auditoria | `tests/test_processing_identity.py` |
| O leitor de uma espécie só move as identidades que o contrato deixa lê-la | `tests/test_stage_cache.py` (`DispatcherClosureTests`) |
| Endurecer uma validação move a identidade de quem a executa | o mesmo arquivo, a direção que serve resultado velho como novo |
| O contrato de conteúdo recusa um arquivo inválido | `tests/test_content_store.py` (`ValidationContractTests`) |
| As portas aceitam e recusam o que declaram | `tests/test_strict_pipeline_ports.py`, `tests/test_semantic_artifacts.py` |

Um bloco cuja unidade não registra decisão continua funcionando e continua
reaproveitando. O que ele não faz é explicar: ele não aparece no `CHR` nem no
`ACR`, e uma recusa dele é indistinguível de uma ausência. É esse o custo de
pular o passo 7, e vale dizê-lo antes de alguém descobrir medindo.
