# O despachante de validação e a identidade das operações (#154)

21 e 22 de dezembro de 2026. Mede o imposto que o despachante de validação
cobrava da identidade de cache de toda operação, implementa a regra dirigida
pelo contrato que o substitui, e confere as duas direções: o que deixou de se
mover e o que passou a se mover.

A #149 tinha fechado um dos seis ramos do despachante, à mão, para o GNINA. A
§7 daquele relatório disse o que ficava de fora: "o imposto continua existindo
para os outros motores". Este relatório mede quanto era, e troca a lista escrita
à mão por uma regra.

## 1. O que o despachante é

`validate_file(path,kind,operation=None,validate_rows=True)`, em
`src/biomolexplorer/input_validation.py`, tem um ramo por espécie de artefato, e
cada ramo importa localmente o leitor daquela espécie:

| linha | import | espécie que o ramo serve |
|---|---|---|
| 67 | `from .md_inputs import validate_structure` | `receptor_pdb`, `molecular_poses` |
| 71 | `from .md_cache import SUFFIXES` | `dynamics` |
| 75 | `from .zinc_retrieval import read_download_list` | `zinc_urls` |
| 80 | `from .visualizations import load_view` | `visualization` |
| 159 | `from .structure_selection import read_selected` | `structures`, e só `.cif`/`.mmcif` |
| 179 | `from .gnina_engine import pose_metrics` | `gnina_docking` |

`operation_digest` semeia `biomolexplorer.input_validation` no pendente de toda
operação (`stage_cache.py:176`) e caminha o fecho com `ast` sobre o arquivo
inteiro, não sobre o ramo que executa. O resultado é que a identidade de cada
operação era feita também do leitor de toda espécie que ela nunca pode receber.

A cadeia, medida com `chain.py` antes da regra:

```
admet -> biomolexplorer.zinc_retrieval
  biomolexplorer.input_validation  [semente]
    biomolexplorer.zinc_retrieval:75
```

## 2. O imposto, medido arquivo por arquivo

`sweep.py` acrescenta um comentário a um arquivo de cada vez e conta quantas das
dezoito identidades se movem. Dos 267 `.py` do pacote, 91 estão no fecho de pelo
menos uma operação. No master (`sweep_before.txt`):

| identidades que se movem | arquivos |
|---|---|
| **18 de 18** | `input_validation.py`, `molecular_parsing.py`, `molecule_quality.py` |
| **16 de 18** | `cache_signature.py`, `calculation_cache.py`, `checkpoint_ledger.py`, `chimera_minimization.py`, `chimera_mol2.py`, `complex_classification.py`, `content_store.py`, `dock6_validation.py`, `docking_data.py`, `docking_preparation.py`, `ligand_cache.py`, `molecular_adapters.py`, `molecular_core.py`, `preparation_failures.py`, `preparation_tools.py`, `processes.py`, `redocking_config.py`, `structure_selection.py`, `visualizations.py`, `zinc_retrieval.py` |
| 13 | `compound_properties.py` |

São 23 arquivos movendo 16 ou mais. Três merecem: `molecular_parsing.py` e
`molecule_quality.py` são ciência de todo mundo, e `input_validation.py` é o
próprio despachante. Os outros vinte não — `zinc_retrieval.py` movia a identidade
do `admet`, que só pode receber uma tabela de compostos.

Depois da regra (`sweep_after.txt`), com os 91 arquivos ainda no fecho de alguém:

| arquivo | antes | depois |
|---|---|---|
| `zinc_retrieval.py` | 16 | **4** |
| `chimera_minimization.py`, `chimera_mol2.py`, `complex_classification.py`, `dock6_validation.py`, `docking_data.py`, `docking_preparation.py`, `ligand_cache.py`, `molecular_adapters.py`, `molecular_core.py`, `preparation_failures.py`, `preparation_tools.py`, `processes.py`, `redocking_config.py`, `structure_selection.py` | 16 | 13 |
| `calculation_cache.py`, `content_store.py` | 16 | 14 |
| `cache_signature.py`, `checkpoint_ledger.py`, `visualizations.py` | 16 | 16 |
| `md_inputs.py`, `molecular_roles.py`, `docking_inputs.py`, `selection_views.py` | 1 | **3** |

Arquivos que movem 16 ou mais identidades: **de 23 para 6**. Somadas todas as
dependências dos dezoito fechos, 646 antes e 596 depois, 8% a menos.

Os quatro que **subiram** são a §5: `md_inputs.py` passou a pertencer ao fecho de
`gnina_rescoring` e `pose_validation`, e levou junto o que ele importa
(`molecular_roles`, `docking_inputs`, `selection_views`). Essa é a direção que
invalidava de menos.

Contado por operação — `count.py`, que registra os arquivos que `operation_digest`
realmente lê, e não uma simulação da regra:

| operação | antes | depois |
|---|---|---|
| `graphs` | 26 | **9** |
| `retrieve_pubchem` | 27 | **10** |
| `admet` | 31 | **16** |
| `pose_validation` | 29 | **32** |
| `gnina_rescoring` | 30 | **33** |
| `consensus`, `docking_gnina`, `docking_vina`, `docking_dock6`, `prepare_structures`, `redocking`, `dynamics_dock6` | 52 a 59 | um a menos |
| `retrieve_compounds`, `retrieve_structures`, `retrieve_zinc`, `expand_similar_compounds` | 27 | 27 |
| `fingerprints`, `similarity` | 5 e 4 | iguais (caminho focado) |

As três operações que mais ganham são as que não tocam estrutura nem pose. As
duas que **sobem** são as da §5. A família de docking perde um arquivo só, e a
§8 explica por quê.

## 3. A regra

Três declarações em `stage_cache.py`, e quem lê cada espécie sai do contrato,
não de uma lista de nomes.

`kind_readers(kinds)` devolve as operações que o contrato deixa receber ou
produzir uma daquelas espécies, lendo `INPUT_PORTS` (`artifact_contracts.py`) e
`output_kind` (`input_validation.py`). Para `{'gnina','gnina_docking'}` ela
devolve exatamente os quatro nomes que a #149 tinha escrito à mão —
`consensus`, `docking_gnina`, `gnina_rescoring`, `pose_validation` —, e é por
isso que `GNINA_READERS` deixou de existir.

`KIND_MODULES` é por módulo: arquivos que existem só para servir as suas
espécies ficam fora do fecho de quem não as recebe, seja qual for a porta. Vale
para a família `md_*` e para o `gnina_engine`, que tem uma segunda porta em
`docking_data.score` — fechá-lo só na porta do despachante teria desfeito a
#149.

`DISPATCH_READERS` é por porta: arquivos que servem também a outros fins, dos
quais só o ramo do despachante é fechado. São `structure_selection` e
`zinc_retrieval`. Fechá-los por módulo esconderia uma dependência verdadeira em
outra porta.

`UNGATED` é a declaração de quem não pode ser fechado, com o motivo escrito.
Tem um nome só, `visualizations`, e a razão está na §4.

Um import novo no despachante, declarado em nenhum dos três, fica no fecho de
todo mundo: o padrão erra para o lado de invalidar demais.

## 4. Onde a regra quase ficou errada

Fechar uma porta só é sólido quando o ramo não pode executar. Três caminhos
alcançam um ramo por fora das portas declaradas da operação, e cada um foi
conferido no chamador:

- **`validate_bundle:195`** manda qualquer `.png`, `.jpg`, `.jpeg` ou
  `*.biomol-view.json` que esteja dentro de um pacote **de qualquer espécie**
  para `validate_file(path,'visualization')`. Nenhuma porta declara
  `visualization` — `kind_readers({'visualization'})` é vazio —, então fechar
  esse ramo o tiraria do fecho de todas as dezoito, enquanto qualquer uma delas
  pode executar `load_view`. É por isso que `visualizations` está em `UNGATED`,
  e não em `DISPATCH_READERS`. Ele continua movendo a identidade de quem
  desenha: o `admet` o importa em `wrappers/admet.py:26`, o `graphs` em
  `caad/complex_network.py:26`, o `docking_vina` em
  `docking_preparation.py:312`.
- **`md_inputs.validate_structure:33`** devolve `structures` ao despachante.
  Isso alcançaria `read_selected`, mas a função recusa o que não for `.pdb`
  duas linhas antes, e o import de `read_selected` está dentro do sub-ramo de
  `.cif`/`.mmcif`. Inalcançável.
- **`molecule_quality.sanitize_csv:127`** deduz a espécie das colunas da
  própria tabela (`kind or table_kind(source)`), e não das portas da operação.
  As espécies que ele pode deduzir são todas de CSV, e nenhum ramo de CSV
  importa nada. Sem efeito.

O primeiro desses três é a diferença entre esta versão e a primeira que escrevi:
`visualizations` estava em `DISPATCH_READERS`, o que teria tirado `load_view` de
dezoito fechos sem que ele estivesse fora do alcance de nenhum.

## 5. A direção contrária, que era a pior

A exclusão da família `md_*` estava presa ao nome da operação
(`stage_cache.py:184` e `:197` no master):

```python
if operation!='dynamics_dock6' and module in {'biomolexplorer.md_inputs', ...}:continue
```

Só que `gnina_rescoring` e `pose_validation` aceitam `receptor_pdb` e
`molecular_poses` nas suas portas, e as duas espécies caem no ramo da linha 67,
que chama `md_inputs.validate_structure`. Medido no master:

```
md_inputs.py  -> ['dynamics_dock6']
md_engine.py  -> ['dynamics_dock6']
```

As duas operações executavam aquela validação e a identidade delas não cobria o
arquivo. Endurecer a validação do receptor — passar a recusar um PDB que hoje
passa — não invalidava nenhum rescoring nem nenhuma validação de pose feita sob
a regra frouxa. Isso é servir resultado velho como novo, que é a falha que o
projeto trata como a pior, e é o lado do problema que a issue não tinha visto
antes de medir.

Depois da regra, `md_inputs.py` move `dynamics_dock6`, `gnina_rescoring` e
`pose_validation`, que é o que o contrato diz. O teste
`test_hardening_the_structure_validation_moves_what_runs_it` é a cerca desse
lado.

## 6. As identidades que se moveram

Dezesseis, medidas com `dump.py` em duas árvores (`identities_before.json` do
master, `identities_after.json` desta branch). Inalteradas: `fingerprints`,
`similarity` e `implementation` — as duas primeiras porque usam o caminho
focado, que não caminha o fecho.

| valor anterior | valor novo | operações |
|---|---|---|
| `c94d6a17` | `e79b0e98` | `docking_dock6`, `docking_vina` |
| `9c4c85a5` | `2d1a7891` | `prepare_structures`, `redocking` |
| `06bf4a68` | `b45cfbf6` | `expand_similar_compounds`, `retrieve_compounds` |
| `06bf4a68` | `1a7b088e` | `retrieve_structures` |
| `06bf4a68` | `cb0da76c` | `retrieve_zinc` |
| `4a3e9f5a` | `9c7f5dda` | `admet` |
| `cd52aab1` | `c9f7ed06` | `consensus` |
| `8c993ead` | `3850e82d` | `docking_gnina` |
| `46ae7b28` | `18fb510e` | `dynamics_dock6` |
| `f661486d` | `831f6c79` | `gnina_rescoring` |
| `bf811277` | `aaae108e` | `graphs` |
| `5ae3d875` | `416da135` | `pose_validation` |
| `f1097e03` | `1d064ab6` | `retrieve_pubchem` |

### O caso difícil: um valor que se parte em três

`06bf4a68` era a identidade de quatro operações ao mesmo tempo, porque os fechos
delas eram os mesmos arquivos. Com a regra, `zinc_retrieval` saiu do fecho de
quem não recebe `zinc_urls` e `structure_selection` saiu do fecho de quem não
recebe `structures`, e as quatro passaram a computar três valores diferentes.

Um valor indexado só pelo digest não pode dizer qual das quatro — é o problema
que criou a seção `operation_aliases` na #78. Então as **17 chaves planas** que
chegavam em `06bf4a68`, e ele próprio, saíram do mapa plano para a seção
qualificada de cada operação que as teve. Sete delas têm dono registrado nas
auditorias anteriores (as quatro operações, nas sete); as dez restantes não têm
registro, e foram atribuídas às mesmas quatro, que são as únicas cuja identidade
instalada era aquele valor. Antes de tirá-las do mapa plano, `audit.py` conferiu
que nenhum par auditado sem operação as alcança — se houvesse, removê-las
quebraria a resolução daquele par.

O que `audit.py` fez, ao todo:

| | |
|---|---|
| identidades movidas | 16 |
| saltos novos no mapa plano | 10 |
| valores reapontados no mapa plano | 164 |
| valores reapontados na seção qualificada | 33 |
| entradas migradas do plano para o qualificado | 72 (18 chaves × 4 operações) |
| seções qualificadas novas | `expand_similar_compounds`, `retrieve_compounds`, `retrieve_zinc` |

O arquivo foi reescrito com `json.dumps(document,indent=2,ensure_ascii=False)` e
quebra de linha final, que é o único formato que o reproduz byte a byte; o
script verifica isso antes de mexer. O instantâneo
`tests/fixtures/processing_identity.json` é `indent=1` **sem** quebra final, e
saiu com 16 linhas trocadas, uma por identidade.

## 7. A cerca

`tests/test_stage_cache.py::DispatcherClosureTests`, seis testes:

| teste | o que prende |
|---|---|
| `test_every_declaration_resolves_to_what_the_contract_says` | cada entrada dos mapas, contra `INPUT_PORTS` e `output_kind` recalculados |
| `test_every_local_import_of_the_dispatcher_declares_the_kind_it_serves` | um ramo novo sem declaração falha aqui, e um `md_*.py` novo também |
| `test_an_edit_does_not_move_an_operation_that_cannot_be_given_the_kind` | oito pares arquivo×operação, por digest real |
| `test_an_edit_still_moves_every_operation_the_contract_admits` | todo leitor declarado continua se movendo |
| `test_hardening_the_structure_validation_moves_what_runs_it` | a direção da §5 |
| `test_the_consensus_reads_a_bare_gnina_pose_folder_through_the_engine` | a decisão de fronteira da #149, executando o caminho |

Com a regra revertida à mão, cada parte falha por conta própria:

| mutação | resultado |
|---|---|
| fecho por módulo desligado (`if False:continue`) | 6 falhas |
| fecho por porta desligado (`served=None`) | 4 falhas, todas de `zinc_retrieval` e `structure_selection` |
| declaração de `zinc_retrieval` removida | 5 falhas e 1 erro, incluindo o teste da declaração |

## 8. O que esta fração não resolve

A família de docking continua pagando 16 identidades por arquivo editado.
`docking_data.py`, `complex_classification.py`, `chimera_mol2.py` e os outros
entram no fecho dela pelos próprios wrappers, não pela porta do despachante, e
para eles o imposto é acoplamento verdadeiro: a operação de fato executa aquele
código. Baixar isso exigiria granularidade por função dentro do arquivo, que é
outro problema, bem maior, e esta issue não o propõe.

`retrieve_compounds`, `retrieve_structures` e `retrieve_zinc` também não ganham
quase nada em número de arquivos: as três importam por conta própria boa parte
do que o despachante trazia. O que elas ganham é outra coisa — deixaram de
compartilhar uma identidade só, o que torna o mapa de compatibilidade capaz de
falar de cada uma separadamente.

## 9. Como refazer

Da raiz do repositório, com o ambiente do projeto no `PATH`:

```bash
# o imposto, arquivo por arquivo (cerca de 12 minutos: 267 arquivos x 18 digests)
python -I docs/validation/dispatcher_closure_2026-12-22/sweep.py "$PWD/src"

# por onde um módulo entra no fecho de uma operação
python -I docs/validation/dispatcher_closure_2026-12-22/chain.py "$PWD/src" \
    biomolexplorer.zinc_retrieval admet retrieve_zinc

# as dezoito identidades mais a da implementação
python -I docs/validation/dispatcher_closure_2026-12-22/dump.py "$PWD/src"

# a auditoria (reescreve o mapa; recebe a raiz e o JSON do "antes")
python -I docs/validation/dispatcher_closure_2026-12-22/audit.py "$PWD" \
    docs/validation/dispatcher_closure_2026-12-22/identities_before.json
```

Para medir o "antes", extraia uma árvore do master com
`git archive master src | tar -x -C <pasta>` e aponte os scripts para
`<pasta>/src`; foi assim que `identities_before.json` e a tabela da §2 saíram.
