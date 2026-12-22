# O fecho do motor do GNINA: a medição refeita (#149)

Editar `src/biomolexplorer/gnina_engine.py` movia a identidade de cache de **16
das 18 operações**, incluindo `retrieve_zinc`, `admet` e `graphs`, que nunca
viram uma pose. Cada movimento custa uma auditoria escrita à mão em
`processing_compatibility.json`, e as #133, #134, #135 e #144 pagaram esse
imposto quatro vezes seguidas.

Depois desta fração, editar o mesmo arquivo move **4** identidades: as quatro
operações que podem receber ou produzir uma pose do GNINA.

- **Issue:** #149, aberta durante a #144 ao medir o impacto daquela correção.
- **Quem conferiu:** Claude Opus 5, em 21/12/2026.
- **Como medir de novo:** os três scripts deste diretório, com o `python` do
  ambiente do projeto. `dump.py <raiz>/src` imprime todas as identidades;
  `doors.py <raiz>/src` lista, por operação, cada módulo do fecho que importa o
  motor; `measure.py <raiz>/src` instrumenta `Path.read_bytes` para acrescentar
  um comentário ao motor e reimprime o que se moveu.

## 1. Onde o motor entrava

`doors.py` percorre o mesmo fecho que `operation_digest` e registra **todo**
módulo que importa `gnina_engine`, não só o primeiro caminho encontrado. O
resultado, antes da mudança:

| porta | operações que a têm |
|---|---|
| `biomolexplorer.docking_data:265` | **todas as 18** |
| `biomolexplorer.input_validation:179` | **todas as 18** |
| `biomolexplorer.gnina_config:21` | `gnina_rescoring` |
| `wrappers.gnina:68`, `wrappers.gnina:91` | `gnina_rescoring` |
| `biomolexplorer.gnina_docking_config:26` | `docking_gnina` |
| `wrappers.gnina_docking:80` | `docking_gnina` |

As quatro últimas são `import`s de nível de módulo, nas duas operações que são o
GNINA: dependências de verdade. As duas primeiras são `import`s locais de ramo:

```python
# input_validation.py, dentro de validate_file
if kind=='gnina_docking':
    from .gnina_engine import pose_metrics
```

```python
# docking_data.py, dentro de score
if engine=='gnina':
    from .gnina_engine import pose_metrics
```

O caminhamento é `ast` sobre o arquivo inteiro, não sobre o ramo que executa,
então as duas entram no fecho de quem nunca satisfaz a condição. E
`input_validation` está semeado no fecho de toda operação — é a linha
`pending+=['biomolexplorer.input_validation','biomolexplorer.molecule_quality']`
de `operation_digest`.

**Correção ao corpo da issue:** a #149 nomeou só `input_validation.py:179` como
causa. São duas portas, e a de `docking_data` é a que aparece primeiro no
caminhamento. Fechar uma só não resolveria nada.

## 2. Quem de fato lê o que o motor escreve

A regra nova pula `biomolexplorer.gnina_engine` para toda operação fora de
`GNINA_READERS`. A lista tem quatro nomes, e cada um foi decidido lendo o
código:

| operação | por quê |
|---|---|
| `docking_gnina` | produz poses do GNINA; importa o motor no nível de módulo, então a regra nem a alcança |
| `gnina_rescoring` | idem, por `wrappers/gnina.py` e `gnina_config` |
| `consensus` | declara `base_gnina_path` e aceita as duas espécies; **lê métricas de pose** (§3) |
| `pose_validation` | aceita `gnina` e `gnina_docking` em `base_selected_mols` |

`pose_validation` entrou por escolha conservadora: o wrapper dele mede geometria
e energia, e nunca lê uma métrica da rede. O contrato declarado admite o
artefato, e servir uma validação velha como nova é pior do que invalidar uma que
não precisava.

A lista não é um palpite: `INPUT_PORTS`, em `artifact_contracts.py`, é a
declaração autoritativa do que cada operação aceita, e
`tests/test_stage_cache.py::GninaClosureTests` compara as duas. Admitir uma
espécie de pose do GNINA em qualquer outra operação quebra a suíte.

## 3. O caso de fronteira: o consenso depende do motor

Esta era a pergunta aberta da #149, e a resposta não era adivinhável pelo nome
da operação. O consenso parecia só atravessar o motor pela validação de entrada.
Não é o caso.

Com uma pasta de poses do GNINA e **nenhuma tabela ao lado**:

1. `consensus_io.read_scores(pasta,'gnina')` não encontra `docking_results.csv`
   e cai em `docking_data.read_results(pasta,'gnina')`;
2. `read_results`, sem tabela, varre `*.lig.sdf` e chama `score(pose,'gnina')`;
3. `score`, com `engine=='gnina'`, é `pose_metrics` — o `minimizedAffinity`
   mínimo da pose.

O número que entra no ranqueamento ECR sai, portanto, de `gnina_engine`. Uma
mudança em como essas métricas são lidas **tem** de invalidar um consenso que as
usou. É dependência científica, não passagem.

Há um teste que percorre exatamente esse caminho com uma pose mínima, para que a
afirmação não dependa de leitura de código:
`test_the_consensus_reads_a_bare_gnina_pose_folder_through_the_engine`.

## 4. Que as outras doze não leem

Para cada operação cuja identidade se moveu, as duas portas foram seguidas até o
chamador, para provar que são inalcançáveis — e não só improváveis.

**A porta de `input_validation`** exige `kind=='gnina_docking'`. Quem produz
esse `kind` é `pipeline._materialize_inputs`, e só quando
`field=='base_gnina_path'`:

```python
'gnina_docking' if field=='base_gnina_path' else
```

`base_gnina_path` existe em uma única operação, o `consensus`. Para
`base_selected_mols`, a mesma expressão produz `'compounds'`.

**A porta de `docking_data`** exige `engine=='gnina'`. Todos os chamadores de
`score` foram lidos:

| chamador | motor |
|---|---|
| `vina_batch.validate_pose` | `'vina'`, literal |
| `dock6_validation` | `'dock6'`, literal |
| `docking_data.write_results` | chamado só em `wrappers/docking.py:398` e `:548`, com `'vina'` e `'dock6'` literais |
| `docking_data.score_input_records` | por `pipeline._materialize_scores`, que deriva `'gnina'` de `base_gnina_path` — de novo, só o consenso |
| `docking_data.read_results` | por `consensus_io.read_scores` — §3 |

Nenhum caminho de execução das doze alcança o motor.

## 5. A medição, antes e depois

`measure.py` acrescenta `# GNINA-only revision` a `gnina_engine.py` durante a
chamada real de `operation_digest` e compara.

| | identidades que se movem ao editar `gnina_engine.py` |
|---|---|
| antes | **16** de 18 |
| depois | **4** de 18 |

As duas que escapavam antes são `fingerprints` e `similarity`, que usam o
caminho focado de `operation_digest` e não caminham o fecho.

Pela mudança de regra em si, 12 identidades se moveram. `identities_before.json`
e `identities_after.json` guardam os valores:

| operação | antes | depois |
|---|---|---|
| `admet` | `3235c190e14d` | `4a3e9f5a9eef` |
| `docking_dock6` | `f87d76a19cd3` | `c94d6a177de7` |
| `docking_vina` | `f87d76a19cd3` | `c94d6a177de7` |
| `dynamics_dock6` | `9b36a3551f14` | `46ae7b28276a` |
| `expand_similar_compounds` | `7c6329e7a4b4` | `06bf4a687e5d` |
| `graphs` | `336c1b3c19d9` | `bf811277a304` |
| `prepare_structures` | `dc15d9037237` | `9c4c85a577e0` |
| `redocking` | `dc15d9037237` | `9c4c85a577e0` |
| `retrieve_compounds` | `7c6329e7a4b4` | `06bf4a687e5d` |
| `retrieve_pubchem` | `b395e8820b9f` | `f1097e03c6c8` |
| `retrieve_structures` | `7c6329e7a4b4` | `06bf4a687e5d` |
| `retrieve_zinc` | `7c6329e7a4b4` | `06bf4a687e5d` |

Não se moveram: `implementation`, `fingerprints`, `similarity` e as quatro
leitoras. `implementation` não se move porque `stage_cache.py` não está na lista
de `implementation_digest` — é o módulo que computa os digests, e não está em
fecho nenhum.

Três grupos compartilham um valor anterior **e** um canônico novo, então os sete
saltos cabem todos no mapa plano; nenhum precisou de entrada qualificada nova.
As entradas qualificadas que já existiam para oito dessas operações foram
reapontadas, porque a invariante exige que todo valor de `operation_aliases[op]`
seja a identidade instalada da operação.

| | |
|---|---|
| entradas no audit | 12 |
| saltos novos no mapa plano | 7 |
| reapontamentos no mapa plano | 137 |
| reapontamentos no mapa qualificado | 24 |

O audit é `audit_2026_12_21_issue_149_gnina_engine_closure`.

## 6. A trava

`tests/test_stage_cache.py::GninaClosureTests`, quatro testes:

| teste | o que fixa |
|---|---|
| `test_the_readers_are_exactly_what_the_input_contract_declares` | `GNINA_READERS` == o que `INPUT_PORTS` aceita, mais quem produz |
| `test_an_engine_edit_does_not_move_an_operation_that_never_sees_a_pose` | cinco das doze, por digest real |
| `test_an_engine_edit_still_moves_every_operation_that_reads_one` | as quatro leitoras continuam se movendo |
| `test_the_consensus_reads_a_bare_gnina_pose_folder_through_the_engine` | §3, executando o caminho |

Com a regra revertida à mão (`if False:continue` no lugar da linha), os quatro
testes falham, com 5 falhas — a segunda conta cinco subtestes.

## 7. O que esta fração não resolve

O imposto continua existindo para os outros motores. `docking_data.py` e
`input_validation.py` seguem no fecho de toda operação do caminho geral, e
qualquer edição neles move dezoito identidades — foi o que a #148 pagou, por uma
frase. A regra escrita aqui trata o caso em que um módulo inteiro é de um motor
só; não trata o caso em que o arquivo compartilhado é o que mudou.

O critério 1 da #149 fala em "decidido e justificado caso a caso". As doze
operações foram verificadas pelo chamador (§4), e não uma a uma pela sua
ciência: o argumento é que nenhuma delas tem caminho de execução até o motor, o
que vale para as doze pelo mesmo motivo. Se alguém preferir o caso a caso
literal, §4 é o ponto de partida, não o substituto.
