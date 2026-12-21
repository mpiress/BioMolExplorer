# GNINA com o motor real: o que a execução mostrou (#144)

A #136 declarou um bloqueio: o GNINA não estava instalado, e por isso **nenhum
número produzido por ele existia neste repositório**. O motor foi instalado na
#146 e esta fração executa o que aquela declaração deixou pendente.

A execução encontrou um defeito que a suíte inteira, verde, não podia encontrar:
**o Modo A falhava em 100 % das poses reais da Vina**. Não é um caso de borda —
é o caminho principal do bloco sobre o formato que a Vina publica. As seções 2 e
3 contam o que era e por que passou.

- **Issue:** #144, última parte não verificada do critério 1 da épica #5.
- **Motor:** `gnina v1.3.3 master:6fe1ce2 Built Jun 30 2026.`, em
  `/home/michel/progs/gnina/build/bin/gnina`, `sha256`
  `2a78731eb32b88554642387c933d79bbe86c7ee447d4fe542…`, instalado pela #146.
- **Hardware:** NVIDIA RTX A4000 Laptop GPU (compute 8.6, driver 595.99.02,
  CUDA 13.2), 16 núcleos, 69 GB de RAM.
- **Dados:** a campanha real de Alzheimer em `~/Downloads/Alzheimer`, lida
  **somente para leitura**. Nada foi escrito no projeto do dono.
- **Quem conferiu:** Claude Opus 5, em 21/12/2026, com o dono do repositório.

## 1. O que foi executado

| item da #144 | estado | onde está |
|---|---|---|
| 1. Os dois modos, CPU e GPU, com a versão registrada | feito | §4, §5 |
| 2. As quatro métricas contra a saída bruta, na mesma pose | feito | §6 |
| 3. Consenso de três motores sobre dados reais | feito | §7 |
| 4. Custo por composto nos dois modos e dispositivos | feito | §5 |
| 5. Pegada e precedência de pose com três fontes | feito | §8 |
| Divergências corrigidas no código, com teste | feito | §3 |

Uma ressalva de escopo, declarada e não contornada: **o Modo A é CPU por
contrato** (`wrappers/gnina.py`, `HARDWARE = 'cpu'`). Ele não oferece GPU, então
não há execução do bloco em GPU para comparar. O que a §5 traz no lugar é a
medição no nível do motor, com e sem GPU, para dizer de quanto é a diferença que
o bloco abre mão — e não para sugerir um modo que o bloco não tem.

## 2. O defeito: 30 poses reais, 30 falhas

A primeira execução do Modo A sobre a campanha real, pelo próprio wrapper da
plataforma, com as 10 melhores poses de cada um dos três receptores:

```
scored_poses: 0, failed_poses: 30   (9,2 s)
```

Trinta de trinta, e a mesma mensagem em todas:

```
Parse error on line 41 in file ".../2QMG_SC6_1A_PUBCHEM5154.lig.pdbqt":
Unknown or inappropriate tag
```

A Vina publica todas as poses de um composto num único PDBQT, cada uma envolta
em `MODEL`/`ENDMDL`. O GNINA lê **uma** conformação por arquivo de ligante e
recusa essas etiquetas. A plataforma entregava o arquivo publicado como estava.

Foi isolado trocando uma coisa de cada vez, no motor real:

| arquivo | resultado |
|---|---|
| `model1_stripped.pdbqt` (sem o invólucro) | `Affinity: -10.31574`, `CNNscore: 0.10534`, `CNNaffinity: 3.97168` |
| `model1_kept.pdbqt` (**uma** pose, invólucro mantido) | o mesmo erro de parse |

A segunda linha importa: o parser recusa a **etiqueta**, não a quantidade. Um
arquivo com uma pose só falha igual. Foi isso que corrigiu uma primeira versão
da correção, que só removia o invólucro quando havia duas ou mais poses.

As poses mol2 do DOCK6 nunca passaram por isso — um composto por arquivo, sem
invólucro —, o que explica por que o problema não aparecia nos dados de DOCK6.

### A metade silenciosa do mesmo defeito

O Modo B publica SDF, e um SDF traz vários registros. Aí o GNINA **não** recusa:
ele responde sobre todos.

```
Affinity: -6.04914 … CNNaffinity: 5.51710     <- registro 1
Affinity: -6.98700 … CNNaffinity: 5.21731     <- registro 2
Affinity: -8.17406 … CNNaffinity: 5.10563     <- registro 3
Affinity: -8.05013 … CNNaffinity: 5.00592     <- registro 4
Affinity: -7.40298 … CNNaffinity: 4.97696     <- registro 5
```

O parser lia o primeiro bloco e devolvia um número, sem erro e sem dizer de qual
pose. Neste arquivo o primeiro registro era de fato o citado, por construção do
Modo B; em outro arranjo o número publicado seria de uma pose que ninguém pediu.
Essa é a falha pior das duas, porque não deixa rastro.

## 3. A correção, e por que a suíte não a pegava

Em `src/biomolexplorer/gnina_engine.py`:

- `model_count`, `extract_model` — contam e extraem uma conformação do PDBQT,
  removendo `MODEL`/`ENDMDL` e copiando as linhas `ATOM` **caractere por
  caractere**. A reavaliação promete pontuar a pose onde ela já está; uma coluna
  reformatada ou uma coordenada arredondada seria uma pose movida publicada como
  original.
- `record_count`, `extract_record` — o mesmo para registros de SD file.
- `readable_ligand` — decide, por formato, se o arquivo precisa ser reduzido.
  Um arquivo que já tem uma pose é entregue pelo caminho, intocado.
- `answered_poses` + a recusa em `score_pose` — se mesmo assim o motor voltar
  descrevendo mais de uma pose, isso vira erro em vez de virar o primeiro bloco.

Em `src/wrappers/gnina.py`, duas colunas novas: `conformer_index` e
`conformers_in_file`. Sem elas a linha nomeia um arquivo de dez poses e deixa
adivinhar qual foi lida.

**Por que 120 testes verdes não viam nada.** O `pose_file()` de
`tests/test_gnina_rescoring.py` sempre escreveu `MODEL 1 … ENDMDL` — o fixture
estava certo. O motor de mentira é que era um script de shell que ignorava o
arquivo, e seu docstring dizia, em voz alta, *"its content is never read by this
block"*. Era verdade sobre o bloco e falso sobre o motor. Nenhum teste podia
falhar por um parser que não existia.

A correção no teste foi tirar a cegueira do dublê: ele agora recusa
`MODEL`/`ENDMDL` com a mensagem do GNINA, e com `seen=` copia cada ligante que
recebeu, para que um teste leia **o que o motor pegou**, não o que o chamador
quis mandar. O `pose_file()` passou a escrever as dez conformações, como a Vina.

Verificado nos dois sentidos: com a correção desfeita no motor, a suíte do Modo A
dá **5 falhas**; com ela, 29 testes passam.

Testes novos: `PublishedConformerTests` (5) em `test_gnina_rescoring.py`,
`PublishedPoseTests` (7) e `DockedRecordTests` (5) em `test_gnina_engine.py`.

## 4. O Modo A, depois da correção

Mesmas 30 poses, mesmo wrapper:

```
scored_poses: 30, failed_poses: 0   (89,6 s — 2,99 s por pose)
hardware: cpu | gnina_version: 1.3.3 | pose_coordinates: original
conformer_index: 1 | conformers_in_file: 10 (29 poses) e 9 (1 pose)
```

Duas execuções seguidas deram tabelas idênticas.

**A conformação extraída é mesmo a citada.** O GNINA reavalia a pose com sua
função empírica e publica o valor em `Affinity`; a tabela da Vina publica o
score da pose que cita. Os dois deveriam coincidir, e coincidem:

| | |
|---|---|
| diferença mediana `minimizedAffinity` − `score` da Vina | −0,001 kcal/mol |
| maior diferença, nas 30 | +0,162 kcal/mol |
| poses com diferença acima de 0,5 kcal/mol | 0 |

A margem é decisiva porque a pose seguinte está muito mais longe: no mesmo
arquivo, o modelo 2 difere do 1 em 0,68 e 1,77 kcal/mol nos dois casos medidos —
uma ordem de grandeza acima do resíduo observado. Ter pego outro modelo
apareceria.

## 5. Custo por composto

| modo | dispositivo | compostos/poses | tempo | por unidade |
|---|---|---|---|---|
| A — reavaliação (bloco) | cpu (contrato) | 30 poses | 89,6 s | **2,99 s/pose** |
| A — no nível do motor | cpu | 10 poses | 29,0 s | 2,90 s/pose |
| A — no nível do motor | gpu | 10 poses | 12,0 s | **1,20 s/pose** |
| B — docking (bloco) | gpu | 5 compostos | 25,0 s | **5,0 s/composto** |
| B — docking (bloco) | cpu, 16 núcleos | 5 compostos | 684,9 s | **137,0 s/composto** |

Exaustividade 8, `num_modes` 5, semente 42, `cnn_scoring=rescore`, receptor
2QMG_A, nas duas linhas do Modo B.

No Modo A a GPU rende 2,4× e os números praticamente não mudam: as dez poses
batem até a quarta casa decimal (`5,55492` contra `5,55503`). Faz sentido — não
há busca, só a passagem pela rede.

No Modo B a GPU rende **27×**, e aí os números mudam. É o assunto da seção
seguinte.

## 6. Os quatro rótulos, motor contra parser

Este era o risco que a #144 nomeou: os rótulos das métricas foram lidos do
código-fonte do GNINA (`gninasrc/main/main.cpp`, `gninasrc/lib/result_info.cpp`),
nunca de uma saída observada. Na mesma pose real, lado a lado:

```
saída bruta                          o que o parser leu
Affinity: -10.31574 (kcal/mol)   ->  minimizedAffinity: -10.31574
CNNscore: 0.10534                ->  CNNscore: 0.10534
CNNaffinity: 3.97168             ->  CNNaffinity: 3.97168
CNNvariance: 1.46409             ->  CNNvariance: 1.46409
Intramolecular energy: 0.00000   ->  intramolecular_energy: 0.0
```

Os cinco conferem, inclusive o mapeamento que era o ponto da dúvida: o motor
escreve `Affinity` na saída padrão e a plataforma guarda como
`minimizedAffinity`, que é o nome do mesmo número no arquivo de pose. Nenhum
ajuste foi necessário. O script está em `labels.py`.

## 7. Consenso de três motores sobre dados reais

Fontes: as tabelas Vina (5.451 linhas) e DOCK6 (5.075 linhas) de uma campanha de
consenso já publicada, mais um Modo B rodado aqui sobre os 8 compostos que
existem nas três — os melhores da Vina em 2QMG_A presentes também no DOCK6.

```json
{"consensus_model": "target-balanced-ecr-v1", "pairing": "all",
 "pose_order": ["vina", "dock6", "gnina"],
 "ranking_sources": [{"name": "vina", "direction": "ascending"},
                     {"name": "dock6", "direction": "ascending"},
                     {"name": "gnina", "direction": "descending"}],
 "rows": 8}
```

A direção do GNINA veio como `descending`, detectada da tabela pelo
`gnina_direction` — e é a certa, porque a métrica de ranqueamento era
`CNNaffinity`, em que maior é melhor, ao contrário das outras duas fontes.

A tabela publicou três colunas de score, três de cobertura por alvo e três de
pose (`vina_pose`, `dock6_pose`, `gnina_pose`), com as 24 poses copiadas.

Uma observação de rodagem, não um defeito: com três fontes e sem interseção,
a mensagem publicada continua nomeando "Vina e DOCK6". Está aberta como **#148**
e ficou fora desta fração porque mexe na camada de mensagens parametrizadas e
na auditoria de localização.

## 8. Pegada e precedência com três fontes

A §5 da #144 pedia confirmação de que a fonte que fala pela linha é a declarada
e que não há recurso silencioso. Medido invertendo só a precedência:

| `pose_order` | pose citada | pegada | colunas |
|---|---|---|---|
| `vina, dock6, gnina` | `0_vina_pose.pdbqt` | **nenhuma** | 26 |
| `dock6, vina, gnina` | `0_dock6_pose.mol2` | `footprint_origin: docked_pose` | 28 |

Com a Vina falando, a linha fica **sem** pegada, embora o DOCK6 tenha trazido a
dele na mesma linha. É o comportamento declarado em `consensus_model.py`: a
pegada vem de quem fala e de mais ninguém, sem recurso, porque emprestar a do
vizinho é publicar a geometria de um motor sob o nome de outro.

## 9. Um GNINA recompilado invalida os dois blocos

Conferido com o binário real de 2 GB e uma cópia com dois bytes a mais:

| operação | recompilado muda a chave | mesmos bytes em outra pasta |
|---|---|---|
| `docking_gnina` | sim | não muda |
| `gnina_rescoring` | sim | não muda |

É o que a #143 passou a documentar, agora medido no motor real. Fica registrada
uma leitura errada que fiz no caminho: olhando só o `runtime_manifest`, o
`gnina_rescoring` parecia ficar de fora da chave. O `runtime_manifest` é uma das
portas, não a única; quem decide é o `stage_key`, e nele os dois blocos mudam.

## 10. A semente não torna o Modo B repetível

Achado desta fração, e o mais consequente depois do defeito do parser.

Duas execuções do Modo B **no mesmo dispositivo, com `--seed 42`**, diferem em
4 dos 5 compostos. Entre CPU e GPU, com a mesma semente, diferem os 5 — e a
ordem final muda nas cinco posições:

```
ordem gpu: CHEMBL110077, CHEMBL109870, CHEMBL322281, CHEMBL2374003, CHEMBL140476
ordem cpu: CHEMBL322281, CHEMBL110077, CHEMBL140476, CHEMBL109870, CHEMBL2374003
```

Três compostos concordam até a terceira casa; dois divergem em 0,38 e 0,20 de
`CNNaffinity` e em 1,5 kcal/mol de `minimizedAffinity` — a busca parou em mínimos
diferentes.

A causa não é a semente ser ignorada. Com `--cpu 1`, duas execuções dão saídas
**idênticas**:

```
run 1:  5.709  5.743  5.675
run 2:  5.709  5.743  5.675
```

Quem quebra é o paralelismo: dezesseis linhas de execução, ou a GPU. A semente
fixa a busca **junto com** a contagem de linhas de execução, não sozinha.

A plataforma já enviava `--seed`; o que faltava era a tabela dizer isso. O
docstring de `wrappers/gnina_docking.py` afirmava que *"`seed` says whether the
run is repeatable"*, o que esta medição desmente. Corrigido, e a tabela ganhou
três colunas: `cpu_threads`, `gpu_device` e `repeatable` — esta última verdadeira
só quando há semente, sem GPU, com uma linha de execução. Sem ela, quem lê
`seed 42` conclui mais do que o número sustenta.

Teste que fixa: `test_a_seed_alone_is_not_published_as_a_repeatable_run` e dois
vizinhos, em `test_gnina_docking.py`.

Consequência prática, para quem precisar repetir um docking com GNINA: usar
`cpu_count=1` e não usar GPU, ao custo medido na §5 — a GPU é 27× mais rápida.

## 11. O que esta correção custa em cache, medido

Esta fração move **17 identidades**, por dois motivos distintos, e a distinção é
o que decide se um resultado anterior continua valendo.

**Duas mudam de verdade, e não são aliasadas.** `gnina_rescoring`, porque o
motor passa a receber outro arquivo; `docking_gnina`, porque a tabela ganhou
três colunas. Resultado anterior dessas duas não é resultado deste cálculo — e
não existe nenhum, conferido na §11.1.

**Quinze se movem sem que nada no caminho delas mude**, inclusive
`retrieve_zinc`, `admet` e `graphs`, que não chamam o GNINA. Medido revertendo
um arquivo de cada vez, com `operation_digest`, em processos separados:

| arquivo | identidades que mudam |
|---|---|
| `src/biomolexplorer/gnina_engine.py` | **16 de 18** |
| `src/wrappers/gnina.py` | 1 (`gnina_rescoring`) |
| `src/wrappers/gnina_docking.py` | 1 (`docking_gnina`) |

A causa é anterior a esta fração: `operation_digest` põe `input_validation` no
fecho de toda operação, e `input_validation.py:179` importa `gnina_engine` para
validar pose de GNINA. O caminhamento é por `ast` sobre o arquivo inteiro, não
por ramo executado.

**Essas quinze não perdem reaproveitamento**, e é aí que uma primeira leitura
minha estava errada. O projeto tem a resposta pronta para exatamente isso: o
alias auditado em `processing_compatibility.json`. A fração registra
`audit_2026_12_21_issue_144_real_engine`, com 15 entradas, 10 saltos novos, 162
entradas reapontadas no mapa plano e 33 no qualificado — o reapontamento é
obrigatório porque `compatible_processing_digest` resolve **um salto só**, e uma
entrada que continuasse apontando para a identidade superada deixaria todo
resultado atrás dela aquém da instalada, que é a falha que a #42 encontrou.

Não é novidade do projeto, e isso também corrige o que eu disse antes: as #133,
#134 e #135 auditaram esta mesma situação, cada uma com sua entrada. É um
imposto recorrente, não uma descoberta. O que a **#149** pergunta continua de
pé — se o fecho precisa ser tão largo, e em especial se o `consensus` depende
cientificamente de `gnina_engine` ou apenas o atravessa pela validação de
entrada —, mas a consequência prática está coberta pelo mecanismo.

O que sustenta declarar as quinze compatíveis, caso a caso: dentro de
`gnina_engine` tudo foi acréscimo, com **uma** função alterada — `score_pose`,
chamada apenas por `wrappers/gnina.py`. Nenhuma das quinze chama `score_pose`;
as que tocam `gnina_engine` o fazem por `pose_metrics`, que está idêntica, e
`METRICS`, `SCORE_LABELS` e `dock_pose` também estão. `fingerprints` e
`similarity`, que usam o caminho focado, nem sequer se movem — o que é uma
confirmação independente de que a medição está olhando o lugar certo.

### 11.1 Nenhum alias para os dois blocos do GNINA, medido

Não existe resultado de GNINA em workspace nenhum. `find` por `*gnina*` na
campanha de Alzheimer (41 GiB) e no workspace de referência retorna 0, e nenhuma
tabela `docking_results.csv` traz `engine=gnina`. Os dois blocos nunca rodaram
antes desta fração, então não há o que aliasar — e isso foi medido, não
presumido.

## 12. Arquivos desta pasta

| arquivo | o que é |
|---|---|
| `prepare.py`, `prepare_b.py` | recortam os subconjuntos da campanha, só leitura |
| `mode_a.py`, `mode_b.py` | executam os dois blocos pelos wrappers da plataforma |
| `consensus3.py` | o consenso de três fontes |
| `labels.py` | a conferência da §6, motor contra parser |
| `mode_a_rescoring.csv` | as 30 poses reavaliadas |
| `mode_b_gpu.csv`, `mode_b_cpu.csv` | os dois dispositivos da §5 e §10 |
| `mode_b_consensus_source.csv` | os 8 compostos que entraram no consenso |
| `consensus_vina_first.csv`, `consensus_dock6_first.csv` | a §8 |
| `consensus_report_vina_first.json` | as fontes declaradas |

Os scripts recebem caminhos por argumento e não escrevem nada fora do destino
que lhes é passado.

## 13. Fora de escopo, como na #5 e na #144

Nenhuma afirmação de desempenho preditivo. Confirmar que o motor real concorda
com o que a plataforma lê dele não é comparar motores, e comparar exigiria ativos
e chamarizes que este repositório não tem.
