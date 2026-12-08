# Identidades de processamento: PHASE-04 a PHASE-07 (#42)

Revisão, arquivo por arquivo, do que mudou dentro do escopo de cada identidade de
processamento entre PHASE-04 e PHASE-07, a classificação de cada mudança como
científica ou não, e o alias auditado onde — e só onde — nenhuma mudança é
científica.

- **Issue:** #42, desdobramento do #6, relatado na seção 20 do relatório da PHASE-08.
- **Commits medidos:** `71921da` (PHASE-04, #11), `67edd07` (PHASE-05, #12),
  `dcf7cad` (PHASE-06, #13), `8ff5675` (PHASE-07, #14), `bc7fee4` (HEAD).
- **Quem conferiu:** mpiress (dono do repositório), com Claude Opus 5, em 07–08/12/2026.
- **Evidência:** `identity_scope_phases_04_07.json`, `alias_map_repair.json`,
  `audited_adoption_real_workspace.json`.

## Método

O escopo de um digest não está declarado em lugar nenhum: `implementation_digest`
soma listas explícitas de arquivos mais pastas inteiras, e `operation_digest`
caminha o fecho de importações a partir do módulo da operação. Reimplementar
qualquer um dos dois para enumerar o escopo arriscaria discordar do que o produto
realmente faz, então nada foi reimplementado: um worktree por commit de fase, e
`pathlib.Path.read_bytes` instrumentado **durante a chamada real** das duas
funções. A lista de arquivos é um subproduto do digest que o próprio produto
calcularia, e o digest sai impresso ao lado dela, como prova de que a execução
instrumentada é a execução de verdade.

Primeiro resultado, antes de olhar qualquer diff: o que **define** o escopo é
byte-idêntico nos quatro commits.

| Arquivo | Blob em PHASE-04, 05, 06 e 07 |
| --- | --- |
| `src/biomolexplorer/stage_cache.py` | `5b3fb25889b71cd105e82d701c6b214eea57cf7d` |
| `src/biomolexplorer/operations.py` | `78516c06fd47faf4db8ed73c4fe6a6632740738c` |
| `src/biomolexplorer/resources/processing_compatibility.json` | `9fe6b84660dcc7f1558b05489282dd52774d918b` |

Logo, nenhuma identidade se moveu por mudança nas regras de escopo, no conjunto
de módulos de infraestrutura pulados ou no mapa de compatibilidade. Todo o
movimento vem dos arquivos lidos.

## O movimento medido

Dezessete identidades, quatro commits. As oito que se moveram:

| Identidade | PHASE-04 | PHASE-05 | PHASE-06 | PHASE-07 |
| --- | --- | --- | --- | --- |
| `consensus` | `f051d5a3` | `0e523f27` | `ca3a19c8` | `f425c2d3` |
| `docking_dock6` | `c056cfae` | `3c84f8de` | `86fd89ff` | `cd7d74f2` |
| `docking_vina` | `c056cfae` | `3c84f8de` | `86fd89ff` | `cd7d74f2` |
| `dynamics_dock6` | `8eb25952` | `3b04f71a` | `81241c20` | `537f83aa` |
| `prepare_structures` | `77d159a9` | `8e00cb64` | `eb7f4573` | `09bc2d53` |
| `redocking` | `77d159a9` | `8e00cb64` | `eb7f4573` | `09bc2d53` |
| `graphs` | `31fa4d51` | `31fa4d51` | `6afcf64d` | `6afcf64d` |
| `implementation` | `cabeee8d` | `cabeee8d` | `c882c6c3` | `68f968c7` |

Seis identidades no 04→05, oito no 05→06, sete no 06→07, como a issue mede.
`docking_dock6` e `docking_vina` compartilham o digest, e `prepare_structures` e
`redocking` também: têm o mesmo fecho. As nove restantes (`admet`,
`expand_similar_compounds`, `fingerprints`, `pose_validation`, `retrieve_compounds`,
`retrieve_pubchem`, `retrieve_structures`, `retrieve_zinc`, `similarity`) não se
moveram em nenhuma das três transições.

O escopo dessas oito identidades soma de 32 a 63 arquivos cada, mas o que mudou
dentro dele em três fases são **doze arquivos distintos**.

## A revisão, arquivo por arquivo

### PHASE-04 → PHASE-05 (`71921da` → `67edd07`)

Um único arquivo mudou no escopo das seis identidades: `result_catalog.py`
(+35 −1).

1. Em `_read_run`, a consulta ganhou `INDEXED BY runs_metadata`. É uma dica de
   plano de consulta; o SQLite exige que o índice sirva à consulta e o conjunto
   de linhas devolvido é o mesmo.
2. Duas funções novas no fim do módulo, `missing_projections` e
   `backfill_projections`, que nenhum estágio chama — só o caminho de backfill,
   que lê o JSON autoritativo e grava projeção.

**Não científica.** Nenhum valor calculado muda, e nenhuma função existente muda
de comportamento.

### PHASE-05 → PHASE-06 (`67edd07` → `dcf7cad`)

| Arquivo | Linhas | O que mudou |
| --- | ---: | --- |
| `published_results.py` | +51 −11 | memoização de `input_digest` e `_resolve` **dentro de uma passada** de `catalog()`, em estado por thread, limpo ao fim; `verify` e `compatible_configuration` passam a chamar `_clear()` no lugar de `_PARENTS.clear()` |
| `result_state.py` | +4 −1 | `lru_cache` de `_file_digest` de 16.384 para 131.072 entradas |
| `result_visibility.py` | +11 −4 | `project_run(..., fresh=True)` troca a cópia profunda por uma rasa de cada etapa, quando quem chama acabou de decodificar o run e não guarda outra referência |
| `pipeline.py` | +1 −1 | passa `fresh=True` nesse ponto |
| `artifacts.py` | +8 | `locator` delega a `_locator`, com `lru_cache`, chaveado pelos dois argumentos |
| `caad/graph_results.py` | +6 −1 | em `report_png`, o subgrafo MCC vira um grafo explícito na ordem do modelo, porque a visão de subgrafo iterava um conjunto e a ordem de desenho de nós sobrepostos variava com a semente de hash |

As cinco primeiras são desempenho: as comparações são as mesmas, os veredictos
são os mesmos, e a única premissa nova — a de que os arquivos não mudam no meio
de uma verificação — já era a premissa de `_PARENTS`, que existia antes.

A sexta merece ser dita em voz alta, porque é a única que muda **bytes
produzidos**: a figura passa a sair determinística. O grafo, os graus, as
posições e o modelo são idênticos; o que muda é a ordem de pintura de nós que se
sobrepõem. Nenhum valor, nenhuma métrica e nenhum arquivo de dados muda. Quem
adotar um PNG produzido antes dessa correção adota uma figura equivalente, não
reprodutível byte a byte por ter sido desenhada antes de a ordem ser fixada.
**Não científica**, e registrada aqui para que o alias seja uma decisão
informada e não um silêncio.

### PHASE-06 → PHASE-07 (`dcf7cad` → `8ff5675`)

É a única transição com mudança de comportamento de verdade.

| Arquivo | Linhas | O que mudou |
| --- | ---: | --- |
| `provenance.py`, `reuse_decisions.py` | entram no fecho | o nível de procedência do ADR-012 e o vocabulário das decisões de reutilização |
| `published_results.py` | +2 | `_catalog` recusa unidade cujo `reusable` é falso |
| `pipeline.py` | +25 −3 | `_cached_stage` e `_reuse_stage` consultam `refusal`/`reusable`; a recusa é registrada em `reuse_decision`; e um seletor antigo resolvido por tradução é reescrito para o arquivo que nomeou |
| `artifacts.py`, `graph_inputs.py` | +12 −1 | `legacy_batch_selector` tenta traduzir um seletor de lote antigo |

**Portão ADR-012 — não científica.** `reusable` é falso quando falta a
configuração, faltam os hashes de saída ou falta a identidade do software que
produziu. O resultado continua visível e pode ser escolhido como entrada; o que
ele não pode é ser adotado **no lugar de um cálculo**. Recusar a adoção significa
calcular de novo, com o mesmo código: nenhum número muda. Note ainda que o alias
desta revisão não contorna o portão — `refusal` é avaliado antes da comparação de
identidade, em `_cached_stage`, e continua valendo.

**Tradução de seletor antigo — não científica.** Nos três pontos a tradução só
entra quando o conjunto de candidatos casados está **vazio**, isto é, onde a
resolução já falhava com erro. Nenhuma resolução que antes dava certo muda de
arquivo. Em `validate_reference` a tradução nova é tentada antes de
`legacy_reference`, e os domínios dos dois se tocam em tese: um seletor
`NNN_rótulo/B1__admet__bbb-pos.csv` satisfaz as duas pré-condições. Na prática
`legacy_batch_selector` exige que o resto do caminho case com um arquivo atual,
e o ADMET não publica mais aquele nome — é justamente o que `legacy_reference`
traduz —, então a tradução de lote devolve `None` e a de ADMET continua sendo
quem resolve. Vale notar que `admet` **não se moveu em nenhuma transição**:
`artifacts.py` está no escopo de `implementation`, não no fecho das operações.

## Classificação final

| Identidade | Mudança científica? | Alias |
| --- | --- | --- |
| `consensus` | não | sim |
| `docking_dock6` | não | sim |
| `docking_vina` | não | sim |
| `dynamics_dock6` | não | sim |
| `prepare_structures` | não | sim |
| `redocking` | não | sim |
| `graphs` | não | sim |
| `implementation` | não | sim |

Nenhuma identidade fica movida por mudança científica: não houve nenhuma. As que
ficam de fora do alias ficam por outro motivo, descrito abaixo, e não por
dúvida sobre o método.

## O alias sozinho não bastava

Medir o alias antes de escrevê-lo mostrou que ele não teria efeito nenhum.

Um alias mapeia o digest que o código instalado **calcula**. Um resultado grava o
literal da identidade de quem o produziu, e esse literal era comparado cru:

- em `pipeline.py`, `known_version != operation_digest(...)` recusava o
  resultado sem passar pelo mapa;
- `stage_configuration` assa na chave o `operation_digest` de **hoje**, então a
  chave de um resultado antigo não podia ser reproduzida nem sob a procedência
  original, que cobria o runtime mas não a identidade do processamento.

E um canônico é um só: ele não pode coincidir com três valores históricos
distintos. Por isso esta entrega tem duas partes, e não uma.

`audited_identity(operation, recorded)` passou a dizer, num lugar só, quando a
identidade registrada é a de hoje por um alias auditado. `_cached_stage` e
`_fingerprint_component` a consultam antes de recusar, e `stage_configuration` e
`_cache_key` ganharam um `processing_version` opcional, usado **apenas** para
reproduzir a chave de um resultado de identidade anterior auditada. Tudo o mais
na chave continua tendo de bater. Sem alias auditado, `audited_identity` devolve
`None` e a etapa é recalculada — que é o comportamento correto quando ninguém
conferiu nada.

## O mapa já estava quebrado antes do PHASE-04

A mesma medição revelou um problema mais velho que o da issue.
`compatible_processing_digest` resolve **exatamente um salto**. Um destino de
alias que não é identidade corrente e também não é chave encerra a cadeia: todo
resultado que gravou aquele valor é recalculado, por mais audits que o tenham
declarado compatível.

| | Antes | Depois |
| --- | ---: | ---: |
| Chaves de alias | 166 | 191 |
| Destinos distintos | 44 | 29 |
| Destinos superados que nenhuma identidade alcança | **28** | 13 |
| Entradas de audit | 180 | 219 |
| Entradas cujos dois lados não se encontram | 0 | 0 |

Quinze desses destinos superados foram religados ao canônico de hoje: cada um era
o canônico da sua identidade quando o próprio audit dele foi escrito, e a cadeia
morreu ali. Religar um destino o torna chave, e as 32 chaves que apontavam para
ele passariam a parar um salto antes — por isso foram levadas ao mesmo canônico,
que é o que os audits delas já afirmavam transitivamente. O mapa ficou plano, e
um teste passou a exigir que continue plano.

### O que fica de fora, e por quê

Treze destinos superados continuam sem religação, registrados em `not_aliased`:

- **Doze** porque nenhuma entrada de audit nomeia a identidade a que pertencem.
  Foram acrescentados aos `aliases` sem audit — 44 das 166 chaves originais estão
  nessa situação. Sem saber de que identidade são, não há canônico para o qual
  apontar, e inventar um seria afirmar o que ninguém conferiu.
- **Um** (`0dc18ff9`) porque foi auditado como `consensus` **e** como
  `docking_dock6`/`docking_vina`, cujas identidades hoje são distintas. O mapa é
  indexado só pelo digest, não por `(operação, digest)`, então um único valor não
  pode ir para dois canônicos. Religá-lo exigiria mudar a forma do mapa.

## Verificação em dados reais

O critério 4 pede uma adoção real, com os bytes conferidos. Medido sobre o
workspace de referência, com o banco **copiado** (API de backup do SQLite a
partir de uma conexão `mode=ro`) e as pastas do projeto apenas lidas:

| | |
| --- | ---: |
| Runs examinados | 52 |
| Unidades com identidade gravada | 2.020 |
| Unidades que passam a alcançar a identidade instalada | **433** |
| Arquivos conferidos contra o hash gravado | **149.414** |
| Bytes conferidos | **5.727.882.150** |
| Divergências de hash | **0** |
| Arquivos ausentes | **0** |

Por operação: `fingerprints` 260 unidades (1.166.623.390 B), `retrieve_compounds`
126 (4.236.346.800 B), `admet` 14 (243.210.114 B), `graphs` 13 (66.622.186 B),
`similarity` 13 (545.616 B), `retrieve_pubchem` 7 (14.534.044 B).

Antes desta mudança o número era **zero**: nenhuma das 2.020 identidades gravadas
alcançava a instalada, nem pelo mapa existente.

O censo de tamanho e `mtime` tomado antes e depois registra **uma** diferença: o
`mtime` do arquivo `workspace.sqlite3-shm`, de tamanho inalterado, que a própria
conexão somente-leitura mapeia ao abrir o banco. O `workspace.sqlite3` e as
quatro pastas registradas em `project_locations` ficaram idênticos em tamanho e
`mtime`.

## O que não foi reparado

As 1.587 unidades restantes do workspace real gravaram digests crus de builds de
novembro de 2026 que nunca foram auditados. Não são commits de fase, e cada um
precisaria do seu próprio levantamento de escopo: está fora da janela
PHASE-04 → PHASE-07 que esta issue delimita. As 76 unidades de
`docking_dock6`/`docking_vina`/`consensus`/`redocking` que param nos destinos
`4e672e3c`, `bc65d1bf` e `8bd62e32` são parte dos doze destinos sem dono
identificável acima.

As duas coisas — os 1.587 digests de novembro e as 44 chaves de alias que não
aparecem em nenhuma entrada `audit_*` — estão na **#78**, com o levantamento que
cada uma exige e a decisão de forma que o caso `0dc18ff9` pede.

## Critérios de aceite

| Critério | Resultado |
| --- | --- |
| Revisão por identidade, com cada mudança classificada | doze arquivos, todos classificados acima |
| Alias só onde nenhuma mudança é científica | oito identidades; nenhuma mudança científica encontrada |
| Identidades deixadas movidas, com a mudança científica que justifica | nenhuma: não houve mudança científica |
| Adoção real verificada, com hash das saídas | 433 unidades, 149.414 arquivos, 5.727.882.150 B, 0 divergências |
| `tests/test_processing_identity.py` atualizado, suíte verde | quatro testes novos; ver a seção de testes |

## Testes

`tests/test_processing_identity.py` ganhou quatro verificações, porque o que
faltava não era um número a conferir, era o significado do alias:

- **o mapa é plano** — nenhum destino é também chave, nenhuma auto-referência;
- **os dois lados de cada entrada de audit se encontram** — para as 219 entradas,
  `compatible_processing_digest(current)` e `(previous)` dão o mesmo valor. Este
  teste teria falhado para PHASE-05 a 07 se aqueles audits existissem, e falha
  para qualquer audit futuro que esqueça o alias;
- **uma identidade anterior auditada é reconhecida, e uma não auditada não** —
  `audited_identity` devolve o valor registrado para a primeira e `None` para a
  segunda, e `None` para a identidade corrente, que não é algo a reconciliar;
- **a identidade registrada é a única parte da chave que ela muda** — o resto da
  configuração da chave é idêntico campo a campo.

E uma adoção de ponta a ponta: um resultado gravado com identidade anterior
auditada é adotado por `_cached_stage`, com o manifesto recalculado e comparado
com o gravado; trocada a identidade por uma sem alias, a adoção é recusada.
