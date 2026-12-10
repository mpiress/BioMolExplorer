# ADR-004 — Modelo de assinatura do cache computacional

- **Status:** Aceita
- **Data:** 2026-11-28
- **Fase:** PHASE-03 (#10)
- **Requisitos:** REQ-CACHE-001, REQ-CACHE-002, REQ-ID-004, REQ-REUSE-002, REQ-REUSE-003, AC-03-05
- **Autores e revisores:** Michel

## Contexto

A plataforma tinha **cinco** assinaturas, cada uma correta no seu escopo:

| Assinatura | Onde | O que cobre |
| --- | --- | --- |
| `stage_cache.stage_key` | Etapa do pipeline | `version: 2`, operação, parâmetros efetivos, bindings reduzidos a origem + ativo, manifestos de conteúdo das entradas, `operation_digest`, assinatura de runtime (pacotes + ferramentas), templates, modo de entrada |
| `preparation_cache.receptor_key` | Receptor preparado | `schema: 1`, digest da estrutura de origem, cadeia, opções de receptor, cofatores, pH, templates Chimera, manifesto de ferramentas, digest de `chimera_preparation`, AST de quatro funções do protocolo |
| `ligand_cache.preparation_identity` | Adaptador de preparo de ligantes | Digests de oito arquivos do adaptador e das ferramentas instaladas, com os módulos internos do Chimera |
| `vina_batch` (identidade por cálculo) | Pose de um composto | `identity(recipe)` sobre a receita, mais um digest do adaptador |
| `dock6_cache.site_key` / `compound_key` | Grade e composto DOCK6 | Receptor, settings, ferramentas (`bin` + `parameters`), adaptador, ligantes, templates; o `compound_key` acrescenta só as dependências daquele composto |

Elas **concordam em substância**: JSON canônico, digests de conteúdo das
entradas, digests das ferramentas e um digest de implementação. Divergem na
forma, e daí vem o problema que a PHASE-00 mediu:

- **F-08** — sete caches com raízes e formatos de chave próprios. Nada compara
  duas assinaturas de escopos diferentes.
- **F-11** — **13 recálculos de unidades cuja chave era a mesma de uma unidade
  concluída, custando 0,92 h, sem registrar o motivo da recusa.** Uma chave
  responde "diferente"; nunca responde "o modelo de cargas difere".

O segundo achado é o que decide esta ADR. O valor que falta não é um hash novo:
é a capacidade de dizer **qual componente divergiu**.

## Alternativas consideradas

| Alternativa | Vantagens | Desvantagens | Evidência |
| --- | --- | --- | --- |
| A — Declarar um modelo, mapear as cinco assinaturas nele e construir as novas por ele *(selecionada)* | Uma forma comparável; recusa com motivo; nenhum resultado já calculado é invalidado | As cinco continuam existindo; a unificação é de forma, não de implementação | F-08, F-11 |
| B — Reescrever as cinco para usarem o modelo | Uma só implementação | Toda chave muda, e as chaves **são** a identidade de resultados científicos já calculados do usuário: preparações, grades, poses e docagens seriam recalculadas | 01.3, REQ-MIG-004 |
| C — Manter como está e apenas registrar o motivo | Mudança mínima | Sem uma forma comum, "o motivo" não é computável entre escopos; voltaria a ser texto livre | F-11 |
| D — Uma assinatura única e global por operação | Simples de descrever | Perde a granularidade que faz o `compound_key` do DOCK6 não invalidar um composto quando outro entra | `dock6_cache.compound_key` |

## Solução selecionada

### Os componentes declarados

`cache_signature.COMPONENTS`, na ordem em que um relatório os lê:

| Componente | Conteúdo |
| --- | --- |
| `operation` | Tipo da operação |
| `operation_version` | Versão da operação |
| `parameters` | Parâmetros **efetivos**, resolvidos; campos cosméticos como posição e título do bloco ficam de fora, como já ficavam |
| `inputs` | Digest do conteúdo de cada entrada — nunca um caminho, para que relocar um projeto não mude a assinatura |
| `tools` | Identidade das ferramentas: versão e digest do binário |
| `implementation` | Digest da implementação |
| `schema_version` | Versão do esquema |

A assinatura é o SHA-256 do JSON canônico desses componentes, prefixado por
`signature_version`. A serialização canônica é uma só para toda a plataforma:
`sort_keys`, `ensure_ascii=False`, `allow_nan=False` — um `NaN` é recusado em
vez de virar um hash.

### O que a decisão realmente entrega

`cache_signature.difference(disponível, solicitado)` percorre os componentes na
ordem declarada e compara mapeamentos **chave por chave**, porque "os parâmetros
diferem" não é um motivo sobre o qual o usuário possa agir, enquanto
`parameters.charge_type: "gas" ≠ "am1bcc"` é. É isso que fecha a F-11 e atende
REQ-REUSE-002 e REQ-REUSE-003.

### O mapeamento das cinco

Nenhuma é reescrita. Cada uma é lida no modelo:

| Assinatura | `operation` | `parameters` | `inputs` | `tools` | `implementation` | `schema_version` |
| --- | --- | --- | --- | --- | --- | --- |
| `stage_key` | `operation` | `parameters` menos bindings e caminhos | `inputs` + `path:<campo>` | `runtime.tools` | `processing_version` | `version: 2` |
| `receptor_key` | preparo de receptor | `receptor`, `cofactors`, `ph` | `source` (digest) | `tools` | `implementation` + `protocol` | `schema: 1` |
| `preparation_identity` | preparo de ligante | — | — | ferramentas instaladas | digests dos oito arquivos do adaptador | implícita |
| `vina_batch` | `docking_vina` | `recipe` | `recipe` (digests) | `vina` | `adapter` | implícita |
| `dock6_cache` | `docking_dock6` | `settings` | `receptor`, `ligands`, `grid` | `tools` | `adapter`, `site_adapter` | implícita |

**Diferenças intencionais**, que o modelo não apaga:

- `preparation_identity` não tem entradas nem parâmetros: ela identifica o
  *adaptador e as ferramentas*, não um cálculo. É um componente de outras
  assinaturas, não uma assinatura de operação.
- `dock6_cache.compound_key` cobre só as dependências do composto em questão,
  de propósito: acrescentar outro ligante não invalida uma minimização
  concluída. O modelo admite granularidade por unidade.
- `receptor_key` inclui o AST de quatro funções do protocolo. É um digest de
  implementação mais fino que o do arquivo inteiro, e continua sendo um
  `implementation`.
- Três das cinco não têm `schema_version` explícito. O modelo o exige para
  assinaturas novas; as existentes mantêm a sua versão implícita até que uma
  mudança de esquema as obrigue a declará-la.

### A assinatura provisória da PHASE-01

`artifact_catalog.signature` foi declarada provisória em ADR-001, com a coluna
`signature_version` existindo exatamente para isto. Ela passa a ser construída
pelo modelo, e `SIGNATURE_VERSION` vai a 2. Como ela ainda não é usada como
chave de cache, a mudança não invalida nada; a versão do catálogo é elevada
para que as operações já derivadas sejam refeitas com a assinatura nova.

### As regras de compatibilidade de receptor

`receptor_compatibility` declara as onze dimensões de um receptor preparado como
**valores**, não como hash: estrutura de origem, cadeia, modelo, solvente,
cofatores, protonação, pH, modelo de cargas, minimização, ferramentas e formatos
exigidos pelo consumidor. Dez são igualdade; `formats` é continência — um
receptor que carrega mais formatos do que o consumidor pede continua servindo,
e um que carrega menos não serve, porque o arquivo que falta teria de ser
produzido de todo modo e um reuso parcial é como começa uma inconsistência
silenciosa.

A publicação passa a gravar o descritor ao lado dos arquivos. Uma entrada
publicada antes dele continua utilizável pela própria chave exata e **não** é
elegível para reuso por outro módulo: procedência insuficiente não é reusada
automaticamente (REQ-PROV-002).

## Justificativa

A alternativa B é a leitura ingênua de "unifique as assinaturas", e seria
destrutiva: as chaves são a identidade de horas de cálculo científico já feito.
A C não computa motivos entre escopos. A D perderia a granularidade que o
`compound_key` do DOCK6 tem por boas razões.

Declarar a forma e mapear as implementações entrega o que os requisitos pedem —
determinismo, cobertura dos componentes, um modelo compartilhado e o motivo de
uma recusa — sem invalidar um único resultado.

## Compromissos

- As cinco implementações continuam existindo. REQ-CACHE-002 é atendido por
  mapeamento documentado, não por uma única função.
- O modelo não é imposto retroativamente: uma assinatura existente só migra
  quando uma mudança de esquema a obrigar.
- `difference` compara um nível de aninhamento. Um parâmetro que seja um
  objeto profundo é reportado inteiro.
- A estimativa de tempo evitado (ACR) usa a mediana das unidades da mesma
  operação que executaram. Uma operação cujas unidades foram todas
  reaproveitadas não tem essa medida, e o relatório diz `unknown`.

## Implicações científicas

Nenhum algoritmo, protocolo ou tolerância muda. Nenhuma chave existente muda, de
modo que nenhuma preparação, grade, pose ou docagem já calculada é invalidada.
O que muda é o que a plataforma consegue **dizer**: um reuso recusado passa a ter
motivo, e um receptor incompatível passa a ser recusado pela dimensão que
difere, em vez de silenciosamente recalculado.

A recusa por `formats` é mais restritiva do que o comportamento anterior, de
propósito: ela impede um reuso parcial.

## Implicações de migração

Aditiva. O descritor é uma chave nova no manifesto da entrada, e `restore_valid`
verifica `key` e `files`, de modo que entradas antigas continuam válidas. Uma
versão anterior da aplicação lê o manifesto e ignora o descritor.

A assinatura do catálogo muda de versão, e as operações derivadas são refeitas
na primeira abertura — trabalho de índice, nunca de ciência.

## Requisitos de validação

| Critério | Verificação |
| --- | --- |
| Determinismo e cobertura dos componentes | `test_receptor_reuse.SignatureModelTests` |
| `difference` nomeia o campo | `test_the_difference_names_the_field_that_diverged` |
| Uma dimensão por recusa | `test_receptor_reuse.ReceptorCompatibilityTests`, um teste por dimensão |
| Motivo de uma recusa de reuso | `test_reuse_decisions`, incluindo o caso que F-11 contava |
| CHR e ACR | `test_reuse_decisions.MetricTests` |
| Chave de etapa inalterada; componentes, diferença e decisão; ledger, CHR e ACR por módulo; migração de impressões digitais e ADMET; preparo de ligantes, estruturas e receptores | `test_module_signatures` |
| Identidades de processamento auditadas | `test_processing_identity` |
| Validação científica | `docs/validation/phase_03_receptor_reuse_2026-11-28/README.md`, com motores reais |

## Integração da PHASE-08

Até a PHASE-08, o modelo era usado pelo receptor e pelo catálogo, mas nenhum
cache de módulo o usava. A integração tem dois níveis.

**Etapa.** `stage_cache.stage_configuration` monta a configuração que
`stage_key` sempre usou, e `configuration_key` a transforma na mesma chave,
byte a byte: nenhuma execução anterior perde o reuso. `stage_components` lê
essa configuração nos sete componentes. Valores com mais de 160 caracteres
viram `sha256:<digest>`; pacotes do runtime viram `package:<nome>`; templates,
`template:<nome>`. Os componentes ficam no JSON da execução
(`cache_components`) e são derivados na tabela `stage_signatures` do catálogo
(migração 4). Ao planejar uma etapa, `pipeline._stage_decision` compara a
chave com a última assinatura registrada da mesma etapa e grava a
`reuse_decision`: `reused_history`, `reuse_disabled`, `no_candidate`,
`no_historical_match` ou `signature_changed`, este com a diferença (até 20
entradas) e a explicação.

**Unidade.** Dentro de uma etapa, cada módulo mantém os próprios checkpoints
(uma impressão digital por molécula, um conjunto de descritores ADMET por
molécula). O `checkpoint_ledger` registra cada unidade num arquivo JSONL do
job (`BIOMOL_CHECKPOINT_LEDGER`), com o resultado (`reused` ou `recomputed`),
o motivo (`no_candidate`, `signature_changed`, `content_changed`,
`reuse_disabled`), o tempo e, para até cinco unidades por módulo, a diferença.
Cada linha é uma única escrita em modo de acréscimo, abaixo de 3,5 KB, para
que workers paralelos não intercalem linhas. O supervisor de jobs resume o
arquivo, a execução guarda o resumo na etapa (`checkpoint_decisions`) e
`reuse_decisions.summary` publica CHR e ACR por módulo, separados das
métricas de etapa. O tempo evitado é estimado pela mediana das unidades que
calcularam no mesmo job; um módulo em que tudo foi reusado o declara
desconhecido.

**Módulos migrados.**

| Módulo | Chave assinada | Entradas anteriores |
| --- | --- | --- |
| Impressões digitais (`molecular_cache`) | `fingerprint`: `kind`, `radius`, `bits`; entrada: SHA-256 do SMILES canônico; RDKit; digest do worker e do parser | Tabela `entries`, lida, verificada pelo SHA-256 e copiada para `signed`; nunca escrita |
| Descritores ADMET (`admet_descriptors`) | `admet_descriptors`: catálogos de alertas, perfil legado; entrada: SHA-256 do SMILES; RDKit; digest do avaliador e de `calculate` | Chave da receita anterior recalculada para o wrapper de cada versão que a gravou (`LEGACY_WRAPPERS`) e copiada sob a assinatura |
| Similaridade e grafos | Componentes da etapa | Não têm cache de unidade |
| Preparo de ligantes (`ligand_cache`) | Chave inalterada; componentes `ligand_preparation`: opções, pH, motores; código e estrutura (SMILES ou digest da pose); Chimera e Open Babel, um digest cada; os oito arquivos do adaptador | Entradas sem componentes continuam reusadas; o reuso registra o sujeito no índice |
| Preparo de estruturas do redocking (`structure_cache`) | Chaves inalteradas; `structure_receptor_preparation` e `structure_ligand_preparation` | Entradas sem componentes continuam reusadas |
| Vina, DOCK6 (compostos e sítio), cargas, minimização, suporte de MD (`calculation_cache`) | Chaves inalteradas; a unidade (composto, receptor, etapa, par) e a receita gravadas na entrada | Entradas anteriores continuam reusadas; não têm unidade gravada, então não explicam uma falha |
| Preparo de receptores (`preparation_cache`) | `receptor_key` inalterada; `receptor_preparation`: receptor, cofatores, pH; fonte e cadeia; ferramentas; implementação, protocolo e templates | Idem |
| Dinâmica molecular e Amber Score (`md_cache`, registrado por `wrappers/dynamics.py`) | Assinatura por par inalterada; componentes `molecular_dynamics`: configurações de execução e a geração do cache de resultados; digest do receptor e identidade do ligante; cada grupo da identidade de software como um digest; o adaptador como implementação | Entradas sem componentes continuam reusadas; não explicam uma falha |
| Respostas do PubChem (`crawlers/pubchem`) | Chave inalterada; componentes `pubchem:<endpoint>`: os parâmetros da consulta (limiar, registros, lista de propriedades) e o identificador perguntado (SMILES, nome ou os CIDs por digest e contagem); `tools` nomeia o serviço | Respostas já obtidas continuam reusadas; uma ilegível ou incompleta é buscada de novo |
| Definições químicas do wwPDB (`structure_selection.component_path`) | Arquivo inalterado (`<cache>/ccd/<código>.cif`); o código do componente é o sujeito | Uma definição retida é reusada e registrada como download evitado |

A receita anterior do ADMET usava o digest do arquivo inteiro do wrapper, de
modo que qualquer edição dele descartava todas as entradas. O digest agora é
o da função de cálculo, e uma edição sem relação com o cálculo não invalida
nada.

Nos caches de preparo as chaves não mudam: os componentes são a leitura da
mesma requisição, como prevê o mapeamento acima. Os caches de arquivos não
sabem dizer se o mesmo composto ou receptor foi preparado com outras
configurações; `checkpoint_ledger.SubjectIndex` guarda, por sujeito, os
componentes da última entrada em `<raiz>/.subjects`. O índice é derivado e
descartável: perdê-lo só transforma `signature_changed` em `no_candidate`.
Os receptores são preparados juntos numa sessão do Chimera; o tempo de um não
é medido, e o tempo evitado é declarado desconhecido.

Vina, DOCK6, cargas, minimizações e o suporte de MD passam todos por
`CalculationCache.restore` e `remember`, e os arquivos que montam as suas
chaves (`vina_batch.py`, `vina_session.py`, `dock6_cache.py`,
`caad/docking.py`) entram nelas como digest direto. Por isso o registro mora no
próprio `CalculationCache`: a última falha antes do cálculo inicia o relógio,
e `remember` registra a unidade. O motivo é decidido quando os metadados são
conhecidos: outra entrada da mesma unidade sob outra chave é
`signature_changed`, com a diferença das receitas (ou dos componentes) quando
ambas as gravaram; o DOCK6 não grava receita, e a diferença fica vazia em vez
de adivinhada. Um cache que registra as próprias unidades desliga esse
registro (`structure_cache`). Consenso e validação de poses não têm cache de
unidade; os componentes da etapa os cobrem.

Um par de dinâmica molecular — a simulação do Amber Score, a unidade mais longa
que a plataforma calcula — é registrado pelo wrapper que o conduz
(`wrappers/dynamics.py`), porque `md_cache.py` e `md_engine.py` entram na
assinatura por par como digest direto e não podem ser editados. O wrapper lê
uma segunda vez, por componente, a mesma requisição que já resume em hash,
declara-a com `CalculationCache.describe` e registra o par depois que o
`remember` conclui: um par que falhou não é checkpoint e não é registrado. O
`describe` guarda os componentes e o sujeito (a identidade do par) na entrada
que o índice escreve, de modo que a próxima falha do mesmo par é explicada pela
configuração, entrada, grupo de ferramentas ou adaptador que mudou. Um candidato
que existia, no índice do projeto ou nas execuções semeadas, e cujo conteúdo não
confere é `content_changed`. Os checkpoints de suporte de uma simulação
(topologia, cargas, cofatores, kernel periódico) são unidades próprias e são
registrados pelo `CalculationCache`; o preparo Amber não grava receita e, como o
DOCK6, não nomeia a diferença. A análise e o consenso de MD não têm cache de
unidade.

**Recuperação.** Uma resposta do PubChem em cache é a resposta do serviço a uma
pergunta, e é a pergunta que a identifica: o endpoint, os parâmetros da consulta
e o identificador perguntado. O código que lê a resposta não faz parte dela, e
por isso `tools` nomeia apenas o serviço e `implementation` fica vazio — a
chave também não os carrega. O sujeito é um tipo de pergunta sobre um
identificador (`fastsimilarity_2d/smiles/cids smiles:CCO`), porque à mesma
molécula se perguntam duas coisas diferentes: um limiar alterado é uma
assinatura alterada da pergunta de similaridade, não da molécula. Os
componentes ficam por sujeito em `<cache>/pubchem/.subjects`, no mesmo
`SubjectIndex` dos caches de preparo. Uma resposta que não pode ser lida, ou
uma resposta de propriedades que não traz todos os CIDs pedidos, é uma falha
(`content_changed`) e é buscada de novo: a regra de completude é a mesma já
aplicada antes de gravar, agora aplicada também na leitura, de modo que uma
resposta incompleta gravada por uma versão anterior não inviabiliza mais todas
as execuções seguintes. ChEMBL, ZINC e os downloads de estruturas não mantêm
cache de resposta e não têm unidade a registrar; as definições químicas do
wwPDB têm, e uma definição retida é registrada como download que esta execução
evitou. A requisição dela não tem parâmetros — é o componente ou nada — então
não há diferença para um motivo nomear.

**Identidades de processamento.** As chaves de etapa carregam
`operation_digest` e `implementation_digest`, e a chave de preparo de ligante
carrega o digest de cada arquivo do adaptador. Qualquer edição nesses arquivos
move essas identidades, e todo resultado anterior deixa de ser reusado, mesmo
que a ciência não mude. A resposta da plataforma é um alias auditado em
`resources/processing_compatibility.json`. A PHASE-08 descobriu que as
PHASE-05 a 07 moveram essas identidades sem alias; as mudanças da PHASE-08
receberam o seu (uma entrada auditada por PR da fase, todas para os valores da
PHASE-07), e `test_processing_identity` passa a comparar as identidades com
um instantâneo revisado, incluindo os arquivos que outras chaves leem
diretamente, sem alias.

**Emenda de 08/12/2026 (#42): o alias afirmava menos do que parecia.** A
revisão das PHASE-04 a 07 não encontrou nenhuma mudança científica — o escopo
das oito identidades movidas se reduz a doze arquivos, e cada mudança neles é
dica de plano de consulta, memoização, cópia rasa de objeto que quem chama
possui, ordem de desenho determinística de uma figura, tradução de seletor
antigo que só atua onde a resolução já falhava, ou o portão de procedência do
ADR-012, cuja recusa significa recalcular com o mesmo código. Mas medir o alias
antes de escrevê-lo mostrou que ele não teria efeito: um alias mapeia o digest
que o código instalado **calcula**, enquanto o resultado grava o literal da
identidade de quem o produziu, e esse literal era comparado cru. Um canônico é
um só, e não pode coincidir com três valores históricos. Duas coisas passaram a
existir: `audited_identity` diz, num lugar só, quando a identidade registrada é
a de hoje por alias auditado, e `stage_configuration`/`_cache_key` aceitam um
`processing_version` usado **apenas** para reproduzir a chave de um resultado de
identidade anterior auditada — todo o resto da chave continua tendo de bater, e
sem alias a etapa é recalculada. A mesma medição achou um problema mais velho:
`compatible_processing_digest` resolve exatamente um salto, e 28 destinos de
alias não eram identidade corrente nem chave, encerrando a cadeia. Quinze foram
religados e as 32 chaves que apontavam para eles foram levadas ao mesmo
canônico; treze ficam, por não haver audit que nomeie a identidade a que
pertencem, ou por um único digest ter sido auditado como duas identidades que
hoje são distintas — o mapa é indexado só pelo digest, não por
`(operação, digest)`. Medido no workspace de referência: 433 das 2.020
identidades gravadas voltam a alcançar a instalada, 149.414 arquivos e
5.727.882.150 B conferidos contra o hash gravado, zero divergências; antes, o
número era zero. Ver
`docs/validation/processing_identities_phases_04_07_2026-12-08`.

**Emenda de 08/12/2026 (#78): um digest pode pertencer a várias operações, e o
mapa indexado só pelo digest não sabia dizer a qual.** Os 1.587 valores que a
#42 deixou sem alcance foram rastreados commit a commit: um worktree para cada
um dos commits de 15/10 a 02/12/2026, com `pathlib.Path.read_bytes`
instrumentado durante a chamada real de `operation_digest`, de modo que a lista
de arquivos é subproduto do digest que o próprio produto calcula. Dos 64
commits, 49 são mensuráveis; os 15 restantes são de outubro e não podem ter
produzido identidade de novembro, porque `operation_digest` ainda não existia ou
o `stage_cache.py` daquele commit não compila. O resultado dividiu o problema em
dois. **356 unidades têm commit de origem** — e 214 delas estão em valores que,
no próprio commit de origem, eram a identidade de várias operações ao mesmo
tempo, porque os fechamentos de import coincidiam; um valor assim não pode
nomear um canônico só no mapa plano, e era essa a causa de doze dos treze
destinos superados que a #42 não conseguiu religar. Daí `operation_aliases`:
indexado por operação e depois por digest, consultado antes do mapa plano, que
não é reescrito. **1.231 unidades não correspondem a commit nenhum**: cada valor
cai estritamente entre dois commits cujos digests para aquela operação são ambos
diferentes — `similarity` ficou em `951d60b4` de 29/10 a 26/11, e o que está
gravado em 08/11 é `0fa9e728`. Foram produzidas por árvores de trabalho que
nunca foram commitadas, o escopo é irrecuperável, e por isso ficam registradas
como origem desconhecida, sem alias: nenhum audit pode dizer se o método mudou
quando o código que rodou não foi gravado.

A revisão dos 356 recuperáveis classificou **três identidades como não
científicas** (`retrieve_pubchem`, `retrieve_structures` e `consensus`) e **oito
como movidas por ciência**: a preparação do receptor passou a sanear a estrutura
antes de o Chimera carregá-la, em 13/11/2026, depois desses resultados, e o
receptor docado hoje não é o de novembro. O caso do consenso é o sutil:
`generate_consensus`, `consensus_model.py` e `consensus_io.py` são idênticos a
hoje byte por byte, e o saneamento entrou no fechamento sem que o consenso o
execute — ele lê tabelas de score, cujos produtores têm identidade e digest de
entrada próprios. Medido no workspace de referência: **688 das 2.020 identidades
gravadas alcançam a instalada, contra 433 antes**, e **631 dessas passam também
o portão de bytes** do produto (`manifest_matches`), com 193.262 arquivos e
7.273.173.430 B conferidos contra o hash gravado. As 57 que o portão recusa
expõem um defeito mais antigo, não um risco do alias: em cada uma, o
`pdb_codes.csv` do resultado foi reescrito cerca de 35 minutos depois de todos
os seus irmãos, por um consumidor a jusante que escreve dentro da pasta de
artefatos de um resultado concluído. Ver
`docs/validation/november_identities_2026-12-08`.

**Emenda de 09/12/2026 (#85): o consumidor identificado, e o alias que a
correção exigiu.** O consumidor a jusante da emenda acima é o
`perform_redocking`, na gravação que reduzia o `pdb_codes.csv` da pasta do
produtor aos pares que sobreviveram à preparação. O rastro que o identificou:
para o mesmo arquivo, na mesma execução, o *stage* e o *batch* registram digests
diferentes, porque um stage re-registra o seu manifesto a cada reuso e passou a
carregar o arquivo truncado. Não era a tabela de RMSD do motor da camada `caad`
— o arquivo em disco não tem coluna `RMSD`.

Corrigir isso mexeu em `wrappers/redocking.py`, que está no fecho de importação
de cinco operações, e moveu as identidades de `redocking`, `prepare_structures`,
`docking_vina`, `docking_dock6` e `consensus`. A classificação é de
**roteamento**: as poses, os RMSD e os pares bem e mal preparados são os mesmos;
o que mudou é onde a tabela do redocking é publicada e que a pasta do produtor
deixa de ser reescrita. As identidades anteriores seguem com contrato
científico, por `audit_2026_12_09_issue_85_producer_index` — na seção
qualificada, porque `09bc2d53` e `cd7d74f2` são compartilhadas por duas
operações cada.

O que a medição obrigou a corrigir junto: 55 alvos de alias (48 no mapa plano, 7
em `consensus`) eram a identidade instalada de uma operação movida e passariam a
apontar para um alvo superado — o defeito do #42, agora um passo obrigatório de
toda mudança de identidade. Nenhuma das 2.020 unidades do workspace de
referência grava diretamente as identidades movidas, mas 55 entradas as
alcançavam.

A ressalva registrada no audit: um resultado antigo adotado por estes aliases
não tem `Target/pdb_codes.csv` na sua própria saída, porque antes essa tabela era
gravada na pasta do produtor. Nenhum consumidor a lê — o único leitor de RMSD
fora do wrapper é `get_better_complex`, num ramo que levanta exceção de imediato.

## Desvios da especificação de referência

| Desvio | Razão |
| --- | --- |
| As cinco assinaturas são mapeadas, não reescritas | Reescrevê-las invalidaria resultados científicos já calculados; a #10 pede mapeamento e documentação das diferenças intencionais, e é isso que está aqui |
| `schema_version` permanece implícito em três delas | Torná-lo explícito mudaria a chave, com o mesmo custo acima |
| O sítio do receptor DOCK6 (esferas e grade) registra o seu reuso, mas não o seu primeiro cálculo | A verificação prévia de `dock6_cache.restore_site` pula o `restore` quando a chave não tem entrada, e é o `restore` que inicia o relógio da unidade. Os dois arquivos desse caminho (`dock6_cache.py` e `caad/docking.py`) têm o digest entrando cru na chave, sem alias possível: corrigir a ordem invalidaria todas as grades DOCK6 já calculadas. Efeito medido: essa unidade entra no `CHR` só com acertos, e os seus segundos evitados ficam desconhecidos — 1 de 24 unidades na validação com motor real da PHASE-08 |
