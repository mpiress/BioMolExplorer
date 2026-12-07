# Inventário das raízes de cache — 05/12/2026

Primeiro passo da [#40](https://github.com/mpiress/BioMolExplorer/issues/40):
onde está cada raiz de cache, o que ela guarda, quem a escreve, quem a lê e
quanto do que ela guarda já existe em outro lugar. Nada foi apagado nem
alterado aqui; este documento existe para que a decisão de remover uma raiz seja
tomada sobre medição, e não sobre leitura de código.

| Medida | Resultado |
| --- | --- |
| Raízes de cache declaradas | **10**, em três lugares: a pasta do projeto, o diretório de cache da execução e o cache de preparação |
| Raízes medidas com dado dentro, pelo caminho que as cria | **10 de 10** |
| Raízes que não duplicam nada | **4** — `project_store`, `result_index`, `view_cache`, `ligand_preparation` |
| Raízes que duplicam conteúdo já endereçado | **3** — `input_views`, `calculation_cache`, `receptor_preparation`/`receptor_store` |
| Raízes cujo custo é perda de reuso, não espaço | **3** — os dois fallbacks por saída e o `molecular_cache` |
| Maior passivo medido | `.input-cache`: **1.995,1 MB para 439,2 MB distintos**, dos quais **294,7 MB já estão no catálogo** |
| Conteúdo do store de checkpoints que já está na saída publicada | **22 de 22 objetos, 33,83 MB** (84% em um único arquivo de grade DOCK6) |
| Arquivos de um receptor preparado, num redocking real | **1,1 MB em quatro inodes distintos**: entrada, `receptor_store`, store de checkpoints e saída publicada |
| Materialização de receptor para o consumidor | **0 bytes extras**, por link rígido — mas vive num diretório temporário, apagado ao fim da execução |

## Método

`scripts/audit_cache_roots.py` declara cada raiz como o código a resolve, mede
entradas, arquivos e bytes, e compara conteúdos por digest: entre os *content
stores*, contra o catálogo e, com `--published`, contra a árvore publicada de
uma execução. Ele só lê: o banco é aberto com `mode=ro` e nenhum
`WorkspaceStore` é construído.

```bash
python scripts/audit_cache_roots.py --project <id> --project-dir <projeto> --output workspace.json
python scripts/audit_cache_roots.py --cache-dir <execução>/cache --content --published <execução>/out --output specimen.json
```

Cada raiz foi medida pelo caminho que a cria, sempre com o ambiente que
`jobs.py` monta para um bloco (`BIOMOL_CACHE_DIR=<raiz>/cache`,
`BIOMOL_PREPARATION_CACHE=<raiz>/cache/ligand-preparation`):

| Raiz | Caminho que a criou |
| --- | --- |
| `input_views`, `result_index` | o workspace real, aberto somente para leitura |
| `calculation_cache`, `ligand_preparation` | a validação com motores reais (`validate_docking.py --prepare-inputs --dock6-mode denovo`) |
| `receptor_preparation` | um redocking real com preparação de complexo (4M0E/1YL, cadeia A, vina) |
| `receptor_store` | o mesmo par pelo motor DOCK6, o único que chama `materialize_receptor` |
| `view_cache` | o projeto pequeno replayado numa cópia, com os dashboards abertos (`benchmark_dashboards.py --projects small --keep`) |
| `molecular_cache` | a cadeia de análise do especime, medida à parte da raiz que a contém |
| `pubchem` | uma consulta de propriedades de dois CIDs, repetida numa segunda saída |
| os dois fallbacks | as mesmas chamadas sem a variável de ambiente correspondente |

Nenhum dado do usuário foi escrito: o banco do workspace é aberto com `mode=ro`,
o redocking lê uma **cópia** de uma estrutura do projeto e tudo o que é criado
fica no diretório temporário da sessão.

`tests/test_cache_root_inventory.py` deriva as raízes do código-fonte em vez de
confiar na lista: um módulo que resolve `BIOMOL_CACHE_DIR`,
`BIOMOL_PREPARATION_CACHE` ou constrói um `ContentStore` tem de aparecer como
dono de uma raiz declarada, ou constar explicitamente como contido em outra.
Esse teste encontrou duas lacunas neste inventário quando ele foi escrito: a
raiz do PubChem, que eu não tinha visto, e `.input-cache`, cujo dono eu havia
atribuído a um módulo inexistente.

Evidência: [workspace.json](workspace.json) (projeto real, somente leitura),
[specimen.json](specimen.json) (a execução com motores reais) e
[receptor.json](receptor.json) (as duas raízes de receptor).

## As dez raízes

| Raiz | Onde | O que guarda | Dono |
| --- | --- | --- | --- |
| `project_store` | `<projeto>/.biomolexplorer/store` | todo resultado publicado, adotado por link: o caminho publicado e o objeto são dois nomes de um inode (ADR-013, #59) | `artifact_manager` |
| `result_index` | `<projeto>/.biomolexplorer/cache/result-index` | índices de tabela, refeitos quando necessários | `result_catalog` |
| `view_cache` | `<projeto>/.biomolexplorer/cache/views` | visões renderizadas, chaveadas pelo conteúdo da fonte (PHASE-06) | `view_cache` |
| `input_views` | `<projeto>/.input-cache` | visões de entrada materializadas e seleções de grafo | `pipeline` |
| `receptor_preparation` | `<cache>/preparation/receptors` | receptores preparados, uma entrada por chave, com manifesto | `preparation_cache` |
| `receptor_store` | `<cache>/store` | os bytes de onde o receptor preparado é materializado (PHASE-03) | `preparation_cache` |
| `ligand_preparation` | `BIOMOL_PREPARATION_CACHE` | ligantes preparados e o índice derivado `.subjects` | `ligand_cache` |
| `calculation_cache` | `<preparação>/../calculations` | checkpoints de unidade de todos os módulos, com `index.sqlite3`, travas, um *content store* e as definições químicas em `ccd` | `calculation_cache` |
| `molecular_cache` | `<cache>/calculations/molecular` | quadros de descritores de um único chamador, em layout próprio | `molecular_cache` |
| `pubchem` | `<cache>/pubchem` | respostas do PubChem e o índice `.subjects` | `crawlers.pubchem` |

São **três** *content stores* com a mesma implementação em lugares diferentes
(`project_store`, `receptor_store` e o store interno do `calculation_cache`) e
**dois** fallbacks que trocam a raiz compartilhada por uma cópia por saída:
`<saída>/.calculation-cache`, quando `BIOMOL_PREPARATION_CACHE` não está
definida, e `<saída>/cache` do PubChem, quando `BIOMOL_CACHE_DIR` não está.

## O que existe hoje no workspace real

| Raiz | Presente | Medido |
| --- | --- | --- |
| `input_views` | sim | 73.375 arquivos, 153 pastas, 1.995,1 MB |
| `result_index` | sim | 14 arquivos, 21,9 MB |
| as outras oito | **não** | — |

O catálogo do projeto grande conhece 34.271 conteúdos, e **nenhuma raiz de
unidade existe ali**: elas nascem com execuções das versões novas, e esse
projeto não executou nada desde a migração. Os três projetos excluídos não têm
nem a pasta `.biomolexplorer`.

Uma exceção a essa explicação, verificada em 06/12 e registrada na emenda do
fim deste documento: o `project_store` **não nascia com uma execução nova**.
Isso era decisão do ADR-003, não ausência de execuções — e deixou de valer em
07/12/2026 com a #59, como diz a última emenda.

Isso muda o enunciado da issue. A redundância a tratar é **estrutural** —
caminhos de código e layouts que guardam a mesma coisa duas vezes —, não um
passivo de bytes a recuperar no workspace do usuário. O risco de remover é
menor do que o relatório da PHASE-08 sugeria, e a prova tem de vir de um
especime que crie as raízes, que é o que foi feito aqui.

## Duplicação medida

**O store de checkpoints guarda o que a execução já publicou.** Na execução do
especime, os 22 objetos do store (33,92 MB) correspondem, byte a byte, a 22 dos
95 conteúdos distintos da árvore publicada: 33,83 MB em duplicidade. Um único
arquivo responde por 28,57 MB — a grade `gridbox/binding_site.nrg` do DOCK6, que
aparece em **duas** pastas de execução e mais uma vez no store, três cópias dos
mesmos bytes numa só execução. Nenhum desses objetos é conhecido pelo catálogo,
porque o store de checkpoints é alheio a ele.

Isso não quer dizer que o store seja desperdício: ele é o que sobrevive quando
as pastas de execução são limpas, e é dele que vem o reuso entre execuções. Diz
que ele guarda **cópia** onde poderia guardar **referência**, como a
materialização de receptores já faz.

**A entrada de receptor duplica o store de receptores** (medido pela API de
preparação, com arquivos reais). Para um receptor:

| Lugar | Arquivos | Bytes |
| --- | ---: | ---: |
| Pasta preparada (origem) | 4 | 1.051.872 |
| `preparation/receptors/<chave>` | 4 + manifesto | 1.052.107 |
| `store` | 2 | 825.871 |
| Consumidor materializado | 2 links rígidos | **0 adicionais** |

Dos 1.052.107 B da entrada, **825.871 B (78,5%) já estão no store** — os dois
arquivos que o store guarda (`.dockprep.mol2` e `.noH.pdb`). A entrada guarda
ainda o `.pdbqt` e o `.preparation.json`, que o store não tem, e o manifesto com
um digest por arquivo. O manifesto é justamente o que torna a correção possível:
a entrada já sabe o digest de cada arquivo que guarda.

**No caminho da aplicação, a entrada de receptor duplica o store de
checkpoints.** Um redocking real com preparação de complexo (4M0E, ligante 1YL,
cadeia A, motor vina, `prepare_complex=True`) criou as raízes pelo caminho que a
aplicação usa: **307,9 s** na execução frio e **0,2 s** na morna, com reuso no
nível do par (`redocking-pair` e `chemical-components` com `reused` no ledger).

| Raiz | Medido | Já existe em outro lugar |
| --- | --- | --- |
| `receptor_preparation` | 1 chave, 6 arquivos, 1.516.597 B | **1.513.498 B em 4 conteúdos (99,8%)** também estão no store do `calculation_cache` |
| `calculation_cache` | 14 objetos, 2.926.465 B | **2.819.428 B em 14 de 16 conteúdos** da árvore publicada |
| `receptor_store` (`<cache>/store`) | **não foi criada** | — |

Dois fatos novos saem disso. O primeiro é que a entrada de receptor e o store de
checkpoints guardam os mesmos bytes: a duplicação não é entre a entrada e um
store de receptores, é entre a entrada e o checkpoint da unidade que a produziu.
O segundo é que `receptor_store` não aparece numa execução vina: o único
chamador de `materialize_receptor` é `redocking_dock6`, logo essa raiz só existe
quando há um redocking DOCK6 — que é o que a execução seguinte mediu.

**O caminho DOCK6 cria a quarta cópia.** O mesmo par, com a preparação de
receptor já em cache (`structure_preparation` com `reused` no ledger), rodou em
**310,6 s** e criou `<cache>/store`:

| Raiz | Medido | Já existe em outro lugar |
| --- | --- | --- |
| `receptor_store` | 1 entrada, 2 objetos, 1.112.735 B | **os 2 objetos (1.112.735 B)** estão também no store do `calculation_cache` e na árvore publicada |
| `receptor_preparation` | 1 chave, 6 arquivos, 1.516.597 B | 1.513.498 B em 4 conteúdos, como acima |
| `calculation_cache` | 19 objetos, 2.968.047 B | 2.838.251 B em 18 de 19 conteúdos da árvore publicada |

Medido por inode, os dois arquivos do receptor (783.086 B e 329.649 B,
1.112.735 B somados) existem como **quatro inodes distintos, cada um com uma só
ligação**: a entrada de preparação, o `receptor_store`, o store de checkpoints e
a saída publicada. São 3,3 MB por chave de receptor onde 1,1 MB bastaria, numa
execução de um único par.

**A materialização por link rígido existe, e é transitória.** `materialize_receptor`
entrega os arquivos em `stage/'receptor'`, dentro de um `TemporaryDirectory` que
o `redocking_dock6` apaga ao fim da execução. Enquanto existe, custa 0 bytes —
medido por inode na prova pela API, e é o que eliminou as 36 a 37 cópias
idênticas que a F-06 havia medido. O que sobra em disco depois são as quatro
cópias acima, nenhuma delas ligada às outras. A técnica para não duplicar já
está na árvore; ela é usada justamente no lugar que não persiste.

Evidência: [redock.json](redock.json) (vina) e
[redock_dock6.json](redock_dock6.json) (DOCK6).

## O maior passivo medido: `.input-cache`

Essa é a raiz com mais bytes em jogo, e a medição por conteúdo responde às duas
perguntas que faltavam:

| Medida | Valor |
| --- | --- |
| Total na raiz | 73.375 arquivos, 153 entradas, **1.995,1 MB** |
| Conteúdos distintos | 10.720, **439,2 MB** |
| Repetição interna | **78,0% dos bytes** são cópias do mesmo conteúdo dentro da própria raiz |
| Conteúdos que o catálogo já conhece | **10.609 de 10.720 (294,7 MB)**, 67,1% dos bytes distintos |

Ou seja: de 1.995,1 MB, só 439,2 MB são conteúdo distinto, e dois terços desse
conteúdo distinto o catálogo já endereça por digest. Uma materialização por link
rígido a partir do conteúdo que já existe reduziria a raiz a uma ordem de
grandeza menor, sem mover nenhuma chave de cache — é a mesma correção da
materialização de receptor, aplicada ao caminho de entrada. Os 111 conteúdos
restantes (144,6 MB) são entradas que o catálogo não conhece, e continuam
precisando de bytes próprios.

Evidência: [input_cache.json](input_cache.json).

## As raízes que ainda não tinham dado dentro

**`view_cache` não duplica nada.** Com o projeto pequeno replayado numa cópia e
os dashboards abertos pelo caminho da aplicação (`benchmark_dashboards.py
--projects small --keep`, que chama `graph_png`), a raiz nasceu com **1 entrada
de 516.750 B**. Nenhum dos seus bytes está no catálogo (137 conteúdos) nem em
qualquer *content store*: a visão renderizada é conteúdo derivado que não existe
em outro lugar. Na mesma cópia, `result_index` ficou com **2 arquivos e 41,9 MB**,
também sem interseção — índices refeitos sob demanda, não cópias.

**`molecular_cache` tem layout próprio e não duplica.** Na cadeia de análise do
especime a raiz ficou com **53.248 B**, e o `calculation_cache` que a contém com
**81.920 B** medidos à parte dela — sem nenhum conteúdo em comum. Ela não é um
passivo de bytes; é um segundo mecanismo de cache fazendo o trabalho que o
`calculation_cache` faz com assinatura e registro no ledger. Essa medição também
corrigiu o próprio script: antes da correção de aninhamento, a raiz contida era
contada duas vezes e aparecia como 53.248 B "duplicados" de si mesmos.

**`pubchem` reutiliza entre saídas quando a raiz é compartilhada, e não
reutiliza quando não é.** Uma consulta de propriedades de dois CIDs deixa a raiz
com **3 arquivos e 629 B**: a resposta (186 B), o índice `.subjects` e a trava
de taxa. Uma segunda saída, com `BIOMOL_CACHE_DIR` definida, registrou `reused`
no ledger e a raiz **não cresceu**.

**Os dois fallbacks por saída custam reuso, não bytes.** Sem a variável de
ambiente, cada saída ganha a sua própria raiz com os mesmos conteúdos:

| Fallback | Raiz | Por saída | O que se perde |
| --- | --- | --- | --- |
| `<saída>/cache` (PubChem) | uma por saída | 3 arquivos, 629 B | uma requisição de rede por saída: duas saídas, dois `no_candidate` no ledger |
| `<saída>/.calculation-cache` | uma por saída | 2 arquivos, 68.091 B (objeto de 10.747 B + `index.sqlite3` de 57.344 B) | o reuso: a segunda saída registrou `no_candidate` e recomputou uma unidade idêntica, com o mesmo digest `b3da26fe…` guardado nas duas raízes |

O custo em bytes é desprezível; o custo real é que a unidade é recalculada e a
requisição é refeita. Isso move o tratamento dos fallbacks de "duplicação de
armazenamento" para "perda de reuso", que é o enunciado correto deles.

Medido de passagem nesse mesmo caminho: `CalculationCache.restore` entrega o
arquivo ao consumidor por **cópia** (inode distinto, uma ligação), enquanto
`ContentStore.materialize` entrega por link rígido. É a mesma assimetria da
correção 2 abaixo, vista do outro lado.

Evidência: [views.json](views.json), [pubchem.json](pubchem.json) e
[fallback.json](fallback.json).

## O que o inventário conclui

As dez raízes estão medidas, cada uma pelo caminho que a aplicação usa para
criá-la. O resultado separa-as em três grupos, e é essa separação, não a
contagem de raízes, que decide o que remover.

**Raízes que não duplicam nada** (4): `view_cache` e `result_index` guardam
conteúdo derivado que não existe em nenhum outro lugar; `project_store` é o
endereçamento por conteúdo em si — e desde a #59 não duplica nada por
construção, não por estar vazio, porque cada objeto é um nome do resultado
publicado (ver a emenda de 07/12/2026); `ligand_preparation` mediu 1 conteúdo em
comum com um store, de 0 B. Remover qualquer uma delas custaria recomputação sem
devolver bytes.

**Raízes que duplicam conteúdo já endereçado** (3), em ordem de bytes:

| Raiz | Duplicação medida | Correção |
| --- | --- | --- |
| `input_views` | 1.995,1 MB para 439,2 MB distintos, dos quais 294,7 MB o catálogo já conhece | materializar por link rígido a partir do conteúdo conhecido |
| `calculation_cache` | 33,83 MB numa execução de validação, 2,84 MB numa de redocking, sempre bytes que a saída publicada também tem | publicar por link rígido quando a origem está no mesmo sistema de arquivos |
| `receptor_preparation` + `receptor_store` | 1,1 MB por chave de receptor em quatro inodes distintos | ligar a entrada ao store pelo digest que o manifesto já grava |

**Raízes cujo problema é reuso, não espaço** (3): os dois fallbacks por saída
(`<saída>/.calculation-cache` e `<saída>/cache`) e o `molecular_cache`. Os
fallbacks custam uma recomputação e uma requisição de rede por saída; o
`molecular_cache` custa um layout paralelo ao que o `calculation_cache` já faz
com assinatura e registro.

### Correções em ordem de retorno

As três primeiras não mudam nenhuma computação: nem assinatura, nem parâmetro,
nem o que qualquer consumidor lê. Elas **movem**, ainda assim, a identidade de
processamento das operações cujo fecho de importação inclui o módulo editado —
veja a emenda abaixo —, e por isso cada uma precisa de alias auditado para não
recalcular o que já está calculado.

1. `input_views` materializa por link rígido o conteúdo que o catálogo já tem.
   Medido: 1.995,1 MB caem para a ordem de 144,6 MB de bytes próprios mais os
   links, no projeto real, sem recomputar nada. É a correção com mais bytes em
   jogo, e de longe.
   *Implementada em 06/12/2026, com uma diferença declarada: os links apontam
   para um store dentro do próprio `.input-cache`, não para o do catálogo, o que
   realiza 439,2 MB em vez de 144,6 MB. O porquê e a medição estão na seção
   [de 06/12](#correção-de-06122026-a-visão-de-entrada-referencia-o-store).*
2. O store de checkpoints publica por link rígido quando a origem está no mesmo
   sistema de arquivos, como `ContentStore.materialize` já faz no outro sentido.
   Medido: até 33,83 MB numa execução de validação, 28,57 MB deles numa única
   grade do DOCK6 que existia em três cópias.
   *Implementada e **revertida** em 06/12/2026: a medição mostrou que não
   funciona nesse ponto, e que uma versão funcional invalidaria todos os
   checkpoints do DOCK6. Veja a
   [emenda de 06/12](#emenda-de-06122026-a-correção-nº-2-não-se-sustenta-como-enunciada).
   **Implementada em 07/12/2026**, na publicação em vez do restore ou da
   exportação: recupera os 33.826.911 B medidos, ao byte, e sem invalidar um
   checkpoint só — a troca que a emenda descrevia não era a troca. Veja
   [a correção nº 2 no momento certo](../checkpoint_inode_2026-12-07/README.md).*
3. A entrada de receptor liga os seus arquivos ao store, ou o referencia pelo
   digest que o manifesto já grava. Medido: 1,1 MB por chave de receptor, com
   `receptor_store` deixando de ser uma cópia separada.

Duas decisões vão além de armazenamento, e por isso são separadas: fazer os dois
fallbacks por saída caírem numa raiz compartilhada do usuário em vez de uma
cópia por saída, e absorver o `molecular_cache` pelo `calculation_cache`. Essas
mudam **onde a chave procura**, não só onde os bytes ficam.

Nada foi removido nem alterado por este inventário. A remoção de qualquer raiz
acontece só a pedido explícito, e com estes números como base.

## Emenda de 05/12/2026: o que "não move chave de cache" queria dizer

A primeira versão deste documento afirmou que as três correções de duplicação
**não movem nenhuma chave de cache**. A implementação da terceira mostrou que a
afirmação está errada como enunciada, e o guarda
`tests/test_processing_identity.py` foi quem a derrubou.

O que é verdade: nenhuma das três muda assinatura, parâmetro, implementação
científica ou o que qualquer consumidor lê. O que eu não havia considerado é que
`operation_digest` hasheia **os bytes de todo módulo no fecho de importação da
operação**. Editar `preparation_cache.py` — ainda que só para trocar cópia por
link — moveu a identidade de cinco operações: `prepare_structures`,
`redocking`, `docking_vina`, `docking_dock6` e `consensus`.

Logo cada uma dessas correções exige um alias auditado em
`resources/processing_compatibility.json`, exatamente como as duas decisões
"maiores". A diferença entre os dois grupos permanece real, mas é outra: nas
três primeiras o alias é *routing-only* (os bytes mudam de lugar e a computação
não muda, então o alias é uma afirmação verificável), enquanto nas duas últimas
a própria chave passa a procurar em outro lugar, e o alias carrega uma decisão
sobre reuso.

O alias desta primeira implementação é `audit_2026_12_05_issue_40_receptor_entry`.

### Resultado medido da correção da entrada de receptor

O mesmo par (4M0E/1YL, cadeia A), com cache novo, nos dois motores:

| Raiz | Antes | Depois |
| --- | ---: | ---: |
| `receptor_preparation` | 1.516.597 B próprios | 1.516.597 B, **1.513.498 B compartilhados** |
| `receptor_store` | 1.112.735 B próprios | 1.513.498 B, **1.513.498 B compartilhados** |
| As duas juntas, em disco | **2.629.332 B** | **1.516.597 B** |
| Todo o cache da execução, em disco | **5.597.379 B** | **4.484.644 B** |

São **1.112.735 B a menos por chave de receptor, 42,3% nas duas raízes e 19,9%
do cache inteiro da execução**, com `nlink=2` em cada arquivo da entrada e tempo
inalterado: vina frio 313,0 s contra 307,9 s, morno 0,2 s nas duas, DOCK6
316,7 s contra 310,6 s — todas dentro da variação entre repetições. A entrada
deixou de ser uma das quatro cópias: restam três, e as duas próximas correções
tratam das outras duas.

Evidência: [receptor_entry_fix.json](receptor_entry_fix.json).

Essa medição também corrigiu o script: `measure` somava bytes por nome, contando
duas vezes um inode compartilhado — isto é, não saberia mostrar a economia que a
correção produz. Agora reporta `bytes_on_disk` (cada inode uma vez) e
`bytes_shared_outside` (os bytes cujo inode tem mais nomes do que esta raiz
guarda), que é onde a correção aparece.

## Correção de 06/12/2026: a visão de entrada referencia o store

A segunda correção, e a de maior retorno. Uma estrutura selecionada era copiada
para **uma visão por combinação** que a usa: o inventário mediu 1.995,1 MB de
`.input-cache` sobre 439,2 MB de conteúdo distinto. Agora os bytes entram uma
vez num store de conteúdo e cada visão é um link rígido para o objeto
somente-leitura.

O store fica **dentro do próprio `.input-cache`**, não no store de artefatos do
projeto. Isso foi uma decisão, não uma conveniência: `clear_results`,
`lifecycle` e `project_archive` já tratam `.input-cache` como uma unidade
removível, e referenciar objetos do store do catálogo a partir de algo que o
catálogo não conhece faria a classe `orphaned_objects` apagá-los. A consequência
está declarada: a correção realiza a desduplicação **dentro** da raiz (1.995,1 MB
para 439,2 MB, 78,0% menos), e os 294,7 MB que o catálogo também tem continuam
sendo uma decisão separada, que exige registrar as visões no catálogo.

O inventário passa a ter **onze raízes**: `input_objects`
(`<projeto>/.input-cache/.store`) é declarada com dono `pipeline`.

### A pergunta que decidia a correção

Os motores escrevem dentro da árvore de entrada — `fileHandling` do redocking
recebe o próprio caminho de entrada como saída. Um link rígido para um objeto
0444 entrega ao motor um input que ele não pode sobrescrever, então a correção
só é possível se nenhum motor reescrever um arquivo materializado.

Medido, não inferido: um redocking real com preparação de complexo (Chimera,
obabel, Vina) contra uma entrada 0444 com `nlink=2` **completou em 306,9 s**, e
a estrutura saiu byte a byte idêntica, com o link intacto. Tudo que o motor
escreveu foi arquivo novo em `Prepared/`. O `pdb_codes.csv`, que o wrapper
reescreve, é escrito pela fusão de metadados do próprio pipeline e nunca é um
link — continua sendo arquivo próprio e gravável do bloco.

### Resultado medido

Pelo caminho real do código (`PipelineService._materialize_inputs`), a mesma
seleção materializada em oito combinações, com `BIOMOL_REUSE_RESULTS=0` como o
comportamento anterior byte a byte:

| Medida | Antes | Depois |
| --- | ---: | ---: |
| `.input-cache` em disco | **25.443.608 B** | **3.181.305 B** |
| Inodes | 80 | 24 |
| Bytes que as visões declaram | 25.443.608 B | 25.443.608 B |
| Bytes próprios das visões | 25.443.608 B | **976 B** |
| `input_objects` | — | 3.180.329 B, 8 objetos |

São **87,5% menos em disco** com oito combinações; o fator cresce com quantas
combinações compartilham a mesma estrutura. Os 976 B próprios que restam são as
tabelas que cada bloco escreve.

A medição não pôde ser refeita sobre o cache real: os 1.995,1 MB medidos em
05/12 não estão mais em disco — o `.input-cache` daquele projeto tem hoje 16
arquivos. O efeito sobre aquela medição, ainda assim, é determinado por ela: a
raiz passa a guardar uma cópia de cada conteúdo distinto, isto é, os 439,2 MB
que a mesma execução mediu.

### O que a limpeza passou a dizer

Apagar um link rígido não libera byte algum enquanto o objeto existe. A simulação
de limpeza prometia o tamanho do arquivo, o que seria uma promessa falsa, então
`lifecycle` passou a relatar **os bytes que a remoção de fato libera**: zero para
um nome que compartilha o inode, e o tamanho para o último nome. Um objeto do
store é reclamável exatamente quando nenhuma visão o referencia — a contagem de
links é a única referência que uma visão deixa, e isso dispensa um segundo lugar
para guardá-la. Apagar a visão derruba o link; o objeto entra na simulação
seguinte.

A curadoria de redocking, que já apagava "cópias verificadas no cache de entrada
descartável", passou a remover o objeto junto com o último link que o
referenciava: nada guarda cópia de um complexo que o dono mandou excluir. O
rollback dessa operação restaura o modo junto com os bytes, então um objeto
restaurado volta somente-leitura — o guarda do inventário foi quem lembrou que
`redocking_curation` passou a alcançar uma raiz de outro dono, e ela está
declarada como leitora de `input_objects`.

Alias auditado: `audit_2026_12_06_issue_40_input_views`. Moveu-se apenas
`implementation_digest`, que hasheia `pipeline.py`; nenhuma identidade de
operação mudou.

Evidência: [input_views_fix.json](input_views_fix.json).

## Emenda de 06/12/2026: a correção nº 2 não se sustenta como enunciada

A terceira correção da lista — "o store de checkpoints publica por link rígido
quando a origem está no mesmo sistema de arquivos" — foi implementada, medida e
**revertida**. Nada dela está na árvore. O que segue é o que a medição mostrou,
porque uma proposta derrubada por medição vale mais registrada que esquecida.

### O que foi tentado

`CalculationCache.restore` ganhou um modo opcional, com `isolated` como padrão
para os vinte chamadores existentes, e `Dock6Checkpoints.restore_site` pediu
`shared`, para que o site restaurado (surface, showbox, gridbox) fosse link
rígido para os objetos somente-leitura.

### O que a medição deu

A validação real (`scripts/validate_docking.py --dock6-mode denovo`, com
`BIOMOL_PREPARATION_CACHE` definido para que as duas execuções DOCK6 de uma
invocação compartilhem um só store) reproduziu a base exatamente como este
inventário mediu: 22 objetos, 33.826.719 B, e a grade de 28.572.688 B em três
inodes. Com a correção:

| Medida | Antes | Depois |
| --- | ---: | ---: |
| Bytes do site em disco | 102.762.391 B | 102.762.381 B |
| Validação e cache inteiros, em disco | 107.028.828 B | 107.028.792 B |
| Arquivos do site ligados ao store | 0 | **0** |
| Modo da grade exportada | `-rw-------` | **`-r--r--r--`** |

Trinta e seis bytes em 107 MB: ruído. Nenhum arquivo ficou ligado ao store. O
único efeito duradouro foi o modo da grade exportada virar somente-leitura — um
resultado publicado que ninguém pediu para congelar.

### Por que não funciona nesse ponto

O DOCK6 trabalha num diretório de runtime (`tempfile.mkdtemp` em `/tmp`) e
exporta com `shutil.copytree(base_output_path, export_path)` antes de apagá-lo.
`Dock6Checkpoints` recebe o caminho de **runtime**, então o link é criado lá e
morre com o diretório — exatamente como o link transitório de
`materialize_receptor` que este inventário já havia descrito. O que persiste na
pasta da execução é um `copy2` desse link, e é daí que vem o 0444 herdado.

Ou seja: a duplicação que persiste é entre o objeto do store e a **cópia
exportada**, e quem faz a exportação é o wrapper do motor, não o cache.

### O que uma versão funcional custaria

Ligar no lado da exportação significa editar `caad/docking.py`, que é hasheado
direto nas chaves de checkpoint do DOCK6 (`RAW_KEYED` em
`tests/test_processing_identity.py`) e também em `Dock6Checkpoints.adapter` e
`site_adapter`. Para essas chaves **não existe alias auditado**: editar esse
arquivo invalida todo site e todo composto já calculado no DOCK6, por projeto.
O `dock6_cache.py` tem o mesmo custo, porque hasheia o próprio arquivo no
adapter.

A troca, então, é 28,57 MB por execução dessa forma contra recalcular todos os
checkpoints DOCK6 do workspace. Isso é decisão do dono, não detalhe de
armazenamento — e por isso está aqui como decisão, não como correção aplicada.

### Uma afirmação minha que a verificação derrubou

A primeira versão desta seção dizia que restava um caminho limpo: ligar os
**dois stores imutáveis**, porque os 22 objetos do store de checkpoints seriam
conteúdo que o store de artefatos do projeto também guarda. **É falso.** Este
inventário mediu a sobreposição contra a **árvore publicada**, não contra aquele
store, e registrou `objects_known_to_catalog: 0`. Eu li a minha própria medição
errado.

Verificado direto, somente leitura, no workspace real:

| Medida | Valor |
| --- | ---: |
| `content_objects` no catálogo | 34.762 |
| …com `storage_ref` | **0** |
| …com `size` | **0** |
| `artifact_instances` | 417.449 |
| Projetos com pasta `.biomolexplorer/store` | **0 de 3** |

O store de artefatos do projeto **nunca é populado por uma execução normal**.
`ArtifactManager.register`, o passo que põe os bytes publicados sob gestão e
preenche `storage_ref` e `size`, é chamado apenas por
`legacy_index.index_project` e pelos testes. Nada quebra porque
`ArtifactManager.resolve` cai no caminho de origem do artefato quando o store
não tem o objeto, verificando o digest lá.

Para a #40, a consequência é direta: a duplicação do store de checkpoints é com
saídas de job **mutáveis** nas pastas de execução, e nada mais — o caso que o
invariante do módulo recusa e que o experimento acima refutou. Não existe um
segundo store imutável para ligar.

### E não é lacuna: é decisão registrada cujo destino se perdeu

Eu também cheguei a escrever aqui que o store nunca populado parecia uma
chamada que faltou no caminho de execução. Investigado, é o contrário de uma
lacuna. O ADR-003, em Compromissos, diz:

> **Resultados publicados continuam nas pastas das execuções.** Nesta fase o
> armazenamento gerenciado contém os checkpoints de cálculo e o que o
> gerenciador registra explicitamente. Trazer todo resultado publicado para o
> armazenamento duplicaria bytes num sistema sem reflink; fazê-lo por link
> exige provar que todo consumidor é somente-leitura, o que a própria #9
> condiciona. A decisão fica para ADR-010 (PHASE-07), com a retenção.

O `register` está fora do caminho de execução **de propósito**, com o motivo
escrito. O que de fato aconteceu é outra coisa: o ADR-010 foi escrito e aceito
em 04/12/2026 e **não trata disso** — ele cobre classes de retenção, a limpeza
em dois passos e a purga de projetos excluídos. O destino do adiamento veio e
passou. A decisão está aberta e sem dono.

Verificado numa execução nova, no código mesclado (um pipeline real
`import_results` → `fingerprints` via `PipelineService`, em workspace
temporário):

| Medida | Valor |
| --- | ---: |
| `artifact_instances` | 1 |
| `content_objects` | 1 |
| …com `size` | 1 |
| …com `storage_ref` | **0** |
| Pasta do store criada | **não** |

Identidade e tamanho gravados (PHASE-01), bytes não postos sob gestão
(PHASE-02), exatamente como o ADR-003 se comprometeu. De passagem, isso explica
os `size` nulos do workspace real: são efeito do backfill da migração, não do
código de hoje — uma execução nova preenche o `size`.

O que hoje se sabe de novo sobre essa decisão aberta: o ADR-003 condicionou a
rota por link a **provar que todo consumidor é somente-leitura**, e duas
medições da #40 falam disso. Um redocking real completou contra uma entrada
0444 ligada por hardlink, com a estrutura byte a byte idêntica; e o caminho de
exportação do DOCK6 copia de um diretório de runtime, onde um link é
transitório. A condição é testável consumidor por consumidor, e o caso DOCK6
carrega o custo de chave crua que o próprio relatório da PHASE-08 já havia
registrado para esses mesmos arquivos.

Evidência: [checkpoint_store_attempt.json](checkpoint_store_attempt.json).

## Emenda de 07/12/2026: a decisão aberta foi tomada, e a raiz existe

A seção acima termina dizendo que o `project_store` nunca é populado por uma
execução normal, que isso é decisão registrada do ADR-003 e que *o destino do
adiamento veio e passou — a decisão está aberta e sem dono*. Ela tem dono desde
04/12/2026, na [ADR-013](../../adr/0013-published-result-management.md), e está
implementada desde a [#59](https://github.com/mpiress/BioMolExplorer/issues/59).
O que este documento mediu segue verdadeiro para a data em que foi medido; o que
deixa de valer é a frase no presente.

A rota escolhida é a que o ADR-003 condicionava: **por link**, não por cópia. A
condição que ele exigia — provar que todo consumidor é somente-leitura — foi
verificada consumidor por consumidor, e os 26 `copy2` e quatro `copytree` cuja
origem pode ser um resultado adotado passaram por `storage.copy_out`, que
devolve um arquivo gravável. A medida está na
[validação da publicação](../published_result_adoption_2026-12-06/README.md),
com uma redocagem real completa.

O que muda neste inventário:

| Afirmação deste documento | Como fica |
| --- | --- |
| `project_store` não nasce com uma execução nova | nasce: toda execução bem-sucedida adota o que publicou |
| A raiz "não duplica nada" | continua, mas por construção e não por estar vazia |
| Escritores: `result_transactions`, `artifact_manager` | mais `pipeline` e `store_adoption` |
| `content_objects` com `storage_ref`: 0 de 34.762 | uma execução nova preenche; os resultados já em disco, pela migração |

Medido com a entrada corrigida, sobre o projeto de 2,0 GB de uma cópia do
workspace real depois da migração dos seus resultados:

| Medida | Valor |
| --- | ---: |
| `project_store` presente | **sim** |
| Objetos | 128 |
| Objetos que o catálogo conhece | **128 de 128** |
| Bytes da raiz | 627.992.012 |
| `bytes_shared_outside` | **627.992.012** |

`bytes_shared_outside` igual ao total é a afirmação inteira: cada byte da raiz
tem um nome fora dela. Ela não guarda uma cópia de nada — é o segundo nome do
resultado publicado.

Evidência: [a migração sobre uma cópia](../result_adoption_migration_2026-12-07/README.md).

## Emenda de 07/12/2026: a correção nº 2, na publicação

A emenda anterior fecha dizendo que ligar no lado da exportação exigiria editar
`caad/docking.py` e que *a troca é 28,57 MB por execução dessa forma contra
recalcular todos os checkpoints DOCK6 do workspace — decisão do dono*.

Essa não era a troca. Ligar na **exportação** continua sendo cedo: a exportação
copia a árvore inteira do runtime — 152 arquivos e 95 conteúdos nesta validação,
dos quais só 22 estão no store — e congelaria arquivos que ninguém decidiu que
são resultado, que é o mesmo defeito da tentativa revertida, em escala maior.

O ponto certo é a **publicação**, onde o arquivo passa a ser um resultado e a
ADR-013 já o torna somente-leitura. `ContentStore.adopt` passou a aceitar stores
doadores e a adoção empresta o inode do cache em vez de criar uma segunda cópia
dele.

| Medida | Valor |
| --- | ---: |
| Bytes recuperados | **33.826.911 B**, ao byte da duplicação medida |
| Inodes que deixam de existir | 22 |
| Identidades de processamento movidas | 15, **todas com alias auditado** |
| Chaves de checkpoint invalidadas | **0** |
| Custo em tempo, 152 arquivos adotados | 1,36 s → 1,58 s |

Nenhum arquivo de chave crua foi tocado, o que era o único custo em jogo.

Evidência: [checkpoint_inode_2026-12-07](../checkpoint_inode_2026-12-07/README.md).

## Emenda de 07/12/2026: o projeto vivo, e por que nenhuma raiz é removida

Este inventário mediu as raízes nos projetos da pasta padrão do workspace. O
projeto **vivo** do workspace de referência fica fora dela (um projeto pode ter
pasta própria, registrada em `project_locations`), e medi-lo muda a escala da
conclusão em vez de o contradizer.

| Parte do projeto vivo | Em disco (`du`, GiB) |
| --- | ---: |
| `.history/snapshots` | **198** |
| `.history/run-stages` | 9,1 |
| `runs` | 8,3 |
| `.history/blobs` | 2,8 |
| `.input-cache` | 2,1 |
| `.biomolexplorer/cache/result-index` | 0,02 (21 MB) |
| `.input-cache/.calculation-cache` | 0,02 (20 MB, 37 arquivos) |
| Total | **220** |

As raízes de cache que existem nele somam **41 MB — 0,019% do projeto**. As
outras raízes declaradas aqui (`preparation/receptors`, `store`,
`ligand-preparation`, `calculations`, `molecular`, `pubchem`, o store do
projeto) **não existem** nesse projeto.

Essa é a razão, em número, de nenhuma raiz científica ser removida: a única com
conteúdo derivado é `cache/result-index` (índices refeitos sob demanda, classe
`derived_views`), e remover qualquer uma das outras recomputaria trabalho
científico válido para devolver um décimo de milésimo do projeto. O passivo real
é o histórico, e ele já tem comando próprio desde a #41.

Uma duplicação que esta medição encontrou e o inventário original não alcançava,
porque está nas pastas das execuções e não numa raiz declarada: os caches de
PubChem dos projetos excluídos são **8 cópias**, uma por saída, com
**23.053.176 B duplicados** em 6.785 arquivos e 1.480 conteúdos presentes em
mais de uma raiz. É a primeira medida real do fallback por saída.

Evidência: [cleanup_entry_point_2026-12-07](../cleanup_entry_point_2026-12-07/README.md).
