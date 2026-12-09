# Identidades de novembro de 2026 e os destinos sem audit (#78)

Os dois conjuntos que a #42 deixou de fora ao reparar a janela PHASE-04 → 07:
os digests crus de builds de novembro que nenhum audit nomeava, e as chaves do
mapa de alias que nenhuma entrada `audit_*` reivindicava. Medir os dois mudou a
forma da issue: o critério 4, "decidir se o mapa passa a ser indexado por
`(operação, digest)`", deixou de ser opcional.

- **Issue:** #78, desdobramento da #42.
- **Código:** `src/biomolexplorer/stage_cache.py`
  (`compatible_processing_digest`, `audited_identity`) e a seção
  `operation_aliases` de `resources/processing_compatibility.json`.
- **Quem conferiu:** mpiress (dono do repositório), com Claude Opus 5, em 08/12/2026.

## Método

Um worktree por commit entre 15/10 e 02/12/2026, com `pathlib.Path.read_bytes`
instrumentado durante a chamada real de `operation_digest`, de modo que a lista
de arquivos do escopo é **subproduto do digest que o próprio produto calcula**,
e o digest é impresso ao lado como prova de que a execução instrumentada é a
real. É o mesmo método da #42, aplicado a uma janela maior.

Dos 64 commits, **49 são mensuráveis**. Os 15 restantes são todos de outubro e
não podem ter produzido identidade de novembro: ou `operation_digest` ainda não
existia (ele aparece em 29/10/2026), ou o `stage_cache.py` daquele commit não
compila — quatro commits de 29/10 têm um `SyntaxError` em `stage_cache.py`, e um
checkout que não importa não executa a aplicação.

O censo das identidades gravadas foi lido do workspace real em `mode=ro` com
`PRAGMA query_only`, sem construir `WorkspaceStore`. A unidade é a mesma da #42:
um estágio ou um dos seus batches. **2.020 unidades em 21 das 45 runs**, das
quais 433 alcançavam a identidade instalada antes desta issue.

## 1. Os 1.587 valores sem alcance

| | Pares (operação, identidade) | Unidades |
| --- | ---: | ---: |
| Com commit de origem localizado | 11 | **356** |
| Sem commit nenhum | 11 | **1.231** |

### Os 1.231 que nenhum commit explica

Cada um desses valores cai **estritamente entre** dois commits cujos digests
para aquela operação são ambos diferentes. O caso mais limpo é o `similarity`:
o histórico tem `951d60b4` sem interrupção de 29/10 a 26/11, e o que está
gravado em 08/11 é `0fa9e728`. O mesmo vale para `graphs` em 08/11, `admet` em
07/11 e `pose_validation` em 26/11.

A conclusão é direta: foram produzidos por **árvores de trabalho que nunca foram
commitadas**. O escopo é irrecuperável, então nenhum audit pode dizer se o
método mudou, e nada é aliasado com base nisso. Eles ficam registrados em
`unknown_origin`, com a primeira aparição e a razão. É a saída que a própria
issue previa para o item 2, aplicada também ao item 1.

Isso responde por 1.231 das 1.587 unidades: **78% do problema é irrecuperável
por construção**, não por falta de revisão.

### Os 214 que o mapa plano não conseguia expressar

Das 356 unidades com origem, só 142 estão em digests de dono único. As outras
214 estão em valores que, **no próprio commit de origem**, eram a identidade de
várias operações ao mesmo tempo, porque os fechamentos de import coincidiam:

| Valor | Unidades | Operações que o computavam |
| --- | ---: | --- |
| `0caadc70` | 114 | `expand_similar_compounds`, `retrieve_compounds`, `retrieve_structures`, `retrieve_zinc` |
| `4e672e3c` | 48 | `docking_dock6`, `docking_vina` |
| `2fc0f49d` | 26 | `consensus`, `docking_dock6`, `docking_vina` |
| `bc65d1bf` | 20 | `prepare_structures`, `redocking` |
| `d5daf571` | 4 | `prepare_structures`, `redocking` |
| `f073a0db` | 2 | `prepare_structures`, `redocking` |

Um valor assim não cabe num mapa indexado só pelo digest: ele teria de nomear
quatro canônicos. É a mesma causa de **doze dos treze destinos superados** que a
#42 não conseguiu religar, e a issue já suspeitava disso num caso só
(`0dc18ff9`). Daí a decisão registrada abaixo.

## 2. A decisão sobre a chave do mapa

**`operation_aliases`, aditivo.** Uma seção nova, indexada por operação e depois
por digest, consultada antes do mapa plano. `compatible_processing_digest` passa
a aceitar a operação, que `audited_identity` já tem em mãos, e `operation_digest`
a informa quando pergunta pela própria identidade.

Reindexar tudo por `(operação, digest)` foi considerado e recusado: para boa
parte das 195 chaves existentes nenhum audit diz a que operação pertencem, então
a migração teria que **afirmar o que ninguém conferiu**. O mapa plano continua
significando o que sempre significou — este valor, para qualquer operação que o
tenha calculado — e não foi reescrito, porque a ordem dele é a história do
arquivo. As 195 chaves saíram byte por byte iguais, na mesma ordem.

## 3. Classificação dos 356 recuperáveis

### Não científicas — 3 identidades, aliasadas

| Operação | Identidade gravada | Origem | Por quê |
| --- | --- | --- | --- |
| `retrieve_pubchem` | `0fe69e91` | 95f1b10 (07/11) | o escopo mudou por infraestrutura; o `crawlers/pubchem.py` ganhou ledger e passou a tratar resposta truncada em cache como *miss* em vez de devolvê-la, com a mesma chave e a mesma pergunta ao serviço |
| `retrieve_structures` | `0caadc70` | 95f1b10 (07/11) | o mesmo conjunto; nada no que é baixado ou selecionado mudou |
| `consensus` | `8bd62e32` | 00a4b22 (11/11) | `generate_consensus`, `consensus_model.py` e `consensus_io.py` são **idênticos a hoje, byte por byte** |

O caso do consenso é o sutil, e vale explicitar: o fechamento dele ganhou a
preparação de receptor saneada, que o consenso **não executa** — ele lê tabelas
de score, e os resultados que as produzem têm identidade própria e digest de
entrada próprio, que a chave do estágio já exige bater.

Quatro destinos superados receberam o mesmo tratamento, com o mesmo critério:
`2a0e1e17` (`retrieve_pubchem`), `1be64a50` (`retrieve_structures`), `46c0d7f5`
(`graphs`, ordem de desenho determinística e chaveamento da impressão digital
pelo modelo de assinatura, com o mesmo protocolo) e `8851c9e0` (`admet`, os
descritores saíram de `wrappers/admet.py` para `admet_descriptors.py` com as
mesmas chamadas e o mesmo condicionamento ao perfil legado). As chaves do mapa
plano que apontavam para esses destinos foram levadas ao mesmo canônico na seção
qualificada, para não deixar cadeia — a lição da #42: oito chaves para esses
quatro e seis para o `8bd62e32`, que somadas aos sete valores auditados dão as
21 entradas da seção.

**Diferença registrada e não escondida:** no `admet`, sem catálogo de alertas
selecionado, a tabela de revisão `*_alerts.csv` deixou de ser escrita, porque
duplicaria a tabela avaliada. Os valores dos descritores não mudaram.

### Movidas por ciência — 8 identidades, não aliasadas

A preparação do receptor passou a **sanear a estrutura** antes de o Chimera
carregá-la (`structure_sanitation`, em dbcd04c de 13/11/2026, **depois** destes
resultados); a preparação de ligante mudou a política de carga e de serialização
PDBQT; e `docking_preparation` força `minimize=False` nos modos novos do DOCK6.
O receptor docado hoje não é o de novembro, então `docking_vina`,
`docking_dock6`, `redocking` e `dynamics_dock6` ficam como estão: 101 unidades
que continuam a ser recalculadas, com a mudança que justifica isso nomeada na
entrada `not_aliased`.

**Anomalia de uma unidade:** um estágio de `consensus` gravou `4e672e3c`, que no
commit de origem era a identidade de `docking_dock6`/`docking_vina` e **não** de
`consensus`. Fica sem alias de qualquer forma, porque a família docking moveu
por ciência, mas está registrada aqui porque sugere que um batch herdou a
identidade do estágio produtor dos seus insumos.

## 4. Medição em dados reais

Banco copiado pela API de backup do SQLite a partir de uma conexão `mode=ro`;
as pastas de projeto apenas lidas, porque a adoção lê bytes e os confere.

| | Antes da #78 | Depois |
| --- | ---: | ---: |
| Unidades que alcançam a identidade instalada | 433 | **688** |
| Dessas, que o produto realmente reusaria | — | **631** |
| Arquivos conferidos contra o hash gravado | 149.414 | **193.262** |
| Bytes conferidos | 5.727.882.150 | **7.273.173.430** |
| Arquivos ausentes | 0 | **0** |

As duas linhas são números diferentes de propósito. `_cached_stage` só reusa um
resultado quando `manifest_matches` vale, então **um alias nunca adota bytes que
divergiram** — ele só torna a pergunta alcançável.

### O que as 57 recusas revelaram

Todos os 57 arquivos divergentes são `pdb_codes.csv`, um por estágio de
`retrieve_structures`. No disco, cada um tem `mtime` cerca de **35 minutos
depois de todos os seus irmãos** do mesmo artefato (`4M0E.pdb`,
`ligand_candidates.csv`, `retrieval_report.json`), que estão intactos. Isso
indica um consumidor a jusante escrevendo **dentro da pasta de artefatos de um
resultado já concluído**, o que quebra o manifesto e torna aquelas recuperações
permanentemente irreusáveis. É um defeito anterior e independente desta issue,
exposto por ela; não é risco do alias.

## Critérios de aceite

| Critério | Resultado |
| --- | --- |
| Levantamento por valor, com o commit de origem e cada mudança classificada | `recorded_identities_and_their_origin.json` e `scope_comparison_against_installed.json`, 49 commits medidos |
| Alias auditado só onde nenhuma mudança é científica | 7 entradas auditadas; 8 identidades ficam movidas, com a mudança que justifica cada uma |
| As chaves sem audit resolvidas | 11 dos 13 destinos superados ganharam origem identificada; 2 e os 11 valores sem commit ficam como `unknown_origin` |
| Decisão sobre indexar por `(operação, digest)` | `operation_aliases`, aditivo; a reindexação total foi recusada por afirmar o que ninguém conferiu |
| Medição em dados reais com hash conferido | 688 alcançáveis, 631 reusáveis, 193.262 arquivos e 7.273.173.430 B conferidos |
| `tests/test_processing_identity.py` atualizado e suíte verde | duas invariantes novas; ver abaixo |

## Testes

- `test_the_qualified_section_is_flat_and_reaches_the_installed_identity` — a
  mesma regra de um salto vale dentro de cada seção, e toda entrada aponta para
  a identidade instalada da sua própria operação;
- `test_a_qualified_alias_applies_to_its_operation_and_to_no_other` — um valor
  compartilhado resolve para o canônico da operação auditada, e para **nenhuma
  outra**: sem a operação ele não é reivindicado por ninguém, e
  `audited_identity` recusa adotá-lo em qualquer outra operação;
- `test_both_sides_of_every_audited_entry_resolve_to_one_identity` passou a
  fazer a pergunta com a operação, que é o que torna as entradas novas
  verificáveis pela mesma invariante das antigas.

Nenhuma identidade se moveu com esta mudança: `stage_cache.py` não está em
fechamento nenhum — é o módulo que calcula os digests — o que foi verificado
instrumentando a própria chamada.
