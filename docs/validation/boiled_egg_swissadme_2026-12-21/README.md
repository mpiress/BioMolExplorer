# Submissão manual ao SwissADME (#111, escopo 5)

Esta pasta guarda a entrada da submissão manual e, quando ela voltar, o CSV
exportado pelo serviço. A coleta é **manual por exigência dos
[termos de uso](https://swissadme.ch/termsofuse.php)**: nada aqui automatiza
acesso ao serviço, e nenhum conteúdo ou código dele é copiado para o projeto.

## O que submeter

`swissadme_input.smi` — 15 SMILES, um por linha, na ordem do comentário da
#111. **A ordem importa:** o serviço numera as moléculas na saída e os nomes não
viajam junto com os SMILES. As cinco primeiras são o grupo A (as moléculas do
caso real de 18/12), as dez seguintes o grupo B (controle com gabarito
publicado).

É uma submissão só, com os 15 de uma vez.

## O que trazer de volta

O **CSV que o próprio SwissADME exporta**, sem edição, salvo nesta pasta como
`swissadme_export.csv`. Dele interessam `WLOGP`, `TPSA`, `GI absorption` e
`BBB permeant`.

Se o serviço estiver fora do ar ou a exportação falhar, registre isso em vez de
transcrever números à mão: uma transcrição de 15 linhas é mais arriscada que o
atraso.

## A chave de volta

`submission_key.csv` mapeia o número da molécula na saída do serviço de volta
para o nome, e traz, ao lado, o que este projeto calcula e o que o artigo
publicou:

| coluna | o que é |
|---|---|
| `molecule_number` | a posição na submissão, que é como o serviço numera |
| `group` | `A` (caso real) ou `B` (controle com gabarito) |
| `name` | o nome usado na #111 |
| `reference_name` | o rótulo no conjunto de 920 do suplementar, quando existe |
| `tpsa_biomolexplorer`, `logp_biomolexplorer` | `CalcTPSA(includeSandP=True)` e `Descriptors.MolLogP` do RDKit |
| `hia_published`, `bbb_published` | a classe publicada, por conjunto |
| `tpsa_published_*`, `wlogp_published_*` | os descritores dos autores, por conjunto |
| `wlogp_delta_*` | nosso logP menos o WLOGP publicado |

As colunas de HIA e de BBB são separadas de propósito: o **carteolol** está nos
dois conjuntos, e os autores publicam WLOGP diferentes para ele em cada um
(0,730 em HIA e 1,130 em BBB). Escolher um dos dois esconderia isso.

## Conferência feita antes de submeter (21/12/2026)

Um SMILES errado desperdiça a submissão inteira, então os 15 foram verificados
antes:

- **Os 15 parseiam** no RDKit, e a fórmula molecular de cada um bate com a
  substância que o nome diz.
- **Os cinco do grupo A reproduzem exatamente** a TPSA e o logP da tabela da
  #111 (donepezil 38,77 / 4,3611; tacrina 38,91 / 2,6958; galantamina 41,93 /
  1,8503; rivastigmina 32,78 / 2,7597; quinacrina 37,39 / 5,9724).
- **Os dez do grupo B têm o mesmo SMILES canônico** que a entrada correspondente
  em `resources/boiled_egg/reference.json`, e os ΔWLOGP reproduzem a tabela da
  #111.
- O maropitanto está no conjunto sob o rótulo
  `Maropitant (Pfizer-NK1r-antagonist-2)`; é a mesma molécula, por SMILES
  canônico.

Dois achados que a #111 não registrava: **donepezil e tacrina também estão no
conjunto publicado** (donepezil em BBB+, ΔWLOGP +0,531; tacrina em HIA+, ΔWLOGP
+2,026). Então o gabarito de 2016 cobre sete das quinze, não dez — e duas delas
são do grupo A, o que dá um ponto de controle a mais exatamente onde o caso real
foi medido.

## O que falta depois do retorno

Comparar o WLOGP do serviço com o nosso molécula a molécula, recalcular as
margens com o descritor deles para separar erro de descritor de erro de
geometria, conferir as sete com gabarito contra as classes de 2016 e escrever
concordâncias e divergências.

A pergunta que decide o resto: se o SwissADME de hoje **não** reproduzir as
classes de 2016 para as moléculas com gabarito, o serviço mudou desde o artigo,
e isso entra no relatório antes de qualquer comparação.

"Equivalente ao SwissADME" não é meta desta fração nem será alegado: a
comparação mede distância, não demonstra equivalência.
