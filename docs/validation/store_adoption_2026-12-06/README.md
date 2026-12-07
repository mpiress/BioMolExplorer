# Adoção por link no armazenamento por conteúdo: a medida — 06/12/2026

Primeira parte da [#59](https://github.com/mpiress/BioMolExplorer/issues/59), que
implementa a [ADR-013](../../adr/0013-published-result-management.md). A decisão
já está tomada e medida na
[evidência da #52](../published_results_management_2026-12-06/README.md); o que
está aqui é a capacidade nova do store e o que ela custa e recupera sobre bytes
publicados reais.

Nada do caminho de execução foi ligado nesta parte: `adopt` existe e é testado,
e nenhum produtor o chama ainda. A ligação na publicação é a segunda parte.

## O que `adopt` faz

`ContentStore.put` sempre copia. `ContentStore.adopt` torna o arquivo que o
produtor já escreveu **um dos nomes do seu próprio objeto**:

1. Confere o digest **no lugar** — o nome temporário e a origem são o mesmo
   inode, então o que é verificado são os bytes que vão receber o nome do
   objeto, não uma cópia deles.
2. `chmod 0444` e `replace` atômico para dentro de `objects/<ab>/<digest>`.
3. Se o objeto já existe, a origem é substituída por um link para ele — e esse é
   o único ponto aqui que reescreve um nome que pertence a quem chamou, então
   **os dois lados são verificados antes**: o objeto por `verify`, a origem pelo
   seu próprio digest. Divergência de qualquer lado é recusada, não resolvida em
   silêncio.
4. Em outro dispositivo, `os.link` falha com `EXDEV`: aí os bytes são copiados
   pelo `put` de hoje e **a origem fica exatamente como estava**. Quem chamou
   recebe gestão sem deduplicação, não um erro.

Um `put` de um arquivo de 1 GB custa 1 GB transitório. Uma adoção do mesmo
arquivo custa uma leitura para conferir o digest e zero byte escrito.

## A medida, sobre conteúdo publicado real

Os arquivos publicados do projeto grande foram **copiados** para um diretório
temporário antes de qualquer coisa tocá-los — o banco foi aberto somente para
leitura (`mode=ro`, `PRAGMA query_only=ON`) e nada escreveu nas pastas do
usuário. Dentro da cópia, a estrutura de duplicação foi reproduzida arquivo por
arquivo, um por caminho publicado distinto, e então todos foram adotados num
store dentro da mesma cópia. O uso de disco é medido por `st_blocks`, contando
cada inode uma vez — é o que um link rígido de fato economiza.

| Medida | Antes | Depois |
| --- | ---: | ---: |
| Bytes em disco | 1.054.269.440 | **161.067.008** |
| Inodes | 38.090 | **6.084** |
| Nomes em disco | 38.090 | 44.174 |

- **893.202.432 B recuperados**, 84,7% da amostra, sem um byte copiado.
- 38.090 adoções em 292,7 s — **130,1 por segundo**, dominadas pela leitura do
  digest, que é o custo honesto de conferir no lugar.
- Depois: todos os 38.090 caminhos compartilham o inode do seu objeto, em
  `0444`, e **nenhum arquivo mudou de conteúdo** (digest conferido antes e
  depois, um a um). Os objetos ficam com 6 a 39 nomes cada.

A amostra pega primeiro os conteúdos com mais nomes, até cerca de 1 GB, então
esses 84,7% valem para ela, não para o projeto. A fração do projeto inteiro é a
já registrada pela ADR-013: **64,3%**.

## O que os testes provam

Em `tests/test_content_store.py`:

- a adoção deixa **um** inode somente-leitura, com `st_nlink ≥ 2`, e o store
  contabiliza uma cópia dos bytes para os dois nomes;
- adotar o mesmo conteúdo duas vezes **libera o inode duplicado** — é o caso dos
  19.920 repetições dentro de um mesmo run — e adotar um objeto que já é o
  próprio nome não muda nada;
- em `EXDEV` a adoção copia e **deixa a origem intacta**, inclusive o modo;
- conteúdo que não confere é recusado: o objeto não passa a existir e o arquivo
  publicado **não fica somente-leitura à custa de nada**;
- um arquivo que divergiu da identidade informada é recusado no caminho do
  relink, com o objeto existente intacto;
- o contrato de validação é checado **antes** de linkar;
- um artefato adotado **sobrevive à substituição atômica**: é o que os cinco
  consumidores enumerados pela ADR-013 fazem, e o objeto conserva os bytes que
  foram publicados sob a sua identidade.

## Identidades de processamento

`content_store.py` é lido pelo fechamento de importação das operações, então 14
identidades de operação se moveram e carregam alias com o motivo medido
(`audit_2026_12_06_issue_59_store_adoption`): `adopt` é capacidade nova que
ninguém chama, e `put`, `materialize`, `clone_or_copy`, `verify`, `sweep` e
`usage` estão intocados byte a byte. O digest de implementação não lê
`content_store.py` e não se moveu; a identidade de fingerprints o lê, mas já
estava aliasada e não se moveu aqui. Reconferido: nenhuma identidade resolvida
mudou de valor.

## O que fica para a segunda parte

A publicação adotar de fato, com `storage_ref` deixando de ser nulo; os cinco
consumidores provados contra um artefato adotado no caminho real; e a auditoria
de cada `copy2` que pode levar o `0444` para fora do store, que é a metade
perigosa da #59.
