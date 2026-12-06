# ADR-013 — Resultados publicados sob gestão do armazenamento por conteúdo

- **Status:** Aceita
- **Data:** 2026-12-06
- **Fase:** Seguimento da PHASE-02/PHASE-07 (#52)
- **Requisitos:** REQ-STO-001, REQ-STO-003, REQ-STO-006, REQ-CAT-005
- **Autores e revisores:** Michel

## Contexto

A ADR-003 tomou a decisão de armazenar conteúdo por digest e adiou uma, com a
razão escrita:

> **Resultados publicados continuam nas pastas das execuções.** Nesta fase o
> armazenamento gerenciado contém os checkpoints de cálculo e o que o gerenciador
> registra explicitamente. Trazer todo resultado publicado para o armazenamento
> duplicaria bytes num sistema sem reflink; fazê-lo por link exige provar que
> todo consumidor é somente-leitura, o que a própria #9 condiciona. **A decisão
> fica para ADR-010 (PHASE-07), com a retenção.**

A ADR-010 foi escrita e aceita em 04/12/2026 e não a tratou: ela cobre as classes
de retenção, a limpeza em dois passos e a purga de projetos apagados. O destino
do adiamento passou, e a decisão ficou aberta e sem dono — o que a
[#52](https://github.com/mpiress/BioMolExplorer/issues/52) registra.

O que existe hoje, medido somente leitura no workspace de referência:
`ArtifactManager.register`, `register_many` e `publish` são chamados apenas por
`legacy_index.index_project` e pelos testes. Uma execução normal grava a
identidade e deixa os bytes onde o job os escreveu. Nenhum dos projetos tem o
diretório `.biomolexplorer/store`, e as 34.762 linhas de `content_objects` têm
`storage_ref` nulo. Nada quebra, porque `ArtifactManager.resolve` cai para o
caminho de origem do artefato e confere o digest lá.

As duas condições que a ADR-003 impôs foram medidas na
[evidência da #52](../validation/published_results_management_2026-12-06/README.md):

- **Duplicação.** No projeto grande, 2.182.832.554 de 3.395.636.318 bytes
  publicados — **64,3%** — são repetição do mesmo conteúdo sob caminhos
  distintos, e **19.920 das 25.154 repetições estão dentro de uma mesma
  execução**. Nos outros projetos com arquivos no disco: 9,2%, 2,0% e 0,4%.
- **Somente-leitura.** Cinco caminhos de código podem escrever sobre um artefato
  publicado, e **todos** o fazem por substituição atômica: temporário, `fsync`,
  `rename`. Nenhum abre o artefato em modo de escrita. Um `os.replace` substitui
  o nome e não escreve através do inode, então um link rígido 0444 sobrevive a
  ele. Fora do repositório, a #40 mediu um redocking real com motores contra uma
  entrada 0444 em link rígido: 306,9 s, estrutura byte-idêntica.

## Alternativas consideradas

| Alternativa | Vantagens | Desvantagens | Evidência |
| --- | --- | --- | --- |
| A — Por link, na publicação *(selecionada)* | Zero byte extra; recupera 64,3% no projeto grande; o `storage_ref` passa a ter sentido para toda linha nova; a verificação antes do reuso deixa de depender do caminho de origem | Exige adoção por link no store (capacidade nova) e `chmod` explícito em todo ponto que copia um objeto para fora | A duplicação e a condição de somente-leitura medidas na evidência da #52 |
| B — Por link, só na retenção | Nenhum risco no caminho de execução | A duplicação existe até alguém rodar a ação; `storage_ref` continua nulo para toda linha nova; a decisão volta a depender de uma ação que ninguém tem obrigação de rodar | O mesmo mecanismo de dois passos da ADR-010 que a #41 ligou para o histórico |
| C — Nunca, e remover o `project_store` | Honesta e barata; a declaração passa a corresponder à realidade | Abre mão de 2,18 GB no projeto grande e mantém o catálogo registrando identidade sem gerir byte nenhum | O inventário da #40: raiz declarada que nenhuma execução cria |
| D — Por cópia, na publicação | Não depende de link rígido nem de sistema de arquivos | Duplica cada byte publicado num sistema sem reflink, que é exatamente o que a ADR-003 recusou | `clone_or_copy` cai para cópia: o ext4 deste ambiente não tem reflink |

## Solução selecionada

**Um resultado publicado passa a ser um link rígido para o objeto do store do
projeto, criado na publicação.**

1. **Adoção por link.** O store ganha a capacidade de adotar bytes que já estão
   no mesmo sistema de arquivos por `os.link`, conferindo o digest no lugar em
   vez de copiar: o objeto e o caminho publicado passam a ser dois nomes do mesmo
   inode, 0444. Quando origem e store estão em dispositivos diferentes, cai para
   o `put` que existe hoje, que copia.
2. **Quando.** Na publicação, dentro da transação da ADR-008. Um resultado é
   registrado e adotado no mesmo passo, então `storage_ref` deixa de ser nulo
   para toda linha nova.
3. **Quem fica de fora.** Nada que um consumidor abra em modo de escrita. A
   enumeração atual não tem nenhum caso, e a regra fica declarada: um consumidor
   novo que precise escrever no lugar precisa substituir atomicamente, como os
   cinco de hoje, ou pedir uma materialização isolada
   (`materialize(..., 'isolated')`, que grava 0600).
4. **Exportar não congela.** Todo ponto que copia um objeto para fora faz
   `chmod` explícito depois do `copy2`, ou usa a materialização isolada. A #40
   mostrou o custo de esquecer isso: uma grade DOCK6 publicada saiu
   `-r--r--r--`.
5. **O que já está no disco.** Migração em dois passos da ADR-010, como a #41 fez
   para o histórico: simulação que lista o que seria adotado e quanto devolve,
   digest da listagem, aplicação confirmada, linha em `lifecycle_actions` e
   arquivo de auditoria. Nunca automática.
6. **O `project_store` continua declarado** como raiz de cache, e passa a existir
   de fato. O inventário da #40 deixa de descrever uma pasta que nenhuma execução
   cria.

## Justificativa

A alternativa A é a única que satisfaz as duas condições que a ADR-003 colocou,
agora que as duas foram medidas em vez de supostas. A duplicação existe e é
grande onde importa: 64,3% dos bytes publicados do projeto grande. A condição de
somente-leitura é satisfeita — e não por acidente, mas porque a ADR-008 já obriga
publicação transacional e os consumidores herdaram a disciplina.

A alternativa B adia de novo, e este ADR existe justamente porque um adiamento
sem dono se perdeu. A C abre mão de um ganho medido e deixa o catálogo
registrando identidade sem gerir byte nenhum. A D faz o que a ADR-003 recusou
com razão.

## Compromissos

- **Um inode compartilhado é 0444 nos dois nomes.** Quem copiar para fora carrega
  o modo se usar `copy2` sem `chmod`. É uma armadilha real, já observada, e por
  isso está no item 4 da solução e nos requisitos de validação.
- **A adoção por link depende do sistema de arquivos.** Store e resultado no
  mesmo dispositivo: link. Em dispositivos diferentes: cópia, com o custo que a
  ADR-003 descreveu. O comportamento é o mesmo nos dois casos; só o preço muda.
- **A contagem de `st_nlink` passa a ser necessária para informar bytes
  honestamente.** A #40 já ajustou o ciclo de vida para isso: um link não libera
  bytes enquanto o objeto existe, e o objeto fica reclamável quando nenhum nome
  o referencia.
- **A publicação ganha um `os.link` e a conferência de um digest** que ela já
  calculava. Não ganha uma passagem de cópia.

## Implicações científicas

Nenhuma. Os bytes de um resultado publicado não mudam, o nome pelo qual ele é
lido não muda, e o digest registrado é o mesmo. O que muda é quantos nomes
apontam para o mesmo inode. Nenhuma receita, parâmetro, configuração de motor,
template ou regra de validação é tocada, e nenhuma chave de cache se move: a
identidade do artefato (ADR-001) é o digest do conteúdo, que é o que a adoção
confere.

A rastreabilidade melhora em um ponto verificável: hoje a verificação antes do
reuso depende de o caminho de origem ainda existir — e o catálogo já conhece
3.505 caminhos que o disco não tem, num projeto, e 142 em outro. Sob gestão, a
verificação passa a ser contra o objeto.

## Implicações de migração

Nada é convertido às escondidas. Um projeto de versão anterior abre e funciona
com `storage_ref` nulo, porque `ArtifactManager.resolve` continua caindo para o
caminho de origem e conferindo o digest lá. A adoção do que já está no disco é a
ação de dois passos do item 5, do dono, nunca automática, e deixa cada arquivo
como estava ou como um link verificado para o mesmo conteúdo.

O `.bme.zip` não muda: ele já guarda cada conteúdo distinto uma vez em
`objects/<sha256>` desde a versão 2 (ADR-009), que é a mesma ideia aplicada ao
pacote.

## Requisitos de validação

- Adoção por link que confere o digest no lugar, com queda para cópia quando o
  dispositivo é outro; e a recusa de adotar conteúdo que não confere.
- Um teste que prove que um artefato publicado adotado continua sendo substituído
  corretamente pelos cinco consumidores enumerados, com os bytes novos no caminho
  publicado e o objeto antigo intacto.
- Um teste que prove que exportar um artefato adotado não produz arquivo
  somente-leitura.
- A medição, por execução real, dos bytes antes e depois da adoção, e do
  `st_nlink` do objeto — como a #40 fez para a entrada e para o receptor.
- A migração de dois passos com digest da listagem, registro auditado e prova de
  que nada foi removido.
- `REQ-CAT-005` continua separado: o número de linhas que o catálogo escreve por
  execução indexada não é objeto desta decisão.

## Desvios da especificação de referência

Nenhum. Esta ADR toma a decisão que a ADR-003 adiou e que a ADR-010 não tratou, e
o faz com a condição que a ADR-003 impôs, medida. A implementação é a
[#59](https://github.com/mpiress/BioMolExplorer/issues/59), nomeada aqui para que a decisão não volte a ficar sem destino.
