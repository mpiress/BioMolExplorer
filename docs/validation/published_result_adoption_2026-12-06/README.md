# A publicação passa a adotar: a metade perigosa — 06/12/2026

Segunda parte da [#59](https://github.com/mpiress/BioMolExplorer/issues/59), que
implementa a [ADR-013](../../adr/0013-published-result-management.md). A primeira
entregou a capacidade `adopt` no store, com
[medida própria](../store_adoption_2026-12-06/README.md): 893,2 MB recuperados
em 38.090 caminhos publicados reais, sem um byte copiado. Esta liga a adoção na
publicação — e é a metade perigosa, porque a partir daqui um resultado publicado
é somente-leitura, e todo ponto que o copia para fora ou escreve sobre ele tem
de estar certo.

## O que passou a acontecer

1. **`ArtifactManager.register` adota** em vez de copiar para dentro do store. A
   ordenação da [ADR-008](../../adr/0008-transactional-publication.md) não muda:
   o objeto existe antes de qualquer linha o referenciar.
2. **Uma execução que termina com sucesso adota o que publicou**, depois de o
   estado estar comitado e fora da transação, porque conferir cada digest no
   lugar lê o arquivo. `content_objects.storage_ref` deixa de ser nulo — era
   nulo nas 34.762 linhas do workspace de referência.
3. **Só o sucesso é adotado.** O que uma execução falha ou cancelada deixou é o
   que a [ADR-010](../../adr/0010-artifact-lifecycle-and-retention.md) classifica
   e remove; congelá-lo somente-leitura não ajudaria ninguém.
4. **Uma falha de armazenamento não desfaz uma execução terminada.** Os
   resultados ficam onde a execução os deixou, graváveis, e a recusa é
   registrada — o mesmo tratamento que a auditoria de histórico já recebia.
5. **`storage.copy_out` é a saída única** do armazenamento gerido: copia com
   `copy2` e então acrescenta a permissão de escrita do dono.

## A armadilha, auditada ponto a ponto

`shutil.copy2` carrega o modo da origem, e um resultado adotado — como uma
materialização compartilhada de entrada desde a #40 — é um hard link para um
objeto 0444. Na terceira correção da #40 isso fez a grade DOCK6 exportada sair
`-r--r--r--`. Com a adoção, o mesmo erro valeria para **todo** resultado
publicado.

Foram revistos todos os `copy2`, `copytree`, `copyfile` e `copyfileobj` de
`src/`, classificados pela origem. Passaram a usar `copy_out` os **26 pontos**
cuja origem pode ser um resultado adotado, um objeto do store, uma
materialização compartilhada ou uma entrada de cache, em `docking_data`,
`docking_preparation`, `molecule_quality`, `dock6_redocking`, `redocking_dock6`,
`md_cache`, `md_cofactor_support`, `md_residue_support`, `md_engine`,
`ligand_cache`, `preparation_cache`, `pipeline`, `caad/docking` e
`wrappers/redocking`; e os **quatro `copytree`** equivalentes receberam
`copy_function=copy_out`, em `wrappers/docking`, `caad/docking` e `pipeline`.

Ficaram de fora, com razão: `copyfile` e `copyfileobj` não carregam modo;
`calculation_cache.copy_artifact` escreve por temporário e já entrega 0600;
`templates.py` e `md_torsion_support` copiam de uma instalação ou do repositório,
nunca de armazenamento gerido.

O **arquivo de projeto** entrou na mesma conta: `zipfile.write` grava o modo que
encontra, então exportar resultados adotados entregaria ao leitor arquivos que
ele não pode editar. Cada entrada agora é escrita com o modo da origem mais a
escrita do dono. A importação não depende disso — ela define os modos ela mesma,
somente-leitura para os objetos geridos e o modo usual para o resto.

## Apagar resultados tinha de continuar liberando bytes

Esta é a consequência que o plano não previa. Depois da adoção, o caminho
publicado e o objeto são o mesmo inode: **remover só o nome publicado não libera
byte nenhum**. Três ações do usuário dependiam disso:

| Ação | O que passou a acontecer |
| --- | --- |
| Curadoria de um complexo com falha | descarta o objeto publicado pela mesma regra que já usava para a view de input (#40): ele vai com o último nome que o ligava |
| Poda de resultados invalidados ao salvar o pipeline | varre os objetos que nenhuma linha do catálogo referencia mais |
| Clear All / Remove All | idem, e relata quantos objetos saíram |

Isso **não** abre exceção ao "nada roda sozinho" da ADR-010: o que continua sem
rodar sozinho é a manutenção das classes daquela ADR, que remove o que ninguém
pediu para remover. Aqui a varredura é a segunda metade de uma remoção pedida,
pelo mesmo critério de referência da classe `orphaned_objects`, no momento em
que os nomes desaparecem. Uma varredura que falha é registrada e não desfaz a
remoção já efetivada.

A varredura também passou a limpar os temporários `.adopting-` que uma adoção
interrompida deixaria no diretório de objetos, como já fazia com os
`.publishing-`.

## A prova com os motores reais

Uma redocagem completa de 4M0E/1YL com Chimera, obabel e Vina, sobre uma **cópia**
de uma estrutura do projeto de referência, inteiramente no diretório temporário:

| Medida | Valor |
| --- | ---: |
| Execução a frio, antes da mudança | 313,0 s |
| Execução a frio, depois | **319,4 s** e **314,1 s** |
| Reexecução a quente | 0,2 s |
| Arquivos produzidos | 89 |
| Arquivos de trabalho que saíram somente-leitura | **0** |

Os modos: 38 em `0o600` (as cópias que `_restore` entrega a um job), 28 em
`0o664`, um em `0o644` e 22 em `0o444` — objetos do store e entradas do cache de
receptor, que **são** hard links para objetos e cujo papel é ser
somente-leitura. Nenhum arquivo que alguém precise escrever saiu sem permissão.

As duas execuções depois da mudança levaram 319,4 s e 314,1 s contra 313,0 s
antes: a diferença está dentro da variação entre duas execuções, e o custo
acrescentado é um `chmod` por arquivo copiado, 89 no total.

**Uma coisa que esta medição mostrou e que convém registrar:** comparar bytes
entre versões de código não serve para esta mudança, porque a preparação não é
reproduzível byte a byte. Duas execuções a frio do **mesmo** código diferem nos
mesmos seis arquivos — a ordem dos registros `CONECT` varia e o `.pdbqt` difere
em 153 linhas `ATOM`. Os outros dez arquivos, incluindo as poses e as tabelas de
resultado, são idênticos nas duas. O que a execução real prova, então, é o que
estava em questão: os motores completam com os arquivos que `copy_out` lhes
entrega, e o censo de modos é o mesmo nas duas execuções.

## O que os testes provam

Em `tests/test_published_result_adoption.py`, com execuções reais do pipeline:

- uma execução que termina com sucesso adota tudo o que publicou — cada caminho
  publicado compartilha o inode do seu objeto, com `st_nlink ≥ 2` e modo `0444`,
  cada linha de `content_objects` tem `storage_ref` e tamanho, e o store guarda
  um objeto por conteúdo distinto, quantos nomes o publiquem;
- a varredura **não** remove o que o catálogo ainda referencia;
- uma execução que falhou **não** é adotada, e o que ela deixou segue gravável;
- uma falha de armazenamento não desfaz a execução terminada;
- exportar um projeto adotado entrega arquivos que o leitor pode escrever, e o
  projeto importado tem seus objetos geridos em `0444`;
- um projeto de versão anterior, com `storage_ref` nulo e sem objeto, continua
  abrindo e resolvendo pelo arquivo publicado — e pode ser trazido para a gestão
  depois, que é o que a migração fará.

Os cinco consumidores que a ADR-013 enumerou foram provados **cada um contra um
artefato adotado de verdade**, nos módulos onde já vivem:

| Consumidor | Teste |
| --- | --- |
| `compound_tables.remove` | a curadoria reescreve a tabela adotada, o objeto segue íntegro e o arquivo curado volta a ser gravável |
| `redocking_curation` (exclusão) | a exclusão leva o objeto publicado junto, e o repetido dentro do mesmo run — origem e snapshot já eram um inode — vai com ele |
| `redocking_curation` (desfazer) | a restauração devolve os arquivos e o objeto, de novo em `0444` |
| `result_files.set_pdb_ligands` | a curadoria reescreve o metadado adotado e não toca na estrutura, que segue sendo o objeto |
| `result_sync` (poda) | a poda remove os nomes e a varredura os objetos; a ramificação que sobrevive conserva os bytes |

E o Clear All: libera os bytes dos resultados adotados e **não** remove a fonte,
cujo objeto perde o nome gerido sem que nada seja liberado, porque o ativo ainda
liga os bytes.

## Identidades de processamento

Vinte identidades se moveram e **carregam alias** com o motivo medido
(`audit_2026_12_06_issue_59_adoption_at_publication`): o digest de
implementação, as 16 operações e os três arquivos de adaptador da preparação de
ligante (`docking_data.py`, `docking_preparation.py`, `ligand_cache.py`). O
conteúdo copiado é idêntico; o que muda é o modo da cópia, e onde um job recebia
uma cópia usável ele recebe os mesmos bytes — o que a execução real acima
exercita de ponta a ponta com Chimera, obabel e Vina. Reconferido: nenhuma
dessas identidades resolvidas mudou de valor.

### O custo que não tem alias

Cinco arquivos entram **direto** em chaves de checkpoint, sem alias, por
desenho — editar um deles invalida aqueles checkpoints, e é assim que a
plataforma quer que seja:

| Arquivo | Chaves que ele move |
| --- | --- |
| `caad/docking.py` | `structure_cache.structure_adapter` (preparações do Chimera) e `dock6_cache.adapter` (grades e superfícies DOCK6) |
| `md_engine.py`, `md_cache.py`, `md_residue_support.py`, `md_cofactor_support.py` | o adaptador de `md_engine` (checkpoints de dinâmica molecular) |

Então **essas três famílias de cache recomputam uma vez**: preparações de
estrutura, grades e superfícies DOCK6, e checkpoints de dinâmica. O
`fixtures/processing_identity.json` foi atualizado para o valor novo, como a
docstring do teste de identidade manda quando a mudança não tem alias.

Não foi evitável: são exatamente os arquivos que copiam entradas de cache e
resultados publicados para o diretório de um job, e é lá que o `0444`
escaparia. O `site_adapter` do DOCK6, que é feito da AST de quatro métodos,
**não** se moveu — nenhum deles foi tocado. `vina_batch`, `molecular_core`,
`molecular_adapters`, `chimera_minimization` e `admet_descriptors` também não.

## Sete testes que a mudança obrigou a corrigir, e o que cada um disse

- **Quatro testes de adulteração** escreviam direto no resultado publicado para
  simular uma alteração feita fora do BioMolExplorer. Agora destravam o arquivo
  primeiro, que é o que um ator externo faria. O do `lifecycle_integrity`
  registra a consequência: escrever no lugar alcança o objeto também, porque
  são um inode — e a detecção por digest continua vendo.
- **`test_results_display`** cobrava o dicionário exato da remoção, que passou a
  relatar `objects_removed`.
- **`test_processing_identity`** é a seção acima.
- **`test_analysis_origins`** quebrava no `tearDown` com *Directory not empty*:
  o teste fechava o serviço em `addCleanup`, que roda **depois** do `tearDown`,
  de modo que o diretório do workspace era apagado enquanto o executor ainda
  terminava o trabalho que vem depois do estado final de uma execução. A corrida
  já existia — a auditoria de histórico tem a mesma forma — e a adoção, que lê o
  digest de cada arquivo publicado, alargou a janela o bastante para perdê-la. O
  teste passou a fechar o serviço no corpo. Fora de um teste ninguém apaga o
  diretório de um projeto no meio de uma execução, e um leitor nunca vê um
  arquivo pela metade: a adoção é atômica por arquivo e não muda o caminho
  publicado, só o seu modo.

## O que fica

A migração em dois passos dos resultados que já estão em disco, o relato de
bytes da ADR-010 para resultados adotados, e o inventário de `project_store`
deixando de ser raiz declarada que nenhuma execução cria.
