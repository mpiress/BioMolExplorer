# Resultados publicados sob gestão: a evidência da decisão — 06/12/2026

A [#52](https://github.com/mpiress/BioMolExplorer/issues/52) existe porque a
ADR-003 adiou uma decisão e nomeou onde ela seria tomada — a ADR-010, que foi
escrita e aceita sem tratá-la. Este documento mede o que essa decisão precisava
saber, e é a evidência da [ADR-013](../../adr/0013-published-result-management.md).

A ADR-003 impôs duas condições, e cada uma é medida abaixo:

> Trazer todo resultado publicado para o armazenamento duplicaria bytes num
> sistema sem reflink; fazê-lo por link exige provar que todo consumidor é
> somente-leitura.

| Medida | Resultado |
| --- | --- |
| Bytes publicados que são repetição do mesmo conteúdo, projeto grande | **2.182.832.554 de 3.395.636.318 — 64,3%** |
| Repetições que estão dentro de uma mesma execução | **19.920 de 25.154** |
| Consumidores que escrevem num artefato publicado | **5 caminhos de código, todos por substituição atômica** |
| Consumidores que escrevem através do inode | **nenhum** |
| Projetos com o diretório `.biomolexplorer/store` no disco | **0**, como a ADR-003 decidiu |
| Linhas de `content_objects` com `storage_ref` | **0 de 34.762** |

## Método

Somente leitura. O banco é aberto com `mode=ro` e `PRAGMA query_only=ON`, nenhum
`WorkspaceStore` é construído e nada no workspace é alterado. A duplicação é
medida agrupando `artifact_instances` por `content_sha256` e contando **caminhos
distintos**: o mesmo caminho indexado por várias execuções é um arquivo no disco,
não uma cópia. Os tamanhos vêm de `os.stat`, com cada inode contado uma vez.

Evidência: [`published_duplication.json`](published_duplication.json).

## Quanto a gestão renderia, por projeto

| Projeto | Instâncias | Digests distintos | Digests sob mais de um caminho | Uma cópia de cada | O que as repetições custam | Fração |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| grande | 405.919 | 34.271 | 25.154 | 1.212.803.764 | **2.182.832.554** | **64,3%** |
| `ba933e6a` | 2.408 | 250 | 15 | 82.721.567 | 8.359.292 | 9,2% |
| médio | 471 | 136 | 115 | 743.308.758 | 15.213.798 | 2,0% |
| pequeno | 144 | 137 | 6 | 52.257.878 | 222.502 | 0,4% |
| `31a113bb` | 8.365 | 2.804 | 0 | — | — | 3.505 caminhos que o disco não tem |
| `f55932e9` | 142 | 134 | 0 | — | — | 142 caminhos que o disco não tem |

Onde está a duplicação do projeto grande, por extensão do arquivo:

| Extensão | Bytes das repetições |
| --- | ---: |
| `.pdbqt` | 932.663.044 |
| `.txt` | 610.166.645 |
| `.pdf` | 400.926.434 |
| `.mol2` | 108.751.681 |
| `.csv` | 83.856.911 |
| `.pdb` | 41.653.237 |
| `.png` | 4.434.550 |
| `.json` | 380.052 |

Por tipo de artefato: `molecular_poses` em 14.764 dos digests repetidos e
`other` em 13.725.

**O achado que muda o desenho:** 19.920 das 25.154 repetições estão **dentro de
uma mesma execução**, e só 5.234 cruzam execuções. Não se trata de reuso entre
execuções guardando cópias; é o mesmo arquivo escrito em mais de uma pasta de
etapa da mesma execução. Um store por projeto, com link rígido, recupera esses
bytes sem depender de nada entre execuções.

## A condição de somente-leitura, enumerada

A condição da ADR-003 não é sobre intenção, é sobre o que o código faz com o
inode. Um `os.replace` substitui **o nome**: ele não escreve através do link, e
precisa de permissão no diretório, não no arquivo. Um link rígido 0444 para um
objeto do store sobrevive a um `replace` — o objeto mantém o seu próprio nome e
o caminho publicado passa a ser um arquivo novo.

Procurando toda primitiva de escrita em `src/` (`write_text`, `write_bytes`,
`open(...,'w')`, `to_csv`, `savefig`, `replace`, `shutil.copy*`, `os.link`) e
classificando pelo destino, estes são os caminhos que podem cair sobre um
artefato já publicado:

| Consumidor | O que faz | Como escreve |
| --- | --- | --- |
| `compound_tables.remove_compound` | remove um composto de uma tabela CSV publicada | `NamedTemporaryFile` na pasta do arquivo, `fsync`, `temporary.replace(path)`; guarda os bytes originais em `.curation/` |
| `redocking_curation` | remove pares curados das tabelas | `storage.write_text` (temporário, `fsync`, `replace`) e `unlink` para remoção |
| `redocking_curation` (desfazer) | restaura o que removeu | `unlink` e então `write_bytes` com o modo original — cria um arquivo novo, não escreve no antigo |
| `result_files` | remove resultados de uma etapa e os restaura | `storage.write_text` para os metadados, `path.replace(backup)` e `backup.replace(path)` |
| `result_sync` | desfaz uma sincronização interrompida | `saved.replace(path)` |

Nenhum abre um artefato publicado em modo de escrita. Isso não é coincidência: a
ADR-008 obriga publicação transacional — temporário, `fsync`, `rename` atômico —,
e os consumidores herdaram a mesma disciplina.

Fora do repositório há os motores. A evidência direta é da
[#40](https://github.com/mpiress/BioMolExplorer/issues/40): um redocking real
(Chimera, obabel, Vina) rodou 306,9 s contra uma entrada que era link rígido
0444 e a estrutura ficou byte-idêntica; e as visões de entrada de
`.input-cache` passaram a ser links rígidos, medidas em 87,5% menos no disco.
Um motor que tentasse escrever na própria entrada é recusado pelo kernel, em vez
de corromper o que outra combinação lê.

## A armadilha conhecida, e ela já custou caro uma vez

O `chmod 0444` vale para o **inode**, não para o nome. Na terceira correção da
#40, ligar o store de checkpoints ao caminho de saída fez a grade DOCK6 exportada
sair `-r--r--r--`: um resultado publicado congelado, sem ganho nenhum. A causa é
que `shutil.copy2` carrega o modo da origem. Qualquer ponto que copie um objeto
para fora precisa de `chmod` explícito depois, ou de
`ContentStore.materialize(..., 'isolated')`, que já grava 0600.

## O que o `put` custa hoje, e por que a adoção por link importa

`ContentStore.put` sempre copia: temporário, `fsync`, confere o digest, `chmod`
0444 e `replace`. Publicar um arquivo de 1 GB custa 1 GB transitório antes de o
caminho publicado virar um link. Para o projeto grande, trazer 1.212.803.764 B de
conteúdo distinto sob gestão por cópia é uma passagem de cópia sobre 1,2 GB; por
link rígido, com o digest conferido no lugar, é zero byte. A ADR-013 decide pela
segunda, o que exige uma capacidade nova no store.

## O que fica para a implementação

Esta medição e a ADR-013 tomam a decisão; nada do caminho de execução foi
alterado aqui. A implementação é a [#59](https://github.com/mpiress/BioMolExplorer/issues/59), nomeada pela ADR — que é exatamente o
que faltou quando a ADR-003 adiou para a ADR-010.
