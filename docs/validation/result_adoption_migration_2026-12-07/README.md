# A migração dos resultados já em disco — 07/12/2026

Terceira e última parte da [#59](https://github.com/mpiress/BioMolExplorer/issues/59),
que implementa a [ADR-013](../../adr/0013-published-result-management.md). A
primeira entregou a capacidade `adopt` no store
([medida](../store_adoption_2026-12-06/README.md)); a segunda ligou a adoção na
publicação ([medida](../published_result_adoption_2026-12-06/README.md)). Esta
fecha as três pontas que sobraram: os resultados de versões anteriores, que a
publicação nunca vai adotar porque já foram publicados; a contabilidade de bytes
da ADR-010, que a adoção deixou mentindo em dois lugares; e o inventário de
raízes de cache, cuja entrada `project_store` descrevia uma decisão que a #59
tomou.

## Medida principal

| Medida | Valor |
| --- | ---: |
| Projetos migrados, sobre uma cópia do workspace real | **4** |
| Ocorrências examinadas pela simulação | **119.328** |
| Resultados adotados | **21.618** |
| …com um só inode, modo `0444`, digest conferido e resolvidos | **21.618 de 21.618** |
| Divergências encontradas na verificação | **0** |
| Bytes trazidos para gestão sem uma cópia | **1.472,9 MB** |
| Bytes efetivamente liberados pela deduplicação | **17,6 MB** |
| Resultados recusados pelo contrato do seu tipo, deixados como estão | **231** |
| Workspace em uso alterado | **não** (aberto `mode=ro`, nunca como `WorkspaceStore`) |

Evidência completa em [migration_on_a_copy.json](migration_on_a_copy.json).

## As duas chamadas

`store_adoption.plan` só lê e devolve o SHA-256 da lista exata.
`store_adoption.apply` recalcula a lista, recusa se o digest diferir ou se
houver execução ativa, adota em lotes confirmados, registra a ação
`adopt_published` em `lifecycle_actions` e grava a auditoria em
`.history/adoption/<id>.json`. A entrada é
`scripts/catalog_maintenance.py plan-adoption` e `adopt-results`, pelo mesmo
desenho do `compact-history` da #41.

Nada é copiado e nada é apagado. Um resultado cujos bytes divergem da identidade
registrada é **recusado e deixado exatamente como está** — a migração é o
momento errado para decidir o que uma divergência significa.

Ela **não precisa de diário**, e isso vale ser dito em vez de deduzido: cada
passo é atômico e os dois desfechos são consistentes, porque um resultado não
adotado resolve pelo caminho publicado com o digest verificado lá, que é o que
toda versão anterior fazia com todos eles. Uma interrupção deixa o projeto meio
migrado e inteiramente utilizável, e repetir a migração a termina.

## O método, e o que ele não fez

O workspace real tem **34.762** linhas em `content_objects`, **nenhuma** com
`storage_ref` e nenhuma com `size`, e **417.449** linhas em
`artifact_instances`. É esse o estado que a migração existe para fechar.

Nada foi aplicado ali. Um script de preparação fez uma cópia no diretório
temporário: o banco com a API de *backup* do SQLite a partir de uma conexão
`mode=ro`, e as pastas dos projetos **copiadas arquivo por arquivo, nunca por
link rígido**. Depois disso, todo caminho absoluto da cópia foi reescrito para
dentro dela, e o que sobrou apontando para fora foi prefixado para um lugar que
não existe.

Essa última parte não era zelo: a primeira tentativa deixou **929 caminhos da
cópia apontando para arquivos reais** do usuário — os de um projeto excluído,
que eu não havia reescrito porque não o havia copiado. Rodar a migração naquela
cópia teria adotado, no lugar, resultados reais. A verificação que conta quantos
caminhos da cópia ainda resolvem para fora dela é o que pegou isso, e ela passou
a fazer parte do relatório: **0** na cópia usada aqui.

Dos cinco projetos do workspace, quatro têm pasta em disco: um ativo e três
excluídos, que a #40 já havia registrado. A migração recebe um projeto por vez e
não olha para esse sinalizador, então os quatro serviram — três copiados
inteiros e o maior, de 220 GB, por amostra de 20.000 arquivos publicados
distintos.

## Resultado por projeto

| Projeto | Ocorrências | Arquivos | Simulação | Aplicação | Adotados | Recusados |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| grande (amostrado) | 117.479 | 20.000 | 7,0 s | 201,2 s | 19.829 | 171 |
| médio | 1.234 | 314 | 0,1 s | 3,5 s | 1.194 | 40 |
| 2,0 GB | 471 | 471 | 0,1 s | 5,9 s | 463 | 8 |
| 199 MB | 144 | 144 | 0,0 s | 1,4 s | 132 | 12 |

A simulação do projeto grande examinou 117.479 ocorrências em 7,0 s; a aplicação
adotou 98,6 resultados por segundo.

## A prova de que a adoção não custa bytes

A pasta do projeto grande, antes e depois:

| Medida | Antes | Depois |
| --- | ---: | ---: |
| Nomes de arquivo | 20.000 | **39.830** |
| Inodes | 20.000 | **20.001** |
| Bytes que a pasta ocupa | 854.651.239 | 863.946.971 |

19.829 resultados entraram na gestão, 19.829 nomes novos apareceram e o número
de inodes subiu **em um**. Esse um é o arquivo de auditoria da própria migração,
e é também toda a diferença de bytes: 9.295.732 B para uma lista de 20.000
itens. Nos quatro projetos as auditorias somam 10.113.256 B, e é o único
espaço que a migração consome.

Nos outros três projetos a pasta **encolheu**, porque ali havia duplicatas:

| Projeto | Previsto liberar | Liberado de fato | Diferença |
| --- | ---: | ---: | ---: |
| 2,0 GB | 15.213.798 B | 15.005.648 B | a auditoria, 208.150 B |
| médio | 3.017.802 B | 2.478.873 B | a auditoria, 538.929 B |
| 199 MB | 222.502 B | 152.057 B | a auditoria, 70.445 B |

Em cada um, o que a aplicação relatou menos o tamanho da auditoria é exatamente
o que a pasta devolveu.

### Um erro meu que a medição derrubou

A primeira versão contava os bytes **por ocorrência**. No projeto médio ela
prometeu **310,1 MB** liberados e a pasta devolveu **2,5 MB** — uma promessa
cento e vinte e quatro vezes maior do que o fato.

A causa: o mesmo arquivo publicado é indexado por toda execução que o
referencia, e ali 1.234 ocorrências cobriam **314 arquivos**. A segunda e as
demais ocorrências de um arquivo eram cobradas como se cada uma liberasse o seu
tamanho, quando são o mesmo inode. A contagem passou a ser por arquivo: um
inode novo cujo conteúdo o store já tem libera os seus bytes; uma ocorrência a
mais de um arquivo já listado é trabalho a fazer e nada a liberar. Com a
correção, as três previsões acima fecham com o que a pasta devolveu.

Isso virou teste: `test_more_occurrences_of_one_file_free_it_once` insere
ocorrências extras sobre o mesmo caminho publicado e cobra `bytes_reclaimed`
zero e `bytes_managed` igual à soma dos arquivos, uma vez cada.

A previsão continua sendo um limite superior por um motivo diferente e
declarado: ela inclui arquivos que a aplicação pode recusar. No projeto médio
previu 8.359.292 B e aplicou 3.017.802 B, porque 40 recusas levaram duplicatas
consigo.

## As 231 recusas, que são um achado e não um defeito

De 22.000 ocorrências adotáveis, **231** foram recusadas — todas pelo contrato
de conteúdo do seu tipo, a mesma validação que a publicação aplica:

> A tabela não declara as colunas do seu tipo (molecule_chembl_id,
> canonical_smiles): `001_similarity_Tanimoto_selected_fingerprints.csv`

São resultados reais, em disco, cujo tipo registrado no catálogo não corresponde
ao que o arquivo contém — inclusive um `.biomol-view.json` classificado como
tabela de compostos. A divergência é anterior à #59 e a migração não a resolve:
ela recusa, nomeia o arquivo e o deixa gravável onde está. Trazer para a gestão
um resultado que falha o contrato do seu tipo seria congelá-lo somente-leitura
sob uma afirmação que não se sustenta.

## A contabilidade de bytes da ADR-010

A adoção dá dois nomes a cada resultado publicado, e isso separa duas perguntas
que até aqui tinham a mesma resposta. A regra antiga — um inode com mais de um
nome libera zero — é **correta** para uma classe recuperável, que apaga **um**
nome, e nenhuma classe muda. Ela é **errada** para contar o que um conjunto de
arquivos ocupa, e havia dois lugares assim:

| Lugar | O que relatava depois da adoção | O que passa a relatar |
| --- | --- | --- |
| Conjunto protegido da simulação | ~0 bytes, porque todo resultado publicado tem dois nomes | os bytes que o projeto ocupa, cada inode uma vez, mais `inodes` e `shared` |
| Pasta de um projeto excluído (`deleted_projects`) | ~0 bytes, prometendo nada para uma purga que libera tudo | o que a purga libera, cada inode uma vez |

O segundo é o mais grave: é um número que o dono lê antes de decidir purgar.

Medido no projeto de 2,0 GB, antes e depois da migração:

| Conjunto protegido | Antes | Depois |
| --- | ---: | ---: |
| Nomes | 487 | 487 |
| Inodes | 487 | **152** |
| Bytes | 758.552.123 | 743.338.325 |
| `shared` — a parte que o store também guarda | 0 | **627.992.012** |

Os 487 nomes protegidos passaram a cobrir 152 inodes, e os bytes caíram em
15.213.798 — exatamente o que a deduplicação liberou, não um artefato da
contagem. `shared` nomeia a parte paga uma vez para os dois nomes juntos.

Os testes cobrem as duas regras lado a lado: o conjunto protegido e a pasta do
projeto excluído informam os mesmos bytes antes e depois da adoção (a pasta,
mais a auditoria, com um inode novo), e `_entry` continua devolvendo zero para
qualquer um dos dois nomes de um resultado adotado.

## O inventário de raízes

A entrada `project_store` do `scripts/audit_cache_roots.py` dizia que *uma
execução normal não cria esta raiz, porque o ADR-003 se compromete a deixar os
resultados publicados nas pastas das execuções e adia a decisão*. A #59 tomou a
decisão, e a entrada passou a descrever o que a raiz é: todo resultado que uma
execução bem-sucedida publica, adotado por link, com `pipeline` e
`store_adoption` entre os escritores.

Rodado sobre o projeto de 2,0 GB migrado, com a entrada corrigida:

| Medida | Valor |
| --- | ---: |
| `project_store` presente | **sim** |
| Objetos | 128 |
| Objetos que o catálogo conhece | **128 de 128** |
| Bytes da raiz | 627.992.012 |
| `bytes_on_disk` | 627.992.012 |
| `bytes_shared_outside` | **627.992.012** |

`bytes_shared_outside` igual ao total é a afirmação inteira: **cada byte da raiz
tem um nome fora dela**. A raiz não guarda uma cópia de nada; ela é o segundo
nome do resultado publicado. A classificação do inventário — "raízes que não
duplicam nada" — deixa de valer porque a raiz estava vazia e passa a valer por
construção.

Evidência: [roots_after_migration.json](roots_after_migration.json).

## O que fica

Nada da #59. A `index --adopt` do `legacy_index` continua existindo para um
projeto de versão anterior que ainda precisa ser indexado, e a sua documentação
foi corrigida: desde a ADR-013 ela não copia bytes.
