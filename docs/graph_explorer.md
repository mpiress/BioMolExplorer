# Exploração dos grafos e recursos do Gephi

O botão **Restaurar grafo completo** remove simultaneamente os filtros de
comunidade, componente, identificador, grau, centralidade, escore, vizinhança e
seleção molecular. Também desliga a agregação e ajusta a câmera. A troca entre
Full Graph e MCC usa a mesma limpeza. **Limpar filtros / voltar à rede** mantém
o universo escolhido (Full ou MCC), mas remove todas as suas restrições.

Redes acima de 3.000 nós ou 12.000 arestas usam um fundo raster e uma camada
vetorial para seleção/vizinhos. Todos os nós têm coordenadas e permanecem no
índice de cliques. A cena tem até 4.096 px por dimensão; zoom, busca e inspeção
continuam disponíveis. A cena e a imagem são atualizadas antes das chamadas de
câmera ao retornar de um subgrafo. Coordenadas ausentes de um layout de outro
universo são completadas pelo layout integral salvo.

## Busca exata ou aproximada

Por padrão, **Calcular similaridade** compara todos os pares de fingerprints. A opção **Busca aproximada (pode omitir relações)** usa MinHash LSH para pré-selecionar candidatos; a similaridade RDKit ainda é calculada nesses candidatos. O LSH aproxima Jaccard, portanto só é usado com Tanimoto. Com outras métricas a busca continua exata. A busca aproximada pode omitir relações que superariam o limiar. O explorador informa qual método foi usado, e o relatório JSON exportado registra a escolha. Para uma rede completa no limiar escolhido, deixe a opção desligada.

## Componentes e perfis químicos

Na aba **Componentes**, clique em **Calcular perfil dos componentes**. A tabela paginada mostra identificador, compostos, arestas, densidade, scaffold principal e suporte. Ordene pelos cabeçalhos ou busque `C12`, um código de composto ou SMILES do scaffold. **Incluir compostos isolados** revela os nós sem arestas. **Ver na rede** abre o grupo na aba Rede; **Componente do composto selecionado** localiza o grupo do nó selecionado. **Estruturas** desenha os scaffolds e **MCS** calcula a subestrutura comum para até 500 compostos, com limite de 10 s e interrupção disponível.

O perfil conta o scaffold Bemis–Murcko mais frequente, sem estereoquímica, sobre o maior fragmento de misturas. Suporte é compostos com esse scaffold divididos pelos compostos com SMILES válido; os acíclicos entram no denominador. O rótulo **predominante** exige suporte acima de 50% e pelo menos três compostos no grupo. Empates listam todos os scaffolds líderes. Compostos sem SMILES ou inválidos são contabilizados separadamente. O perfil descreve estruturas, não atividade biológica.

**Mostrar topologia e diversidade** acrescenta **Pontes** (arestas cuja remoção divide o grupo), **Articulações** (nós que mantêm o grupo unido) e **Diversidade** (scaffolds distintos divididos pelos compostos com SMILES válido). Esses dados também entram nos downloads **Baixar perfil dos componentes (CSV)** e **(JSON)**. O cálculo é feito sob demanda e guardado no cache de visualizações, sem reescrever o artefato científico. Se houver empate no maior tamanho, o explorador avisa que o componente 1 foi escolhido pelo menor identificador e que o MCC segue essa escolha.

O MCS é uma subestrutura comum encontrada para os compostos; não é o scaffold mais frequente nem um centroide. A pasta histórica `centroids` guarda o MCS do MCC.

## Sensibilidade ao limiar

**Sensibilidade ao limiar** reconta arestas, componentes, maior componente e isolados no limiar da execução e em +5, +10, +15 e +20 pontos, com corte inclusivo. Apenas limiares iguais ou superiores ao original podem ser consultados: pares abaixo dele não foram gravados. Para reduzir o limiar, execute a similaridade novamente.

## CSVs por componente e entradas de docking

Ao executar **Filtrar por grafos / Filter by graphs**, cada análise passa a
produzir tabelas moleculares independentes na pasta `Molecules`:

| Arquivo | Compostos incluídos |
| --- | --- |
| `<análise>__full_graph.csv` | Grafo completo, incluindo nós isolados, com o componente de cada composto |

Essa tabela é a única fonte indexada de componentes: a coluna `graph_component`
distingue os grupos, e a etapa **não** grava um CSV por componente. O explorador
filtra essa tabela em memória e exporta o subconjunto que você pedir. A
visualização salva relaciona cada componente ao seu número e tamanho em
`component_index`.

A numeração corresponde à visualização daquela análise. Cada CSV conserva
`molecule_chembl_id`, `canonical_smiles` e as demais propriedades moleculares,
acrescentando `degree`, `graph_analysis_id`, `graph_component`, `graph_is_mcc`
e `graph_scope`. A visualização salva relaciona cada subconjunto ao seu arquivo
em `compound_exports`. Análises de entradas diferentes continuam separadas.

Os arquivos também aparecem em **Arquivos desta análise**. Nas configurações de
Vina, DOCK6 ou GNINA, conecte a saída do bloco de grafos à entrada de compostos e escolha
os arquivos desejados no seletor. Os rótulos distinguem **Grafo completo**,
**MCC / LCC · Componente 1** e **Componente N**, mantendo a análise/origem e o
caminho do arquivo. É possível escolher um ou vários subconjuntos; a seleção
salva conserva a identidade dos arquivos ao reabrir o pipeline.

### Enviar um componente a outro bloco

Para usar um componente como entrada de docking ou de ADMET, escreva
`component:N` em **Entidades científicas** na entrada do bloco de destino, com
`N` igual ao número exibido na aba **Componentes**. O filtro lê a coluna
`graph_component` do grafo completo, que é escolhido automaticamente quando a
origem está em modo automático; a união dos MCCs (`molecules.csv`) não registra
componentes e é recusada com essa explicação. Cada componente recebe sua própria
entrada em cache, então dois blocos com componentes diferentes não compartilham
a mesma tabela normalizada. O filtro antigo `community:N` continua válido e lê a
mesma coluna.

Quando o maior componente empata em tamanho com outro, a aba **Componentes**
avisa: o componente 1 foi escolhido pelo menor identificador, e o escopo MCC
segue essa escolha. Nesse caso, selecione explicitamente o componente desejado
em vez de confiar no MCC.

Tabelas de arestas (`source,target,value`) continuam disponíveis nos resultados,
mas não são apresentadas como saídas moleculares do bloco. Um grafo calculado
somente com arestas externas precisa da tabela de compostos com SMILES para
que seus subconjuntos possam ser usados em docking.

Os CSVs anteriores `<análise>.csv` e `molecules.csv` são preservados para
compatibilidade: o primeiro contém o MCC daquela análise; o segundo é a união
dos MCCs, **não** o grafo completo. Seus rótulos deixam isso explícito.
Para obter os novos subconjuntos em projetos antigos, execute novamente o bloco
de grafos; resultados já salvos não são reescritos retroativamente.

## Recursos disponíveis

Os recursos foram comparados com o [guia oficial do Gephi](https://gephi.org/quickstart/)
e o [catálogo de layouts](https://docs.gephi.org/desktop/Plugins/Layout/).

| Recurso | BioMolExplorer |
| --- | --- |
| Overview / navegação | Full, MCC, componentes, comunidades, ego de 1–3 passos, busca, zoom, ajuste, tela ampliada, investigação 2D/3D |
| ForceAtlas2 | Implementação CPU determinística, atração linear ou LinLog, massas grau + 1, gravidade e velocidade adaptativa; repulsão exata; 80 iterações |
| Fruchterman–Reingold | Rede até 1.500 nós / 20.000 arestas, ou cálculo por componente com empacotamento |
| Outras organizações | Circular/anéis, concêntrica por grau, Random (semente 42), Kamada–Kawai, BFS exploratória e grupos Louvain |
| Aparência / ranking | Cor por métrica ou grau; tamanho por métrica ou uniforme; Viridis, verde–amarelo e azul–vermelho |
| Aparência / partições | Cor por comunidade, componente ou origem, IDs e contagens na legenda paginada |
| Preview | Exibição de códigos, arestas e contornos dos componentes; seleção destaca vizinhos |
| Filtros | Identificador, componente, comunidade, intervalo de grau, centralidade (incluindo k-core), escore, ego e propriedades moleculares |
| Estatísticas e ranking | Grau, centralidade de grau, betweenness, closeness, eigenvector, PageRank, k-core, clustering e triângulos |
| Estatísticas globais | Densidade, componentes, isolados, grau médio, clustering médio, modularidade, assortatividade, diâmetro e caminho médio do LCC |
| Data Laboratory | Tabelas de nós e arestas, busca, ordenação, 50 registros por página, investigação por composto e CSV completo da seleção pesquisada |
| Exportação | CSV, relatório JSON, SVG e PNG com legenda; GEXF e GraphML com propriedades e métricas calculadas |
| Comunidades | Louvain sem pesos, resolução 1, semente 42; agregação preserva todos os grupos e abre os compostos ao clicar |

ForceAtlas2 segue as leis de força descritas por
[Jacomy et al. (2014)](https://doi.org/10.1371/journal.pone.0098679).
Esta implementação tem execução finita e não usa o motor interativo nem a
aceleração Barnes–Hut do Gephi. Os layouts por forças trabalham por componente
até 1.500 nós / 20.000 arestas, com orçamento total de 8 milhões de pares por
iteração. Componentes acima desse orçamento usam anéis e exibem um aviso. Nenhum
composto é amostrado ou retirado. As posições não serão idênticas às do Gephi.

Os cálculos de centralidade mantêm os limites informados no painel e na ajuda
do ranking. Louvain é permitido até 100.000 nós / 500.000 arestas, inclusive nas
redes do experimento Alzheimer que excediam o limite anterior. Triângulos e
clustering por nó estimam antes o custo da contagem — a soma, sobre cada aresta
orientada por grau, da menor vizinhança envolvida — e só calculam se ele ficar
em até 20 milhões; acima disso, o painel pede um componente ou comunidade. O
clustering médio das estatísticas globais exige até 5.000 nós e 20.000 arestas.
Diâmetro e
caminho médio descrevem explicitamente o LCC, até 1.500 nós / 20.000 arestas.
Métricas indisponíveis aparecem como `—` e recebem cor cinza.

## Interpretar cores e exportar

A barra contínua mostra zero, ponto médio e máximo da métrica **no universo
antes dos filtros**, para conservar a comparação ao abrir comunidades. Na
paleta verde–amarelo, verde representa valores baixos e amarelo o máximo. Na
Viridis, os valores baixos são roxos. Tamanho e cor têm seletores independentes.
O contorno azul indica pertencimento ao MCC. Cores de partições são categorias,
sem ordenação de importância; quando a paleta se repete, os IDs distinguem os
grupos. Para mais de 90 categorias, a imagem exportada mostra as primeiras 90;
a interface tem paginação e os dados completos ficam nos relatórios/arquivos.

SVG e PNG exportam toda a rede desenhada, mesmo quando a interação usa fundo
raster. GEXF e GraphML exportam o subgrafo molecular filtrado, preservam o escore
como atributo e não o convertem em distância ou peso topológico. GEXF inclui
posição, cor e tamanho no [formato de visualização do Gephi](https://docs.gephi.org/desktop/User_Manual/Import/GEXF_File_Format/).
GraphML inclui os mesmos dados como atributos; a aplicação importadora pode
exigir selecionar esses atributos para aplicar a aparência. Para exportar
compostos a partir da agregação, abra primeiro a representação individual.

Recursos que dependem de dados ou motores ausentes não são simulados: linha do
tempo exige observações temporais reais; layouts geográficos exigem coordenadas;
OpenOrd/Yifan Hu, edição destrutiva da rede, plugins Java e projetos `.gephi`
continuam no Gephi. GEXF permite continuar a investigação nessa aplicação.
