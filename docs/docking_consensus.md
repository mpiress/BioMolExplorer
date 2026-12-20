# Consenso de docking: modelo matemático e interpretação

[Portal de documentos](../index_doc.html) · [English](en/docking_consensus.md) · [Parâmetros da API](backend_usage.md#api-consensus)

O bloco **Docking consensus** transforma as avaliações das fontes de ranqueamento conectadas — AutoDock Vina, DOCK6 e GNINA — em uma lista única de prioridades **por composto**. O modelo implementado é `target-balanced-ecr-v1`, definido por `consensus_model.py`, com `TAU = 0.1`. Este guia explica exatamente o cálculo atual, com exemplos reproduzíveis, sem alterar o algoritmo.

O modelo aceita **qualquer número de fontes**. Duas fontes ascendentes reproduzem coluna por coluna o resultado publicado de dois motores: a generalização é uma porta mais larga para a mesma matemática, não uma formulação nova. Por isso as seções abaixo falam em fonte, e não em motor: uma fonte é um fluxo nomeado de observações pontuadas com uma direção de ordenação declarada, e o modelo não supõe quantas existem nem o que o número significa.

**Leitura rápida:** o score bruto indica a avaliação de uma fonte; o rank indica a posição relativa do composto dentro daquela fonte; a relevância transforma esse rank para uma escala adimensional; o consenso é a média das relevâncias das fontes conectadas. **Dentro de cada fonte, o melhor score é o que a direção declarada diz; maior relevância/consenso é sempre melhor.** O valor final não é energia, probabilidade de ligação, p-valor nem confiança estatística calibrada.

## 1. O problema que o modelo resolve

Vina, DOCK6 e GNINA usam funções de pontuação diferentes. Seus valores não devem ser somados ou promediados diretamente como se tivessem a mesma calibração. Duas métricas do GNINA sequer apontam para o mesmo lado: `CNNscore` e `CNNaffinity` são melhores quando maiores, enquanto uma energia empírica é melhor quando menor. Mesmo dentro de uma fonte, alvos distintos podem produzir distribuições diferentes. O BioMolExplorer compara posições relativas **separadamente em cada combinação fonte/alvo**, depois agrega essas informações.

Se 1.000 compostos forem avaliados nos mesmos três alvos por todas as fontes conectadas, há 3.000 avaliações por fonte, mas o consenso retorna **1.000 linhas**. Isso exige que cada composto tenha pelo menos um par composto/alvo que satisfaça a política de pareamento da seção 7. Sem qualquer par qualificado, a operação informa que não há interseção; não inventa resultados.

O bloco não realiza docking, preparação de estruturas, minimização ou geração de footprint. Ele usa os scores e as referências estruturais já produzidos.

## 2. Notação e dados necessários

| Símbolo | Significado |
| --- | --- |
| i | Identificador do composto, em `molecule_chembl_id` |
| e | Fonte de ranqueamento: `vina`, `dock6`, `gnina` ou outra declarada |
| S | Quantidade de fontes conectadas |
| d_e | Direção da fonte e: ascendente (menor é melhor) ou descendente (maior é melhor) |
| t | Identificador do alvo, em `receptor_id` |
| x_iet | Melhor score bruto observado para o composto i na fonte e e alvo t, segundo d_e |
| N_et | Número de compostos distintos observados naquela fonte/alvo |
| r_iet | Rank de x_iet, começando em 1 e usando média em empates |
| q_iet | Rank normalizado entre 0 e 1 |
| p_iet | Relevância exponencial do composto naquela fonte/alvo |
| T | Quantidade de alvos na união das entradas de todas as fontes |
| c_ie | Fração dos T alvos com observação para o composto i na fonte e |
| R_ie | Relevância global do composto na fonte e, após agregar os alvos |
| C_i | Consenso final: média das S relevâncias globais do composto |

A direção pertence à fonte, não ao modelo. Internamente, uma fonte descendente tem seus scores orientados por `x → -x` antes de qualquer ordenação (`Source.orient`), de modo que rank 1 continua significando "melhor" nas duas direções. **O valor bruto exportado não é negado**: a coluna `<fonte>_raw` conserva o número que a fonte publicou, com o sinal que ela publicou.

As linhas precisam identificar corretamente composto, alvo e score finito. Os identificadores são correspondências textuais: o modelo não descobre que `AChE`, `ACHE` e `4M0E_A` representam o mesmo alvo. Uma identificação ausente/ambígua compromete a comparação; um rótulo vazio não permite interpretar biologicamente aquela categoria.

Os SMILES isoméricos não vazios são canonizados para conferir a identidade: o mesmo código com estruturas ou estereoisômeros diferentes causa erro. Se o SMILES não foi fornecido, o modelo não reconstrói a estereoquímica nem comprova a identidade estrutural apenas pelo código. Códigos diferentes não são fundidos automaticamente.

### Exemplo mínimo do formato de entrada

Para reproduzir o exemplo 1, as tabelas podem estar em `Vina/docking_results.csv` e `Dock6/docking_results.csv` sob a pasta de entrada. Os nomes de fonte são `vina` e `dock6`. Uma campanha com GNINA acrescenta `Gnina/docking_results.csv`, conectada à porta `base_gnina_path`; o nome da fonte é `gnina`.

Tabela Vina:

```csv
molecule_chembl_id,canonical_smiles,receptor_id,engine,score
A,CCO,T,vina,-9
B,CCC,T,vina,-8
C,CCN,T,vina,-7
```

Tabela DOCK6:

```csv
molecule_chembl_id,canonical_smiles,receptor_id,engine,score
A,CCO,T,dock6,-30
B,CCC,T,dock6,-40
C,CCN,T,dock6,-20
```

Tabela GNINA, ranqueada por `CNNscore`, em que **maior é melhor**:

```csv
molecule_chembl_id,canonical_smiles,receptor_id,engine,score,ranking_metric,ranking_direction
A,CCO,T,gnina,0.90,CNNscore,descending
B,CCC,T,gnina,0.40,CNNscore,descending
C,CCN,T,gnina,0.95,CNNscore,descending
```

A coluna `score` de cada tabela é a métrica pela qual aquele bloco ranqueou, e `ranking_direction` diz para que lado ela aponta. O consenso **lê a direção da própria tabela** (`wrappers/docking.gnina_direction`), em vez de perguntá-la de novo no formulário: uma segunda resposta poderia contradizer os números já gravados na coluna. Uma pasta de poses sem tabela, ou uma tabela sem a coluna, é tratada como ascendente, que é o que a energia empírica lida por `docking_data.score` significa. As demais métricas do GNINA continuam gravadas na mesma tabela (`CNNscore`, `CNNaffinity`, `minimizedAffinity`, `CNNvariance`) para auditoria, mas apenas `score` entra no cálculo.

Esses arquivos demonstram o cálculo dos fatores. Não incluem anexos estruturais: para abrir 3D/footprint, as entradas reais precisam conservar os respectivos arquivos e referências de origem. **Ausência de observação significa ausência da linha do par**, não preencher `score` com texto vazio, NaN ou infinito; linhas com score não numérico/não finito são inválidas.


## 3. Seleção de observações e população de referência

Antes de normalizar, o algoritmo conserva o melhor score de cada chave `(fonte, alvo, composto)`, segundo a direção daquela fonte. Repetir uma pose ou importar o mesmo resultado em mais de um arquivo não aumenta seu peso. Scores iguais para a mesma chave usam o caminho estrutural como desempate determinístico, sem mudar o valor numérico.

A normalização usa todos os compostos observados em cada fonte/alvo, **inclusive aqueles que depois não forem elegíveis para a saída final**. A elegibilidade é aplicada à lista final: é necessário pelo menos um alvo que satisfaça a política de pareamento (seção 7). Assim, populações diferentes entre fontes podem gerar ranks diferentes mesmo para um composto compartilhado.

T é a união dos alvos encontrados nas entradas de **todas** as fontes, não apenas a interseção dos alvos completamente avaliados. Um alvo presente somente em uma fonte participa da política de cobertura e, portanto, reduz a cobertura das demais. Por isso, confira a correspondência e a completude dos conjuntos antes de interpretar o ranking.

## 4. Normalização ordinal por fonte e alvo

Os scores x são orientados pela direção da fonte e ordenados em ordem crescente: numa fonte descendente, `-x` é o que entra na ordenação, de modo que o maior score original fique em primeiro. O melhor recebe rank 1. Quando os valores empatam, usa-se a média das posições ocupadas pelo empate:

```text
r_iet = média das posições de x_iet na ordenação crescente
q_iet = (r_iet - 1) / max(N_et - 1, 1)
```

Com N>1, q=0 indica a primeira posição e q=1 a última. Se quatro compostos têm scores `[-10, -8, -8, -6]`, os ranks são `[1, 2.5, 2.5, 4]` e q é `[0, 0.5, 0.5, 1]`. O identificador não resolve artificialmente um empate energético nesta etapa.

Casos especiais:

- **Um composto:** N=1, r=1 e q=0. Isso indica somente que não há concorrentes observados.
- **Todos empatados com N>1:** r=(N+1)/2 e q=0.5 para todos. A distribuição não permite discriminação entre compostos.
- **Score positivo:** permanece positivo na ordenação. Não é substituído por zero nem convertido para valor absoluto.
- **Score ausente:** não recebe energia inventada; seu tratamento ocorre na agregação descrita adiante.
- **NaN/infinito:** são recusados como scores não finitos.

A transformação usa a ordem, não a distância energética. Uma transformação estritamente crescente dos scores preserva os ranks. Isso reduz dependência de unidade/escala e da magnitude dos extremos, mas descarta a informação de quanto duas energias diferem. Acrescentar ou remover concorrentes pode mudar N e os ranks normalizados; relevâncias de execuções com bibliotecas diferentes não são diretamente comparáveis.

## 5. Relevância exponencial e relação com ECR

O ECR publicado por Palacio-Rodríguez et al. usa contribuições exponenciais de ranks e sua soma entre funções de pontuação. Na expressão original, cada contribuição tem a forma `(1/σ) × exp(-r/σ)`. O BioMolExplorer **adapta essa ideia**, usando rank reescalado e uma relevância relativa adimensional; não afirma reproduzir literalmente a densidade original. A agregação multialvo abaixo é uma política adicional da plataforma. [Fonte primária do ECR](https://doi.org/10.1038/s41598-019-41594-3).

```text
τ = 0.1
p_iet = exp(-q_iet / τ)
```

Para N>1, a mesma expressão pode ser escrita como `p = exp(-(r-1)/(τ × (N-1)))`: o melhor rank recebe 1 e não é usado o prefator de densidade do ECR original.

τ é fixo na implementação atual; não há controle desse parâmetro no formulário. Não é um corte que remove automaticamente 90% das moléculas. Todos os compostos elegíveis continuam na saída; o decaimento concentra a relevância relativa nos melhores ranks.

| q | Relevância p = exp(-q/0.1) |
| --- | --- |
| 0.0 | 1.000000 |
| 0.1 | 0.367879 |
| 0.2 | 0.135335 |
| 0.5 | 0.006738 |
| 1.0 | 0.000045 |

As relevâncias não somam necessariamente 1. Logo, p não é uma probabilidade. Um singleton recebe p=1 sem demonstrar afinidade; uma distribuição constante com mais de um composto recebe `exp(-5) ≈ 0.006738` para todos, não zero. O [estudo de combinação de poses e ranks](https://pubs.rsc.org/en/content/articlehtml/2021/ra/d1ra05785e) exemplifica o uso de uma escala exponencial de 10% da biblioteca; isso não demonstra que a adaptação atual seja universalmente ótima.

## 6. Agregação de alvos e tratamento de dados ausentes

Para cada composto/fonte, contamos os alvos em que há observação. Um alvo ausente recebe **q*=1**, correspondente à pior posição relativa, sem preencher um score bruto:

```text
q*_iet = q_iet, se houver observação
q*_iet = 1,     se não houver observação

c_ie = número de alvos observados / T
R_ie = c_ie × exp( -sum_t(q*_iet) / (T × τ) )
```

A forma equivalente torna explícita a média geométrica:

```text
p*_iet = exp(-q*_iet / τ)
R_ie = c_ie × (produto_t p*_iet)^(1/T)
```

O cálculo usa a soma de ranks no expoente, evitando multiplicar diretamente muitos fatores pequenos. Todos os alvos têm o mesmo peso. Com cobertura completa, c=1 e R é a média geométrica das relevâncias por alvo. Com ausência, há duas consequências explícitas: o rank pior é incluído na média e o fator de cobertura reduz o resultado.

**Importante:** esta fórmula depende da média de q*, não de uma variância ou de um termo específico para o pior alvo. Ela não garante um desempenho mínimo em cada alvo. Dois perfis com a mesma média de ranks e cobertura produzem o mesmo R, mesmo que um seja mais desigual. Esse limite é demonstrado no exemplo 4.

## 7. Consenso entre as fontes conectadas

As relevâncias globais das S fontes são combinadas por média aritmética de pesos iguais:

```text
C_i = ( sum_e R_ie ) / S
```

Com S=2 isso é exatamente `(R_i,Vina + R_i,DOCK6)/2`, a expressão publicada. Cada fonte vale `1/S`: não há peso por motor, por confiabilidade declarada ou por tipo de escore. Acrescentar uma terceira fonte **reduz** o peso de cada uma das duas anteriores de 1/2 para 1/3, de modo que valores de C de campanhas com números diferentes de fontes não são comparáveis entre si.

Maior C implica maior prioridade segundo a política implementada. Não existe uma segunda normalização, teste de hipótese ou penalidade explícita de discordância entre fontes. Uma fonte pode compensar parcialmente as outras: `(0.9 + 0.1)/2` e `(0.5 + 0.5)/2` produzem 0.5. Consenso não significa, por si só, concordância entre as poses ou entre as energias.

A ordenação final usa C decrescente e, em empate exato, o identificador do composto em ordem textual crescente. O código não calcula intervalo de confiança, erro-padrão ou significância estatística para C.

### 7.1 Uma fonte por modelo, e por que as métricas do GNINA são uma só

O GNINA publica três números por pose — `CNNscore`, `CNNaffinity` e `minimizedAffinity` — e todos saem da mesma passagem da mesma rede. Tratá-los como evidências independentes deixaria **um modelo votar três vezes** numa média que supõe fontes distintas. Por isso a porta `base_gnina_path` produz **uma** fonte chamada `gnina`, e `gnina_engine.metric_sources` recusa entregar mais de uma métrica do mesmo motor a menos que quem chama declare explicitamente a combinação (`allow_correlated`). Quando essa declaração é feita, as fontes passam a se chamar `gnina_CNNscore`, `gnina_CNNaffinity` e assim por diante, e a sobrerrepresentação fica visível nos nomes das colunas em vez de escondida na média.

O mesmo raciocínio vale para o bloco de reavaliação: GNINA reavaliando poses do Vina não é uma medição independente do Vina. As duas fontes compartilham a geometria; o que diverge é apenas a função que a pontua.

### 7.2 Política de pareamento: quantas fontes precisam ter visto o composto

Um par `(alvo, composto)` qualifica segundo `pairing`:

| Política | Regra | Para que serve |
| --- | --- | --- |
| `all` (padrão) | Todas as S fontes observaram aquele par | A política publicada: um composto que qualquer fonte não viu não recebe linha |
| `any-two` | Pelo menos `min(2, S)` fontes observaram aquele par | Uma fonte ausente de parte da campanha não apaga a evidência das outras |

O composto entra na saída quando **pelo menos um** de seus pares qualifica. Nenhuma das políticas inventa score: a ausência continua recebendo q*=1 e reduzindo a cobertura, como na seção 6. A diferença está em quem recebe linha, não em como a linha é calculada — o exemplo 6 mostra as duas políticas sobre os mesmos dados.

Com S=1, `any-two` exige uma fonte (`min(2, 1)`), isto é, não exige nada além da observação em si: uma fonte única não tem com quem parear, e o resultado é a própria relevância daquela fonte, sem consenso nenhum. A interface avisa quando apenas um motor está conectado, justamente porque essa linha não é um consenso.

### 7.3 Precedência de pose: qual fonte fala pela linha

Uma linha de consenso cita **uma** pose. Com dois motores a escolha era implícita: o exportador escrevia `dock6_pose or vina_pose` e o footprint seguia o DOCK6 em silêncio. Com três fontes não sobra resposta implícita, então a ordem é declarada em `pose_order`; o padrão `POSE_ORDER = ('dock6', 'vina')` conserva a precedência histórica do par publicado, e fontes fora da ordem ficam atrás das nomeadas, na ordem de declaração. Uma ordem que cite uma fonte inexistente é recusada como erro de configuração, não ignorada.

Footprint e sua procedência vêm **somente** da fonte que fala pela linha, sem alternativa: uma fonte sem footprint deixa a linha sem footprint, em vez de pegar emprestado o do vizinho e apresentar a geometria de outro motor como sendo a desta linha. As poses das demais fontes continuam exportadas em suas próprias colunas `<fonte>_pose`; o que a precedência resolve é de quem é a pose citada e o footprint.

## 8. Exemplos numéricos completos

### Exemplo 1 — um alvo e três compostos

Entradas brutas, com as duas fontes ascendentes — menor valor melhor dentro de cada uma:

| Composto | Score Vina | Score DOCK6 |
| --- | --- | --- |
| A | -9 | -30 |
| B | -8 | -40 |
| C | -7 | -20 |

A população de cada fonte tem N=3. Aplicando ranks, exponencial e média:

| Composto | q Vina | q DOCK6 | R Vina | R DOCK6 | Consenso C |
| --- | --- | --- | --- | --- | --- |
| A | 0.0 | 0.5 | 1.000000 | 0.006738 | 0.503369 |
| B | 0.5 | 0.0 | 0.006738 | 1.000000 | 0.503369 |
| C | 1.0 | 1.0 | 0.000045 | 0.000045 | 0.000045 |

A e B empatam no fator; a ordenação textual coloca A antes de B. O resultado tem três linhas. Na UI, C aparece como `0.000` por arredondamento, embora seu valor interno seja positivo. Não compare `-9` diretamente com `-30`: seus ranks foram calculados em populações e fontes distintas.

### Exemplo 2 — AChE, BChE e BACE1

Considere ranks já normalizados em bibliotecas de 11 compostos por fonte/alvo, de modo que incrementos de 0.1 são possíveis. Para um composto X:

| Alvo | q Vina | p Vina | q DOCK6 | p DOCK6 |
| --- | --- | --- | --- | --- |
| AChE | 0.0 | 1.000000 | 0.1 | 0.367879 |
| BChE | 0.1 | 0.367879 | 0.2 | 0.135335 |
| BACE1 | 0.2 | 0.135335 | 0.3 | 0.049787 |

A cobertura é completa nas duas fontes:

```text
R_X,Vina  = exp(-(0.0 + 0.1 + 0.2)/(3 × 0.1)) = exp(-1) = 0.367879
R_X,DOCK6 = exp(-(0.1 + 0.2 + 0.3)/(3 × 0.1)) = exp(-2) = 0.135335
C_X       = (0.3678794412 + 0.1353352832)/2 = 0.2516073622
```

A tabela exibe aproximadamente Vina `0.368`, DOCK6 `0.135` e Consenso `0.252`. As três avaliações de X se tornam **uma linha**, com detalhes por alvo preservados em `target_scores`.

### Exemplo 3 — um alvo ausente

Um composto tem q=0 em AChE/BChE, mas não foi avaliado em BACE1, em determinada fonte:

```text
q* = [0, 0, 1]
c  = 2/3
R  = (2/3) × exp(-(0 + 0 + 1)/(3 × 0.1))
R  = 0.0237826622
```

Se isso ocorre nas duas fontes, C também vale 0.0237826622. Se a outra fonte tivesse cobertura completa e q=0 nos três alvos, seu R seria 1 e C seria 0.5118913311. Portanto, a ausência é penalizada, mas não equivale a exclusão automática quando existe pelo menos um par qualificado. Se nenhum alvo do composto satisfizer a política de pareamento, ele não é elegível, ainda que cada fonte tenha avaliado o composto em alvos diferentes.

### Exemplo 4 — limite da política de amplitude

| Perfil, com cobertura completa | q por alvo | Média de q | R |
| --- | --- | --- | --- |
| Equilibrado | 0.3, 0.3, 0.3 | 0.3 | 0.049787 |
| Desigual | 0.0, 0.0, 0.9 | 0.3 | 0.049787 |

Não há penalização adicional de dispersão: os dois valores são iguais. Para exigir relevância mínima em todos os alvos, é necessário avaliar os detalhes por alvo e estabelecer um critério científico separado; esse filtro não é aplicado silenciosamente pelo consenso.

### Exemplo 5 — três fontes, uma delas descendente

Um alvo T, três compostos, Vina e DOCK6 ascendentes e GNINA ranqueando por `CNNscore`, em que maior é melhor:

| Composto | Score Vina | Score DOCK6 | CNNscore GNINA |
| --- | --- | --- | --- |
| A | -9 | -30 | 0.90 |
| B | -8 | -40 | 0.40 |
| C | -7 | -20 | 0.95 |

A fonte descendente é orientada por `-x` antes de ordenar, então C é a melhor do GNINA e recebe q=0 ali. Com cobertura completa e S=3:

| Composto | q Vina | q DOCK6 | q GNINA | R Vina | R DOCK6 | R GNINA | Consenso C |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | 0.0 | 0.5 | 0.5 | 1.000000 | 0.006738 | 0.006738 | 0.3378252980 |
| B | 0.5 | 0.0 | 1.0 | 0.006738 | 1.000000 | 0.000045 | 0.3355944490 |
| C | 1.0 | 1.0 | 0.0 | 0.000045 | 0.000045 | 1.000000 | 0.3333636000 |

Os três compostos ficam a menos de 0.005 um do outro: cada um é o melhor segundo exatamente uma fonte e o pior ou intermediário nas outras. Isso é o que uma média de pesos iguais faz com discordância total, e **não** é um empate técnico a ser lido como equivalência — é a informação de que as fontes não concordam. Compare com o exemplo 1, em que as mesmas duas primeiras fontes, sozinhas, davam a A e B fatores de 0.503369. O valor caiu porque o peso de cada fonte caiu de 1/2 para 1/3, não porque os compostos pioraram.

### Exemplo 6 — as duas políticas de pareamento sobre os mesmos dados

Vina e DOCK6 avaliaram os três compostos no alvo T; o GNINA rodou no alvo U, e em nenhum outro. A união tem T=2 alvos.

Com `pairing='all'`, nenhum par `(alvo, composto)` foi visto pelas três fontes: T não tem GNINA, U não tem Vina nem DOCK6. A operação retorna **zero linhas** e informa que não há interseção.

Com `pairing='any-two'`, os pares em T qualificam por Vina e DOCK6, e cada composto recebe linha, com a cobertura de 1/2 que a campanha realmente tem:

| Composto | Cobertura (cada fonte) | R Vina | R DOCK6 | R GNINA | Consenso C |
| --- | --- | --- | --- | --- | --- |
| A | 0.5 | 0.00336897 | 0.00027654 | 0.00027654 | 0.0013073526 |
| B | 0.5 | 0.00027654 | 0.00336897 | 0.00002270 | 0.0012227385 |
| C | 0.5 | 0.00002270 | 0.00002270 | 0.00336897 | 0.0011381245 |

O consenso cai de ~0.33 (exemplo 5, cobertura completa) para ~0.001, duas ordens de grandeza, porque metade dos alvos de cada fonte está ausente e cada ausência entra na média com q*=1 **e** corta a cobertura pela metade. `paired_target_count` vale 1 e `target_count` vale 2, de modo que a tabela declara a diferença. A política decide quem recebe linha; a penalização da ausência é a mesma nas duas.

Essa é a situação para a qual `any-two` existe: um motor que entrou na campanha depois, ou que rodou só em parte dos alvos, não apaga a evidência que os outros produziram. Também é a situação em que o número publicado engana mais facilmente, porque um C de 0.001 compara-se mal com qualquer outro — use `target_count`, as coberturas e `target_scores` antes de ler o ranking.

## 9. Estrutura da tabela final e auditoria

| Coluna/campo | Significado |
| --- | --- |
O esquema é **derivado dos nomes das fontes**: cada fonte `<fonte>` conectada contribui com o mesmo conjunto de colunas, e nada na tabela supõe duas delas.

| Coluna/campo | Significado |
| --- | --- |
| `molecule_chembl_id` | Uma referência por composto elegível |
| `<fonte>` | R_ie global daquela fonte, não a energia bruta (`vina`, `dock6`, `gnina`, …) |
| `normalized_score`, `consensus` | Mesmo C_i final |
| `consensus_model` | Identidade do modelo `target-balanced-ecr-v1` |
| `target_count` | Número T de alvos na união das entradas de todas as fontes |
| `paired_target_count` | Quantos alvos desse composto satisfazem a política de pareamento |
| `<fonte>_target_coverage` | Cobertura daquela fonte, entre 0 e 1 |
| `target_scores` | JSON com alvo, raw scores, ranks normalizados e relevâncias de cada fonte; ausências são null |
| `receptor_id`, `<fonte>_raw` | Contexto representativo salvo, não resultados globais |
| `<fonte>_pose`, `<fonte>_receptor_file`, `<fonte>_reference_file` | Referências estruturais daquela fonte no alvo representativo |
| `footprint_file`, `footprint_origin` | Somente da fonte que fala pela linha (seção 7.3), sem alternativa |

Dentro de `target_scores`, cada alvo traz `<fonte>_raw`, `<fonte>_rank_fraction` e `<fonte>_relevance`. Uma leitura automatizada deve descobrir as fontes pelos nomes das colunas — as chaves `k` para as quais existe `k_raw` — e não assumir `vina` e `dock6`; é assim que a própria tabela de resultados da interface monta suas colunas e seus botões 3D.

O alvo representativo é escolhido entre os alvos qualificados do composto, pela maior soma das relevâncias de **todas** as fontes naquele alvo; o identificador do alvo resolve empates. Essa escolha fornece o contexto estrutural salvo e **não modifica** os fatores globais. Pose, receptor e contexto da linha vêm todos desse mesmo alvo, para que quem lê uma linha não mude de receptor no meio da frase.

As colunas de relevância e o consenso mostram três casas decimais. O cálculo, a ordenação e o CSV conservam a precisão original. Os botões existentes são mantidos e passam a existir um por fonte: com vários alvos, 3D Vina, 3D DOCK6, 3D GNINA e footprint abrem uma combobox pesquisável de alvo; com um alvo, abrem diretamente. O arquivo escolhido deve corresponder ao composto e alvo. Ausência de anexo não autoriza substituir outro alvo nem executar novamente docking para criar o anexo.

## 10. Por que não z-score, min-max ou uma soma de energias?

O modelo atual foi definido para usar ordem relativa em vez da escala energética. Min-max depende das amplitudes/extremos; z-score depende da média e do desvio da população; uma soma direta exige calibração entre fontes, que entre uma energia em kcal/mol e um escore de rede convolucional sequer está definida. Essas alternativas não são calculadas nesta implementação. Isso não prova que o ranking exponencial supere todos os métodos em todos os alvos: a adequação deve ser validada com dados do estudo.

`repulsion_weight` é um argumento legado sem efeito em `consensus_rows`; não muda os pesos das fontes nem aplica correção de repulsão ao fator atual. τ é fixo e os pesos são sempre 1/S. O resultado não inclui bônus de estereoquímica, lipofilicidade, QED, toxicidade ou similaridade estrutural. Compatibilidade estereoquímica verifica identidade quando há SMILES, não uma pontuação extra.

## 11. Como interpretar e validar cientificamente

1. Confira se identificadores de composto/alvo, sinais dos scores e populações de referência estão corretos.
2. Inspecione `target_count`, coberturas e alvos compartilhados; não interprete ausência como medida de baixa afinidade experimental.
3. Use os valores não arredondados para seleção automática; a UI pode mostrar `0.000` para fatores positivos pequenos.
4. Inspecione `target_scores` e poses dos alvos de interesse. O fator global não substitui análise de seletividade, contatos ou qualidade geométrica.
5. Para avaliar utilidade preditiva, use ativos/decoys ou referências experimentais adequadas ao estudo e métricas de enriquecimento previamente definidas. O bloco não calcula essa validação automaticamente.
6. Evite comparar C entre execuções com bibliotecas/targets diferentes sem avaliar a mudança de população. Não traduza C em probabilidade de sucesso clínico ou afinidade absoluta.
7. Confira quantas fontes a execução tinha. C é uma média de 1/S: dois consensos com números diferentes de fontes não são comparáveis, mesmo sobre a mesma biblioteca e os mesmos alvos.
8. Confira a direção de cada fonte na coluna `ranking_direction` da tabela de origem, e qual métrica foi ranqueada. Duas campanhas com GNINA que ranquearam por `CNNaffinity` e por `minimizedAffinity` produziram fontes diferentes, ainda que ambas se chamem `gnina`.
9. Não conte um modelo duas vezes. Métricas do mesmo motor são correlacionadas por construção (seção 7.1), e reavaliar com GNINA as poses do Vina não produz uma segunda medição independente do Vina: a geometria é a mesma, só a função que a pontua é outra.

## 12. Reproduzir a agregação com Python padrão

O exemplo abaixo recebe **q já normalizado**, não energias brutas. Usa somente a biblioteca padrão; não é uma nova API nem executa docking. Os vetores de todas as fontes devem representar a mesma união de alvos, na mesma ordem; use `None` para observação ausente. A direção já foi resolvida ao calcular q, e por isso não aparece aqui.

```python
from math import exp, fsum

def relevance(q_values):
    if not q_values:
        raise ValueError("A união de alvos deve ser não vazia")
    if any(q is not None and not 0 <= q <= 1 for q in q_values):
        raise ValueError("Informe ranks normalizados entre 0 e 1")
    coverage = sum(q is not None for q in q_values) / len(q_values)
    average_rank = fsum(1.0 if q is None else q for q in q_values) / len(q_values)
    return coverage * exp(-average_rank / 0.1)

def consensus(sources):
    factors = {name: relevance(q_values) for name, q_values in sources.items()}
    return factors, fsum(factors.values()) / len(factors)

print(consensus({'vina': [0.0, 0.1, 0.2], 'dock6': [0.1, 0.2, 0.3]}))
print(consensus({'vina': [0.0], 'dock6': [0.5], 'gnina': [0.5]}))
print(consensus({'vina': [0.0, None], 'dock6': [0.5, None], 'gnina': [None, 0.5]}))
```

As três chamadas reproduzem o exemplo 2, a linha A do exemplo 5 e a linha A do exemplo 6:

```text
({'vina': 0.3678794411714422, 'dock6': 0.13533528323661273}, 0.25160736220402746)
({'vina': 1.0, 'dock6': 0.006737946999085467, 'gnina': 0.006737946999085467}, 0.3378252979993903)
({'vina': 0.0033689734995427335, 'dock6': 0.0002765421850739168, 'gnina': 0.0002765421850739168}, 0.0013073526232301892)
```

Os seis exemplos e suas variantes de cobertura foram conferidos contra as funções atuais `consensus_rows` e `ranked_consensus`, sem executar Vina, DOCK6 ou GNINA e sem modificar o código da plataforma. Trata-se de verificação aritmética da documentação, não de validação preditiva ou experimental.

## 13. Referências e origem das decisões

- [ECR, Palacio-Rodríguez et al. (2019)](https://doi.org/10.1038/s41598-019-41594-3): fundamento de combinar ranks exponencialmente.
- [Combinação de consenso de poses e ranks (2021)](https://pubs.rsc.org/en/content/articlehtml/2021/ra/d1ra05785e): exemplo do uso da escala exponencial relativa à biblioteca.
- `consensus_model.py`, `consensus_io.py` e `wrappers/docking.py`: fonte da verdade para a adaptação, deduplicação, cobertura, exportação e modos de finalização implementados. `ranked_consensus` é a forma geral; `consensus_rows(vina, dock6)` continua sendo a grafia do par publicado e é literalmente a forma geral com duas fontes ascendentes.
- `gnina_engine.py`: direções das métricas do GNINA, `CORRELATED` e a recusa de `metric_sources` em entregar duas métricas do mesmo motor sem declaração explícita.
- [Guia dos motores de docking](docking_engines.md): instalação do GNINA, modos de execução, exemplos de consenso híbrido e limites de interpretação por tipo de evidência.
- [Verificação em dados reais](validation/gnina_real_case_2026-12-20/README.md): a forma geral conferida contra o par publicado sobre 1.729 linhas de uma campanha real, com o que ela não sustenta.

A normalização em [0,1], a agregação geométrica entre alvos, a penalização de cobertura, a política de pareamento e a precedência de pose são escolhas explícitas do BioMolExplorer. A documentação distingue essas escolhas dos resultados publicados na literatura; não apresenta o modelo inteiro como fórmula original do ECR.

## Persistência, desempenho e evidências anteriores

O modelo possui identidade científica própria: consensos legados não podem ser
reutilizados como resultados deste cálculo. Mudanças de entradas invalidam o
cache pelos contratos existentes. Resultados Vina/DOCK6 e suas preparações
permanecem reutilizáveis, pois seus algoritmos não foram alterados.

Os testes verificam fórmula fechada, sinais positivos/negativos, invariância de
escala, empates, singleton, cobertura ausente, duplicação, ordem de entrada,
estereoisômeros, contexto estrutural e cardinalidade de 1.000 × 3 alvos. Para a
forma geral, verificam ainda a linha inteira do par publicado contra sua tabela
registrada, ordem de colunas incluída; que a média sobre N fontes é a mesma
média, de modo que repetir uma fonte não muda nada; a direção descendente; as
duas políticas de pareamento, a precedência de pose declarada e a recusa de uma
ordem que cite fonte ausente. Essas verificações não substituem validação
prospectiva com ativos e decoys.

As colunas visíveis de relevância de cada fonte e o consenso apresentam
três casas decimais. Os dados usados para ordenar, calcular e exportar o CSV
conservam sua precisão original; a formatação é aplicada apenas às células.

## Execução e finalização

O transporte das entradas conserva referências absolutas já autorizadas às
estruturas produtoras. Não copia todas as poses para cada entrada; somente as
poses representativas são materializadas na saída do consenso. A entrada Vina
e seu alias legado base_input_path compartilham uma única preparação. Um
manifesto de transporte registra os arquivos estruturais referenciados e suas
assinaturas de dispositivo, inode, tamanho, mtime e ctime, para detectar mudanças.

Quando existe docking_results.csv na raiz da entrada, essa tabela é a fonte
autoritativa, inclusive vazia: a leitura não percorre as árvores de poses.
Diretórios legados continuam usando a resolução anterior como alternativa.

A tabela é publicada atomicamente antes do gráfico. A figura utiliza o backend
Agg diretamente, sem fábrica de janelas; falhas de visualização registram um
consensus_report.json e não invalidam a tabela calculada. Gráficos incompletos
ou antigos são removidos quando essa geração falha.

O worker informa leitura, normalização, agregação, exportação e conclusão.
Atualizações intermediárias persistidas do consenso são limitadas a uma a cada
dez segundos. A confirmação terminal do worker segue diretamente para finalizar
o bloco, evitando regravar todo o histórico como running apenas para publicar
a última mensagem. As demais operações mantêm seu fluxo de atualização.

Validação local: um worker real concluiu com 1.729 compostos em aproximadamente
6,4 segundos, usando scores e anexos existentes, com equivalência dos fatores
calculados e hashes inalterados dos CSVs originais. Essa medição cobre o worker,
não a renderização completa da interface ou a publicação de todo o pipeline.

## Consulta do histórico e uso de memória

A busca de reuso em pipelines com consenso lê provas indexadas por execução,
mantendo no máximo duas execuções decodificadas em memória. O primeiro resultado
válido encerra a busca; somente seus descritores de apresentação são carregados.
A consulta inicial de resultados e a prévia de invalidação também usam essas
provas. As verificações de hashes, parâmetros, entradas, permissões e proveniência
continuam obrigatórias.

A resposta de aceitação do pipeline é capturada antes de iniciar o agendador,
evitando que a resposta da fila incorpore descritores volumosos de resultados
reutilizados. Durante a validação do consenso o bloco aparece como em execução,
com uma mensagem específica de verificação dos resultados disponíveis.

Na auditoria de pipelines com consenso, o JSON integral de cada execução é
preservado como conteúdo imutável em `.history/run-stages`, transferido do SQLite
em blocos de 1 MiB. Execuções inalteradas reutilizam seus conteúdos já arquivados.
O snapshot anterior é referenciado sem ser decodificado novamente. Snapshots
anteriores e arquivos científicos permanecem intactos. Restauração verifica o
SHA-256 e reconstrói os mesmos dados; a exportação explícita converte os snapshots
compactos para o formato portátil já existente. A primeira conversão do histórico
tem custo de leitura e armazenamento; execuções seguintes reaproveitam os blobs.

Validação adicional: um histórico real com 18 execuções e aproximadamente 3,4 GB
de JSON foi consultado sem escrita no banco original, recuperando o cache a partir
de uma execução. Um pipeline isolado com scores de 1.000 compostos em três alvos
produziu exatamente 1.000 linhas e terminou em aproximadamente 4,2 segundos; a
reexecução com cache levou 0,28 segundo, sem iniciar outro worker. Esses tempos
cobrem o pipeline de teste, incluindo auditoria, e não a renderização no navegador.
