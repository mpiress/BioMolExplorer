# ADR-011 — Recuperação de dados para visualização

- **Status:** Aceita
- **Data:** 2026-12-04
- **Fase:** PHASE-06 (#13)
- **Requisitos:** REQ-VIS-001, REQ-VIS-002, REQ-VIS-003, REQ-VIS-004, REQ-PERF-005, REQ-TEST-005, AC-06-01, AC-06-02, AC-06-03, AC-06-04
- **Autores e revisores:** Michel

## Contexto

A issue pede que os painéis prioritários sejam escolhidos pelas medições. A
PHASE-00 mediu a leitura de tabelas. Os painéis não tinham medição, por isso
esta fase começa por ela. `scripts/benchmark_dashboards.py` reproduz cada
projeto de referência sob outra raiz e chama, na ordem da tela de resultados,
a operação por trás de cada painel. Ele mede a primeira chamada de um processo
novo e a mediana das cinco seguintes, e conta `rglob`, `glob`, `iterdir` e
`os.walk`. O banco do usuário é aberto somente para leitura.

O que as medições mostraram não estava no endereçamento, e sim no código comum
que todas as telas usam:

| Achado | Onde | Custo medido (projeto grande) |
| --- | --- | --- |
| Nomear a origem de cada arquivo renomeava o catálogo inteiro, a cada arquivo | `ResultOrigins.describe`, chamado em laço pela lista de arquivos, pelas escolhas de ADMET e grafo, pela seleção de entradas e pelas tabelas de compostos | Listar a etapa de 15.258 poses do DOCK6: cerca de 1 h 40 min por chamada; a sessão expirava antes do fim. 3.267 arquivos: 290 s |
| Cada pedido decodifica a execução e faz uma cópia profunda dela | `project_run` em `get_result_run` | 2,5 s de cópia em toda chamada, numa execução de 675 MB; um cenário de redocking decodificava a execução quatro vezes |
| A verificação de reuso relia todos os arquivos ao abrir a aba | `published_results.verify`: o cache de digests (16.384 entradas) é menor que os mais de 30.000 artefatos verificados, e cada arquivo era resolvido e verificado várias vezes | Abrir a aba de resultados: 11,4 s, com 28 `glob` nos modelos empacotados |
| Imagens derivadas refeitas a cada pedido | EGG do ADMET, relatório do grafo | 6,8 s e 2,7 s |

As cenas moleculares já eram carregadas sob demanda: uma pose ou estrutura
por pedido, em 15 a 45 ms. As tabelas já eram paginadas e filtradas pela
camada de dados da PHASE-05.

## Alternativas consideradas

| Alternativa | Vantagens | Desvantagens | Evidência |
| --- | --- | --- | --- |
| A — Nomeação em lote: materializar as rotas de todos os arquivos pedidos e nomear o catálogo uma vez *(selecionada)* | Custo linear; mesma saída que a nomeação um a um | Os prefixos de identificador passam a ser os do conjunto completo | Comparação dourada: 22 visões idênticas |
| B — Gravar os nomes públicos na publicação e só lê-los | Nenhum custo de leitura | Muda a gravação (ADR-012, PHASE-07); execuções antigas continuariam lentas | — |
| C — Memória da verificação válida por uma passada de `catalog()` *(selecionada)* | Mesma força de prova; mesma premissa que `_PARENTS` já usava | Um arquivo alterado durante a verificação só é visto na próxima | Aba de resultados medida |
| D — Cache persistente da verificação entre aberturas | Abertura quase instantânea | Teria de carimbar todos os arquivos verificados para ser seguro, e falharia em silêncio se esquecesse um | — |
| E — Projeção rasa quando a execução acabou de ser decodificada *(selecionada)* | Elimina a cópia sem mudar o resultado | Exige que quem chama declare que o objeto é seu | `project_run` só substitui campos de primeiro nível |
| F — Cache em memória das execuções decodificadas | Uma decodificação por processo | 675 MB de JSON viram vários GB de objetos Python; invalidação por revisão em cada leitor | — |
| G — Cache de visualizações em arquivos, sob `.biomolexplorer/cache/views` *(selecionada)* | Descartável, fora dos artefatos e do histórico, mesmo lugar dos índices de tabela; sobrevive ao reinício | Ocupa disco; precisa de limite | — |
| H — Cache de visualizações no SQLite do workspace | Transacional | Imagens de centenas de KB no banco autoritativo; uma corrupção não é mais descartável | — |

## Solução selecionada

### Painéis prioritários e padrão de acesso

| Painel | Consulta | Página | Campos sob demanda |
| --- | --- | --- | --- |
| Aba de resultados | `list_result_runs(limit=1)` e `available_results`, uma verificação por abertura com memória da passada | Execuções: 1 (aba) e 100 (editor de blocos) | Registros de artefato só na etapa expandida |
| Arquivos de uma etapa | `ResultFiles.files`: execução decodificada uma vez, registros do estágio reaproveitados, origens nomeadas em lote | Lista completa da etapa | Conteúdo só no download ou na cena |
| Tabelas de compostos, docking e consenso | Leitores da PHASE-05 e `QueryService.table`; ordenação, busca e filtro no índice (ADR-007) | 25 linhas (até 100) | Pose e estrutura só na cena de uma linha |
| Cena de docking e de redocking | Uma linha ou uma simulação; a lista do redocking e os arquivos de uma simulação vêm da mesma listagem | 1 cena | Receptor, pose e referência lidos ao abrir |
| ADMET (gráfico EGG) | Modelo do conjunto autorizado; imagem pelo cache de visualizações | Conjunto inteiro (já filtrado por subconjunto) | Imagem gerada no primeiro pedido |
| Grafo | `QueryService.graph` e `graph_png` por ocorrência; imagem pelo cache | Grafo inteiro (limite de 25 MB) | Imagem e enriquecimento sob demanda |
| Dinâmica molecular | `QueryService.md_pairs` e `md_dashboard` por ocorrência | Pares da seleção atual | Painel de um par ao abri-lo |

A tela de resultados continua usando o endereço físico (execução, etapa,
arquivo) que a listagem autorizada lhe entrega, e se beneficia das mesmas
correções, porque o serviço e a tela chamam os mesmos leitores. Migrar a tela
para ocorrências fica para uma fase seguinte.

### Pré-carregamento

Não há pré-carregamento da próxima cena nem da próxima página. A issue pede
pré-carregamento só se as medições mostrarem benefício, e elas mostram cenas
de 15 a 45 ms e páginas mornas de 7 a 220 ms; a primeira página de uma tabela (até 1 s) é a construção do índice, que pré-carregar a página seguinte não evitaria.

### Cache de visualizações

`view_cache.ViewCache` guarda bytes derivados (hoje o EGG do ADMET e o
relatório do grafo) em `<projeto>/.biomolexplorer/cache/views`.

- **Chave:** SHA-256 de cada arquivo-fonte, parâmetros da visão (etapa,
  caminho, subconjunto), nome e versão do renderizador, versão do
  BioMolExplorer, revisão da execução e revisão do projeto. As revisões entram
  porque os nomes da execução rotulam a imagem.
- **Invalidação:** nenhuma entrada é apagada para invalidar. Uma mudança da
  fonte, uma curadoria, uma edição do bloco ou um renderizador novo produzem
  outra chave.
- **Corrupção:** cada entrada guarda o tamanho e o SHA-256 do conteúdo. Uma
  entrada truncada, alterada ou ilegível é apagada e refeita.
- **Limite:** 256 entradas, as menos usadas saem primeiro. A limpeza lista o
  diretório do cache uma vez a cada 32 gravações, nunca os resultados.
- **Autorização:** é verificada antes da consulta ao cache, em todo pedido.
- **Falha de disco:** um cache que não pode ser gravado só perde a
  aceleração; a imagem é devolvida.

### Varreduras de diretório

As operações de rotina dos painéis não chamam `rglob`, `glob` nem `os.walk`,
e um teste verifica isso. As varreduras que restam em `ui/app.py`,
`graph_inputs.py` e `md_inputs.py` listam uma pasta que o usuário digitou na
configuração de um bloco, para a qual não há catálogo. A de `docking_data` é do
cálculo do consenso, não da exibição. As de `molecular_adapters` calculam o
digest do software instalado.

## Justificativa

O critério de aceite pede melhora medida sobre a linha de base, e a linha de
base mostrou que o tempo estava no código comum, não no endereço. Corrigir o
código comum melhora a tela e o serviço ao mesmo tempo, sem mudar o contrato de
interação que a tela já tem: ordinais compartilhados entre paginação, cena e
curadoria, clique e passagem do mouse, downloads com nome público.

## Compromissos

- A nomeação em lote dá a cada arquivo os prefixos de identificador do
  conjunto descrito, e não os do conjunto parcial que existia quando ele foi
  descrito. Antes, os nomes dependiam da ordem da listagem; agora não.
- A memória da verificação supõe que os arquivos não mudam durante uma
  passada de `catalog()`, a mesma premissa que a resolução de diretórios já
  fazia.
- `project_run(..., fresh=True)` só pode ser usado por quem acabou de
  decodificar a execução e não guarda outra referência a ela.
- O cache ocupa até 256 imagens por projeto, algumas centenas de KB cada.

## Implicações científicas

Nenhum valor científico muda; a comparação dourada confere listas, tabelas,
cenas, modelos e imagens. Uma correção de reprodutibilidade: o relatório PNG
do grafo desenhava os nós do maior componente na ordem de um conjunto Python,
então a sobreposição dos nós variava com `PYTHONHASHSEED`. Agora ele desenha na
ordem do grafo. As posições, as cores e as métricas são as mesmas, e a imagem
passa a ser idêntica entre processos.

## Implicações de migração

Nenhuma. O cache é derivado e descartável, e nenhuma gravação de resultado
muda.

## Requisitos de validação

- `tests/test_visualization_retrieval.py`: nomeação em lote equivalente à
  nomeação um a um e executada uma vez por lote; listagem com uma
  decodificação; memória da verificação; cache de visualizações (acerto, falha
  após mudança da fonte, da revisão e dos parâmetros, reconstrução após
  corrupção, disco sem escrita, limite de entradas, autorização antes do
  cache); listagem dos modelos sem varredura.
- `tests/test_data_access.py` (`VisualizationQueryTests`): grafo e MD por
  ocorrência equivalentes aos leitores, autorização, e operações de rotina sem
  `rglob`, `glob` nem `os.walk`.
- `scripts/benchmark_dashboards.py`: latência antes e depois nos quatro
  projetos de referência
  ([relatório](../validation/phase_06_visualization_2026-12-03/README.md)).
- A suíte completa passa sem falha nova.

## Desvios da especificação de referência

- A tela de resultados não foi migrada para endereçamento por ocorrência. O
  serviço ganhou grafo e MD por ocorrência, e a tela usa os mesmos leitores
  corrigidos. Decisão de escopo registrada com o mantenedor.
- Não há pré-carregamento, pelas medições acima.
- O cache cobre as imagens. Os modelos de grafo e de ADMET são lidos do
  arquivo a cada pedido, porque o custo deles era a decodificação da execução,
  já removida.
