# Integração das visualizações: PHASE-06 — 04/12/2026

PHASE-06 de #6 ([#13](https://github.com/mpiress/BioMolExplorer/issues/13)),
sobre a camada de acesso da [PHASE-05](../phase_05_data_access_2026-12-02/README.md).
Branch `feat/phase-06-visualization`, a partir de `origin/test`. A decisão da
fase está em [ADR-011](../../adr/0011-visualization-data-retrieval.md).

| Medida | Antes | Agora |
| --- | --- | --- |
| Listar os arquivos da etapa DOCK6 (15.258 arquivos) | cerca de 1 h 40 min por chamada | **6,5 s** |
| Listar os arquivos da etapa Vina (5.460 arquivos) | 1.990 s (acima do limite de 300 s no benchmark) | **3,0 s** |
| Listar os compostos recuperados (3.267 arquivos) | 290 s | **1,3 s** |
| Abrir a aba de resultados (projeto grande, morna) | 11,4 s | **5,4 s** |
| Cena de redocking (morna) | 15,8 s | **0,70 s** |
| Gráfico EGG do ADMET (morna) | 6,8 s | **0,50 s** |
| Relatório PNG do grafo (morna) | 0,28 a 2,7 s | **7 a 300 ms** |
| Varreduras de diretório nas operações de rotina | 28 `glob` nos modelos empacotados | **0** |
| Equivalência dourada, projeto grande | — | **75 visões idênticas, 0 divergências** |
| Testes da fase | — | **28** (`test_visualization_retrieval`, `VisualizationQueryTests`) |

## Método

`scripts/benchmark_dashboards.py` abre o workspace real **somente leitura** e
reproduz, como na PHASE-05, as execuções de cada projeto de referência num
workspace descartável **sob outra raiz**. Além dos CSV, ele copia todo arquivo
que o JSON da execução cita (grafos, poses, receptores, saídas de MD). Os
arquivos são copiados, não ligados, para não alterar o `ctime` dos originais.

Cada projeto é medido num processo novo, na ordem da tela de resultados: abrir
a aba, abrir o editor de blocos e expandir uma etapa de cada operação da
execução. A primeira chamada é o que o usuário paga depois de abrir o
aplicativo. A morna é a mediana de cinco repetições, com desvio padrão. Uma
chamada que passa de 300 s é interrompida e registrada como "> 300 s". Antes de
cada operação a sessão é renovada, para que uma operação lenta não faça as
seguintes falharem por sessão expirada; foi isso que aconteceu na primeira
medição do projeto grande, quando a listagem do DOCK6 levou 6.047 s e a sessão
expirou. `rglob`, `glob`, `iterdir` e `os.walk` são contados por operação;
varreduras fora do workspace (bibliotecas lendo seus próprios dados) e as do
diretório de cache ficam em contagens separadas.

Os dados brutos estão em [before.json](before.json) (código de `origin/test`)
e [after.json](after.json) (esta branch).

## Resultados

¹ As listagens de arquivos do consenso e da MD falham igualmente antes e
depois, com "Execução não encontrada": a reprodução copia só a execução mais
recente, e essas etapas citam saídas de execuções anteriores. Tabelas, cenas e
pares dessas etapas foram medidos.

Nas linhas `graphs.png` de small, medium-history e medium, os 2 `glob` do
"antes" são do `import` do matplotlib (a biblioteca de estilos); esses projetos
foram medidos antes de o contador separar varreduras externas.

`retrieve_compounds.tables` no projeto grande aparece como 0,6× (240 → 407 ms),
com desvio de cerca de 100 ms nas duas medições. Medido de novo, 15 vezes cada,
o código antigo e o novo dão a mesma mediana, 263 ms: é variação, não
regressão.

| Projeto | Operação | 1ª chamada antes | 1ª chamada depois | Morna antes | Morna depois | Ganho (morna) | Varreduras antes / depois |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| small | `open_block_editor` | 9 ms | 10 ms | 8 ms ± 1 ms | 6 ms ± 0 ms | 1,5× | 0 / 0 |
| small | `open_results_tab` | 163 ms | 140 ms | 51 ms ± 1 ms | 34 ms ± 1 ms | 1,5× | 0 / 0 |
| small | `fingerprints.files` | 18 ms | 11 ms | 18 ms ± 1 ms | 6 ms ± 0 ms | 3,0× | 0 / 0 |
| small | `graphs.datasets` | 53 ms | 30 ms | 40 ms ± 2 ms | 18 ms ± 0 ms | 2,2× | 0 / 0 |
| small | `graphs.files` | 44 ms | 13 ms | 47 ms ± 2 ms | 10 ms ± 0 ms | 4,6× | 0 / 0 |
| small | `graphs.model` | 63 ms | 35 ms | 26 ms ± 4 ms | 15 ms ± 0 ms | 1,8× | 0 / 0 |
| small | `graphs.png` | 997 ms | 774 ms | 333 ms ± 29 ms | 7 ms ± 0 ms | 46× | glob 2 / 0 |
| small | `retrieve_compounds.files` | 463 ms | 33 ms | 465 ms ± 25 ms | 29 ms ± 1 ms | 16× | 0 / 0 |
| small | `retrieve_compounds.page` | 815 ms | 730 ms | 13 ms ± 1 ms | 12 ms ± 0 ms | 1,1× | 0 / 0 |
| small | `retrieve_compounds.tables` | 20 ms | 21 ms | 12 ms ± 1 ms | 10 ms ± 0 ms | 1,1× | 0 / 0 |
| small | `similarity.files` | 19 ms | 9 ms | 20 ms ± 1 ms | 7 ms ± 12 ms | 2,9× | 0 / 0 |
| medium-history | `open_block_editor` | 10 ms | 10 ms | 11 ms ± 1 ms | 6 ms ± 0 ms | 1,8× | 0 / 0 |
| medium-history | `open_results_tab` | 195 ms | 191 ms | 79 ms ± 2 ms | 56 ms ± 0 ms | 1,4× | 0 / 0 |
| medium-history | `admet.datasets` | 23 ms | 8 ms | 22 ms ± 1 ms | 6 ms ± 0 ms | 3,7× | 0 / 0 |
| medium-history | `admet.files` | 33 ms | 10 ms | 23 ms ± 2 ms | 7 ms ± 0 ms | 3,6× | 0 / 0 |
| medium-history | `admet.model` | 87 ms | 18 ms | 67 ms ± 3 ms | 10 ms ± 1 ms | 6,7× | 0 / 0 |
| medium-history | `admet.png` | 566 ms | 450 ms | 218 ms ± 10 ms | 9 ms ± 0 ms | 25× | 0 / 0 |
| medium-history | `fingerprints.files` | 21 ms | 13 ms | 19 ms ± 0 ms | 6 ms ± 5 ms | 3,2× | 0 / 0 |
| medium-history | `graphs.datasets` | 52 ms | 11 ms | 26 ms ± 1 ms | 9 ms ± 0 ms | 2,9× | 0 / 0 |
| medium-history | `graphs.files` | 27 ms | 10 ms | 28 ms ± 1 ms | 7 ms ± 0 ms | 3,8× | 0 / 0 |
| medium-history | `graphs.model` | 48 ms | 24 ms | 23 ms ± 1 ms | 14 ms ± 0 ms | 1,7× | 0 / 0 |
| medium-history | `graphs.png` | 528 ms | 460 ms | 284 ms ± 23 ms | 8 ms ± 0 ms | 36× | glob 2 / 0 |
| medium-history | `retrieve_compounds.files` | 1,15 s | 53 ms | 1,14 s ± 36 ms | 48 ms ± 0 ms | 24× | 0 / 0 |
| medium-history | `retrieve_compounds.page` | 1,17 s | 1,02 s | 19 ms ± 1 ms | 18 ms ± 0 ms | 1,1× | 0 / 0 |
| medium-history | `retrieve_compounds.tables` | 26 ms | 27 ms | 17 ms ± 1 ms | 15 ms ± 0 ms | 1,1× | 0 / 0 |
| medium-history | `similarity.files` | 22 ms | 13 ms | 20 ms ± 1 ms | 6 ms ± 0 ms | 3,3× | 0 / 0 |
| medium | `open_block_editor` | 16 ms | 12 ms | 15 ms ± 1 ms | 9 ms ± 0 ms | 1,6× | 0 / 0 |
| medium | `open_results_tab` | 177 ms | 162 ms | 35 ms ± 2 ms | 28 ms ± 0 ms | 1,3× | 0 / 0 |
| medium | `fingerprints.files` | 22 ms | 10 ms | 17 ms ± 1 ms | 6 ms ± 0 ms | 2,8× | 0 / 0 |
| medium | `graphs.datasets` | 104 ms | 83 ms | 92 ms ± 3 ms | 70 ms ± 0 ms | 1,3× | 0 / 0 |
| medium | `graphs.files` | 23 ms | 9 ms | 22 ms ± 1 ms | 7 ms ± 0 ms | 3,0× | 0 / 0 |
| medium | `graphs.model` | 178 ms | 149 ms | 89 ms ± 7 ms | 77 ms ± 1 ms | 1,2× | 0 / 0 |
| medium | `graphs.png` | 1,32 s | 1,16 s | 795 ms ± 15 ms | 7 ms ± 0 ms | 117× | glob 2 / 0 |
| medium | `retrieve_compounds.files` | 440 ms | 28 ms | 401 ms ± 22 ms | 27 ms ± 0 ms | 15× | 0 / 0 |
| medium | `retrieve_compounds.page` | 270 ms | 256 ms | 12 ms ± 1 ms | 11 ms ± 0 ms | 1,1× | 0 / 0 |
| medium | `retrieve_compounds.tables` | 18 ms | 20 ms | 11 ms ± 1 ms | 9 ms ± 0 ms | 1,2× | 0 / 0 |
| medium | `similarity.files` | 17 ms | 8 ms | 18 ms ± 2 ms | 6 ms ± 0 ms | 3,0× | 0 / 0 |
| large | `open_block_editor` | 1,21 s | 314 ms | 1,06 s ± 77 ms | 320 ms ± 49 ms | 3,3× | 0 / 0 |
| large | `open_results_tab` | 22,0 s | 16,1 s | 11,4 s ± 254 ms | 5,40 s ± 91 ms | 2,1× | 0 / 0 |
| large | `admet.datasets` | 2,31 s | 415 ms | 2,26 s ± 75 ms | 461 ms ± 26 ms | 4,9× | 0 / 0 |
| large | `admet.files` | 2,45 s | 537 ms | 2,19 s ± 101 ms | 472 ms ± 3 ms | 4,7× | 0 / 0 |
| large | `admet.model` | 9,21 s | 1,20 s | 6,91 s ± 433 ms | 529 ms ± 10 ms | 13× | 0 / 0 |
| large | `admet.png` | 7,21 s | 1,40 s | 6,79 s ± 236 ms | 498 ms ± 15 ms | 14× | 0 / 0 |
| large | `consensus.files` | erro¹ | erro¹ | erro¹ | erro¹ |  | 0 / 0 |
| large | `consensus.page` | 298 ms | 292 ms | 38 ms ± 1 ms | 36 ms ± 0 ms | 1,1× | 0 / 0 |
| large | `consensus.scene` | 30 ms | 34 ms | 15 ms ± 0 ms | 15 ms ± 0 ms | 1,0× | 0 / 0 |
| large | `consensus.tables` | 1,01 s | 322 ms | 5 ms ± 1 ms | 4 ms ± 17 ms | 1,1× | 0 / 0 |
| large | `docking_dock6.files` | > 300 s | 6,48 s | > 300 s | 6,54 s ± 434 ms | > 46× | 0 / 0 |
| large | `docking_dock6.page` | 1,02 s | 1,03 s | 42 ms ± 1 ms | 41 ms ± 19 ms | 1,0× | 0 / 0 |
| large | `docking_dock6.scene` | 44 ms | 48 ms | 24 ms ± 0 ms | 23 ms ± 0 ms | 1,0× | 0 / 0 |
| large | `docking_dock6.tables` | 1,18 s | 355 ms | 14 ms ± 1 ms | 14 ms ± 1 ms | 1,0× | 0 / 0 |
| large | `docking_vina.files` | > 300 s | 2,83 s | > 300 s | 2,95 s ± 133 ms | > 102× | 0 / 0 |
| large | `docking_vina.page` | 27 ms | 25 ms | 13 ms ± 0 ms | 13 ms ± 0 ms | 1,0× | 0 / 0 |
| large | `docking_vina.scene` | 305 ms | 313 ms | 24 ms ± 0 ms | 23 ms ± 0 ms | 1,1× | 0 / 0 |
| large | `docking_vina.tables` | 1,06 s | 304 ms | 5 ms ± 1 ms | 5 ms ± 1 ms | 0,9× | 0 / 0 |
| large | `dynamics_dock6.files` | erro¹ | erro¹ | erro¹ | erro¹ |  | 0 / 0 |
| large | `dynamics_dock6.pairs` | 1,22 s | 302 ms | 1,07 s ± 98 ms | 298 ms ± 71 ms | 3,6× | 0 / 0 |
| large | `fingerprints.files` | 2,46 s | 532 ms | 2,45 s ± 87 ms | 524 ms ± 71 ms | 4,7× | 0 / 0 |
| large | `graphs.datasets` | 2,68 s | 672 ms | 2,63 s ± 88 ms | 657 ms ± 3 ms | 4,0× | 0 / 0 |
| large | `graphs.files` | 2,76 s | 540 ms | 2,77 s ± 35 ms | 533 ms ± 14 ms | 5,2× | 0 / 0 |
| large | `graphs.model` | 5,05 s | 1,46 s | 2,42 s ± 82 ms | 821 ms ± 11 ms | 2,9× | 0 / 0 |
| large | `graphs.png` | 2,80 s | 1,47 s | 2,72 s ± 78 ms | 298 ms ± 80 ms | 9,1× | 0 / 0 |
| large | `pose_validation.files` | 2,49 s | 545 ms | 2,32 s ± 74 ms | 521 ms ± 71 ms | 4,5× | 0 / 0 |
| large | `pose_validation.report` | 1,24 s | 292 ms | 1,06 s ± 97 ms | 289 ms ± 15 ms | 3,7× | 0 / 0 |
| large | `redocking.files` | 6,78 s | 620 ms | 6,65 s ± 36 ms | 617 ms ± 14 ms | 11× | 0 / 0 |
| large | `redocking.scene` | 24,4 s | 1,39 s | 15,8 s ± 34 ms | 702 ms ± 16 ms | 23× | 0 / 0 |
| large | `redocking.simulations` | 8,95 s | 676 ms | 8,92 s ± 35 ms | 668 ms ± 14 ms | 13× | 0 / 0 |
| large | `retrieve_compounds.files` | 273 s | 1,37 s | 290 s ± 3,73 s | 1,26 s ± 118 ms | 230× | 0 / 0 |
| large | `retrieve_compounds.page` | 1,11 s | 1,13 s | 227 ms ± 2 ms | 221 ms ± 1 ms | 1,0× | 0 / 0 |
| large | `retrieve_compounds.tables` | 1,57 s | 740 ms | 240 ms ± 98 ms | 407 ms ± 97 ms | 0,6× | 0 / 0 |
| large | `retrieve_pubchem.files` | 2,53 s | 564 ms | 2,57 s ± 45 ms | 568 ms ± 2 ms | 4,5× | 0 / 0 |
| large | `retrieve_pubchem.page` | 446 ms | 485 ms | 7 ms ± 0 ms | 7 ms ± 1 ms | 1,1× | 0 / 0 |
| large | `retrieve_pubchem.tables` | 1,33 s | 367 ms | 197 ms ± 84 ms | 204 ms ± 93 ms | 1,0× | 0 / 0 |
| large | `retrieve_structures.files` | 2,45 s | 600 ms | 2,43 s ± 42 ms | 594 ms ± 13 ms | 4,1× | 0 / 0 |
| large | `similarity.files` | 2,52 s | 604 ms | 2,48 s ± 22 ms | 601 ms ± 14 ms | 4,1× | 0 / 0 |

## O que estava lento, e por quê

| Causa | Efeito | Correção |
| --- | --- | --- |
| `ResultOrigins.describe` renomeava todo o catálogo materializado a cada arquivo descrito | Custo quadrático no tamanho da etapa: listagens de arquivos, escolhas de ADMET e grafo, tabelas de compostos, pré-carga da seleção de entradas | `describe_many`: materializa as rotas de todos os arquivos e nomeia uma vez |
| `records()` indexava todos os artefatos do lote a cada arquivo materializado | 15 mil chamadas com lotes de milhares de arquivos | O lote é reduzido ao arquivo; a listagem reaproveita os registros que já calculou (`prime`) |
| `get_result_run` fazia uma cópia profunda da execução recém-decodificada | 2,5 s por pedido numa execução de 675 MB | `project_run(..., fresh=True)`: cópia rasa de cada etapa |
| Leitores decodificavam a execução várias vezes por pedido | 4 decodificações num modelo ADMET ou numa cena de redocking | A execução decodificada passa adiante |
| O cache de digests (16.384) era menor que os artefatos verificados (mais de 30.000) | A aba de resultados relia todos os bytes a cada abertura | Cache de 131.072 entradas e memória por passada de `catalog()`, por thread |
| `template_names` listava os modelos empacotados | 28 `glob` por abertura da aba | Listagem memorizada; os modelos não mudam com o processo em execução |
| Imagens refeitas a cada pedido | EGG e relatório do grafo | `ViewCache` |

## Equivalência dourada

O código antigo (um worktree de `origin/test`) e o novo rodaram sobre cópias
idênticas do workspace reproduzido do projeto grande, e as saídas foram
comparadas campo a campo:

- **22 listagens de arquivos**, de 0 a 15.258 itens, com origem, nome público,
  rastreio e procedência: idênticas. O código antigo levou 6.401 s no DOCK6 e
  1.990 s no Vina.
- **53 outras visões**: tabelas e páginas de compostos, docking e consenso,
  cenas de docking e de redocking, simulações de redocking, modelos ADMET (4
  conjuntos, 2 subconjuntos), imagens EGG (bytes idênticos), modelos de grafo,
  pares de MD e o relatório de validação de poses: idênticas, nenhuma com erro.

O relatório PNG do grafo não entra na comparação de bytes. Ele desenhava os nós
do maior componente na ordem de um conjunto Python, então a imagem mudava com
`PYTHONHASHSEED` (16.119 pixels diferentes entre duas sementes, todos no painel
da rede). Agora desenha na ordem do grafo: a imagem é a mesma em qualquer
processo, com as mesmas posições, cores e métricas.

## Cache de visualizações

Medido acima: `admet.png` e `graphs.png` caem para 7 a 500 ms na segunda
chamada, que é a verificação de autorização mais a leitura da entrada. Os
testes cobrem acerto, falha após mudança do conteúdo da fonte, da revisão e dos
parâmetros, a mesma imagem para o mesmo conteúdo em outro caminho, reconstrução
de entradas alteradas, truncadas ou ilegíveis, disco sem escrita, limite de
entradas e autorização verificada antes da consulta ao cache.

## Validação no navegador

| Script | Largura | Resultado |
| --- | --- | --- |
| `validate_pdb_viewer.py` (1CRN) | 1280×800 e 390×844 móvel | renderiza, rotação, zoom, 4 representações, PNG, 0 erros de JS, 0 requisições externas |
| `validate_docking_viewer.py --redocking-root` (1P0I, Vina, do projeto grande) | 1280×800 e 390×844 móvel | idem, com receptor, pose e ligante cristalográfico |
| `validate_docking_viewer.py --docking-root` (2QMG, DOCK6, do projeto grande) | 1280×800 e 390×844 móvel | idem |
| `validate_pdb_viewer.py --smiles` | 1280×800 | **falha** também no código de `origin/test` ("Compound representation did not change"): defeito anterior, fora desta fase |
| `validate_canvas_browser.py` | — | **não executado**: exige Playwright, ausente do ambiente, e o aplicativo em modo de auditoria |

Os dois scripts de visualizador ganharam `--width`, `--height` e `--mobile`;
as coordenadas do mouse e a região inspecionada escalam com a janela e, em
1280×800, são as de antes. Em 390 px, o painel de controles cobre boa parte da
cena: é o layout atual, não uma mudança desta fase.

## Testes

- `tests/test_visualization_retrieval.py` (22): nomeação em lote, uma
  decodificação por listagem, memória da verificação (inclusive entre threads),
  cache de visualizações, autorização antes do cache, listagem dos modelos sem
  varredura (verificada por mutação).
- `tests/test_data_access.py`, `VisualizationQueryTests` (6): grafo e MD por
  ocorrência, imagem renderizada uma vez, autorização, e operações de rotina
  sem `rglob`, `glob` nem `os.walk`.
- Suíte completa: 1.860 testes, sem falha nova. A única falha da primeira
  rodada era a cobertura de tradução de duas mensagens novas, corrigida e
  verificada.

## Pendências

- A aba de resultados do projeto grande ainda leva 5,4 s. O restante está na
  cópia profunda de `adopted` e em `accounted_preparation_exclusions`, que fazem
  parte da semântica de reaproveitamento; ficam para a PHASE-08.
- A tela de resultados continua com endereço físico; a migração para
  ocorrências fica para uma fase seguinte (ADR-011).
- Uma listagem cuja origem cita uma execução apagada falha por inteiro ("Execução
  não encontrada"), em vez de mostrar o arquivo sem rótulo de origem. É o caso
  das listagens de consenso e MD na reprodução; no workspace real, a execução
  existe. Vale tratar com a retenção (PHASE-07, ADR-010).
