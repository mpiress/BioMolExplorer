# Arquitetura e revisão técnica

> Sincronização com o código: 13/11/2026. Consulte a [referência do código atual](current_reference.md) para parâmetros registrados, padrões, compatibilidade e comportamentos não oferecidos. O texto descreve o checkout, não comprova instalação ou aceitação global da release.


[Documentação](README.md) · Português · [English](en/architecture.md)

A aplicação tem uma camada Python própria e um workspace Flet, com operações
explícitas, resultados serializáveis e execução científica
fora da interface. A revisão abrangeu os módulos Python, os wrappers, os scripts
de workflow, os templates, as configurações de ambiente e a documentação.
A validação científica dos métodos e a execução dos motores externos têm um
escopo diferente da validação da arquitetura descrita aqui.

> A seção de problemas/tratamentos e as verificações datadas registram revisões anteriores, não aprovação de uma release atual. Esta auditoria documental não executou algoritmos científicos. O `pyproject.toml` atual declara os comandos e o extra `ui`; as dependências científicas ficam em `requirements.yml`. Esta auditoria não refez uma instalação limpa nem certifica sua resolução.

## Estrutura

```text
src/
  biomolexplorer/
    diagnostics.py    logs centrais, rotação e tracebacks
    config.py         configurações de workspace e limites de recursos
    contracts.py      contratos de operação e resultado
    operations.py     registro e despacho dos casos de uso
    jobs.py           supervisão de tarefas e histórico SQLite
    worker.py         entrada do processo científico
    __main__.py       CLI que usa os mesmos casos de uso
    paths.py          caminhos absolutos e compatibilidade dos exemplos
    storage.py        gravação atômica e leitura/escrita de artefatos
    processes.py      execução dos motores com argv, sem timeout automático
    rate_limit.py     coordenação local de requisições PubChem
    workspace.py      contas, permissões, projetos e arquivos
    pipeline.py       dependências, snapshots e execução de pipelines
    stage_cache.py    integridade e reaproveitamento incremental de etapas
    result_catalog.py projeções compactas derivadas das execuções autoritativas
    result_index.py   índices SQLite descartáveis para tabelas CSV grandes
    data_access.py    consultas por ocorrência e por entidade sobre os leitores existentes
    view_cache.py     cache descartável de visualizações derivadas
    provenance.py     níveis de proveniência full/partial/none e o bloqueio de reaproveitamento
    integrity.py      avaliação somente leitura do catálogo, arquivos e armazenamentos
    recovery.py       reconstrói o catálogo derivado a partir do JSON das execuções
    legacy_index.py   indexação no lugar e retomável de projetos anteriores
    lifecycle.py      limpeza com simulação, conjunto protegido e retenção
    history_compaction.py compactação verificada e em fluxo de snapshots completos
    calculation_cache.py checkpoints científicos verificados
    checkpoint_ledger.py decisões de reuso por unidade, com motivo, CHR e ACR por módulo
    admet_descriptors.py descritores ADMET por molécula com assinatura ADR-004
    consensus_model.py ECR equilibrado entre alvos, por composto
    structure_sanitation.py saneamento local por papel biológico
    md_residue_support.py perfis coerentes proteína/PTM e validação topológica
    md_cofactor_support.py parâmetros CCD de componentes isolados
    md_torsion_support.py compilação DOCK6 compatível, local e cacheada
    compound_tables.py tabelas paginadas e curadoria autorizada/auditada
    graph_inputs.py   entradas independentes de grafos e proveniência dos compostos
    flow.py           tipos de portas, conexões e disposição visual
    catalog.py        metadados e parâmetros das etapas
    templates.py      validação e cópias de templates por etapa
    visualizations.py artefatos versionados de grafos/EGG e índice espacial
    ui/               autenticação, workspace e editor Flet
      flow_canvas.py  blocos, portas, zoom e histórico de edição
      guided.py       formulários e geração de configurações científicas
      compound_table.py tabelas de compostos e ações 2D/3D/remoção
      molecule_3d.py  renderização nativa de conformações moleculares
      results_viewer.py exploração de compostos e visualização nativa de gráficos
    resources/        filtros JSON e templates dos motores
  crawlers/           implementações dos provedores de dados
  caad/               implementações dos métodos científicos
    graph_results.py  comparação exata, fragmentos do MCC e figuras de graus
  kernel/             descritores, filtros e utilidades compartilhadas
  wrappers/           adaptação dos fluxos científicos existentes
workflow/             exemplos executáveis e compatibilidade
examples/             parâmetros JSON e controlador assíncrono para Flet
tests/                testes offline e integração local
docs/                 arquitetura, limites e uso
```

Os módulos científicos continuam em seus caminhos conhecidos. Essa escolha
permite introduzir a camada de aplicação sem obrigar os consumidores existentes
a atualizar simultaneamente todos os imports. Configurações e templates foram
movidos para `src/biomolexplorer/resources` e são incluídos no pacote instalável.
Os caminhos antigos de recursos usados internamente são resolvidos pelo adaptador.

```mermaid
flowchart LR
    UI[Workspace Flet] --> Controller[Serviços de projetos e pipelines]
    Controller --> Jobs[JobManager]
    Jobs --> State[(Histórico SQLite)]
    Jobs --> Worker[Processo científico por tarefa]
    CLI[CLI] --> Operations[Registro de operações]
    Worker --> Operations
    Operations --> Wrappers[Adaptadores científicos]
    Wrappers --> Providers[ChEMBL / PubChem / PDB / ZINC]
    Wrappers --> Science[ADMET / fingerprints / grafos / docking]
    Science --> Files[Artefatos da tarefa]
    Providers --> Files
```

A CLI executa a operação de forma síncrona. O workspace Flet usa `WorkspaceStore`
e `PipelineService`, que supervisiona cada etapa com `JobManager`. O controlador
assíncrono de exemplo também permite integrar operações isoladas. O processo
separado isola PyMOL, pools de CPU,
Matplotlib e ferramentas externas. A interface pode consultar o estado e
cancelar a tarefa sem executar essas rotinas no loop da UI. O padrão acompanha
as orientações de [tarefas assíncronas](https://flet.dev/docs/cookbook/async-apps/)
e [multiprocessing no Flet](https://flet.dev/docs/cookbook/multiprocessing/).

## Problemas encontrados e tratamento

| Área | Problema encontrado | Tratamento |
| --- | --- | --- |
| Inicialização | O cliente ChEMBL consultava a rede durante imports | Cliente carregado ao instanciar o crawler, depois das configurações |
| Caminhos | Concatenação com `cwd` e remoção do primeiro caractere quebravam caminhos absolutos e relativos | Resolução centralizada; `/datasets` continua relativo ao workspace e outros caminhos absolutos são preservados |
| Configuração | Filtros globais exigiam editar arquivos para cada execução | Filtros por chamada em `chembl_filters`; arquivos empacotados fornecem os padrões |
| Concorrência ChEMBL | Threads modificavam o mesmo dicionário de filtros | Cada consulta recebe uma cópia; referências repetidas não são submetidas novamente |
| Recursos de CPU | Uso de todos os cores e `cpu_count()-2` podia exceder recursos ou resultar em zero workers | `cpu_workers` explícito e fallback de pelo menos um worker |
| Erros | Wrappers e bibliotecas registravam erros e retornavam como se a execução tivesse concluído | Exceções operacionais propagam até a camada de tarefas, com estado `failed` e log |
| Supervisão | Falhas de inicialização/agendamento e histórico extenso podiam deixar locks ou tarefas pendentes | Lock liberado na inicialização malsucedida, agendamento malsucedido registrado como falha e encerramento consulta todas as tarefas ativas |
| Validação numérica | `radius` tinha significados diferentes em fingerprints e DOCK6 | Raio de fingerprint inteiro; raio DOCK6 decimal positivo; timeout opcional positivo e finito |
| Bibliotecas | `exit(1)` encerrava a aplicação hospedeira | Exceções em código reutilizável |
| Logs | Imports criavam arquivos/diretórios e avisos eram ocultados globalmente | Handlers abrem arquivos sob demanda; logs de workers ficam separados; supressão global de avisos removida |
| Persistência | CSVs podiam ficar parcialmente escritos | Escrita atômica para substituições e saídas produzidas em blocos |
| Fingerprints | CSV inteiro e resultados de grandes lotes permaneciam na memória | Geração em blocos configuráveis; CSVs consolidados são reconhecidos pelas colunas |
| Similaridade | `eval` executava conteúdo dos CSVs | `ast.literal_eval` |
| Similaridade | Score 1 era descartado e somente o primeiro identificador com um fingerprint era considerado | Relações entre identificadores distintos são preservadas, incluindo score 1; sem autoarestas |
| Similaridade | Acúmulo de todas as arestas na memória | Saída incremental em blocos; o índice de fingerprints ainda ocupa memória |
| Métodos aproximados | Pré-seleção LSH era usada sem opção de busca exaustiva | Todos os pares são comparados por padrão; `approximate=True` mantém a pré-seleção LSH, somente para Tanimoto |
| ADMET | Alertas estruturais legados eram contados como exclusões, mas permaneciam na saída | Exclusão legada efetiva; perfis novos anotam alertas por padrão e preservam motivos de seleção |
| Filtros | Inicialização das subclasses pulava a classe base; contagem de fragmentos comparava uma tupla com um inteiro | Inicialização correta, contagem de fragmentos e deduplicação estável |
| PubChem | Duplicatas entre bases e entre referências | Exclusão por CID antes de propriedades; deduplicação estrutural; relações de origem separadas |
| PubChem | Reexecuções e tarefas concorrentes repetiam consultas ou disputavam arquivos temporários | Cache persistente compartilhado no workspace, escrita atômica e coordenação do intervalo de requisições |
| HTTP | Política ChEMBL permitia timeout de um dia e alta concorrência; retentativas ZINC não eram usadas | Limites menores na ChEMBL; ZINC usa a sessão configurada e propaga falhas HTTP |
| Motores externos | Shell, comandos sensíveis a espaços, esperas artificiais e descritores não fechados | `argv`, sem timeout automático, redirecionamento explícito de showbox e sincronização com fechamento de descritores |
| Encadeamento | Algumas etapas exigiam dados e resultados no mesmo diretório | Entradas e saídas explícitas para expansão, ZINC, fingerprints, grafos e conformações Vina → DOCK6 |
| Redocking | O wrapper podia remover arquivos do diretório de entrada | A operação da camada de aplicação cria uma cópia de trabalho das estruturas |
| Preparação de docking | A cadeia do último complexo era reaproveitada em outros complexos; a primeira execução dependia de um CSV de centros já existente | Uso da cadeia de cada registro e criação inicial do CSV de centros |
| Distribuição | Ausência de pacote instalável e dependências diretas não declaradas no ambiente | CLI e manifestos presentes; instalação editável bloqueada pela sintaxe atual do pyproject |

As correções de ADMET, filtros e relações com score 1 alteram resultados que
antes estavam incorretos. Reexecute essas etapas se precisar que conjuntos
anteriores reflitam o comportamento corrigido.

## Contrato de aplicação

`OPERATIONS` registra nome, adaptador, parâmetros obrigatórios, opcionais e enums.
`validate_operation` rejeita operações desconhecidas, parâmetros inesperados,
nomes de alvo contendo separadores de caminhos e limites inválidos antes de
submeter trabalho. Os enums são convertidos a partir de nomes/valores JSON no
worker. As dependências científicas só são importadas durante o despacho.

`OperationResult` retorna:

```json
{
  "operation": "admet",
  "artifacts": ["/workspace/.biomolexplorer/jobs/<id>/artifacts/input.csv"],
  "details": {"rows": 10}
}
```

Os artefatos são caminhos locais; não há objetos RDKit ou DataFrames atravessando
a fronteira de processos. O campo de identificador `molecule_chembl_id` continua
como contrato de CSV para compatibilidade, inclusive para `PUBCHEM<CID>`.
Uma futura versão de esquema poderá adotar `compound_id`, com migração explícita.

## Fluxo e identidade dos artefatos

Cada saída registrada possui `artifact_id` estável por bloco e caminho lógico, `occurrence_id` por execução, manifest SHA-256, produtor, lote, contexto e entradas efetivamente consumidas. O caminho físico localiza os bytes, mas não é a identidade. Nomes físicos de trabalho como `docking_results.csv`, `pdb_codes.csv` e `dynamics_results.json` permanecem internos. O nome público usa `TG[ALVO]-SRC[ORIGEM]-OP[OPERAÇÃO]-TIPO-ID[hash].ext`, com a linhagem completa nos metadados; não concatena o histórico de blocos. Consulte [nomes públicos](projects.md#nomes-publicos-e-rastreabilidade).

O pipeline prioriza um índice autoritativo e artefatos pesados necessários, em vez de cópias derivadas. Grafos gravam um CSV completo com colunas de componente e um `*.biomol-view.json`; componentes são navegados ou exportados sob demanda. Redocking e dinâmica mantêm checkpoints verificados por par, reutilizando receptor/preparo ou resultado somente quando entradas, opções, ferramentas e hashes coincidem. Lotes e etapas só reutilizam saídas de execuções concluídas. Formatos legados continuam legíveis, mas não são regenerados quando há uma representação indexada equivalente.

## Ciclo das tarefas

```text
queued → running → succeeded
                 → failed
queued / running → cancelled
queued / running após parada inesperada → interrupted
interrupted → (ação explícita do usuário) → nova execução que adota as saídas validadas
```

Uma execução interrompida permanece interrompida: o padrão não mudou. Por ação
explícita, `PipelineService.continue_interrupted` inicia uma **nova** execução
que adota apenas as etapas cujo conteúdo publicado ainda verifica por hash e
recomputa o resto, forçando os blocos não adotados para que o que depende deles
também seja refeito. O plano de retomada registra, bloco por bloco, o que foi
adotado e por que o restante não foi
([ADR-005](adr/0005-dependency-invalidation.md)).

Cada tarefa possui um UUID e arquivos próprios em
`<workspace>/.biomolexplorer/jobs/<uuid>/`:

- `request.json`: parâmetros originais da operação.
- `execution.log`: stdout e stderr do worker.
- `logs/`: logs das bibliotecas científicas.
- `artifacts/`: resultados e estruturas de trabalho.
- `result.json`: resultado serializável ou erro da operação.

O histórico fica em `.biomolexplorer/jobs.sqlite3`. Conexões são curtas e fechadas
por chamada. Há um supervisor por workspace, garantido por lock do sistema
operacional. `max_jobs`, `max_queued_jobs` e `cpu_workers` limitam os recursos.
`job_timeout=None` não limita a duração; valores positivos são opcionais e explícitos. `cancel` termina o grupo do processo, incluindo comandos e pools
que permaneçam no mesmo grupo. O gerenciador deve permanecer vivo durante a
sessão e ser fechado ao encerrar a aplicação.

Uma tarefa interrompida não é retomada automaticamente. Uma nova submissão
executa a operação novamente e aproveita respostas HTTP da PubChem já presentes
no cache. Dados ChEMBL de uma tarefa anterior podem servir de entrada para
`expand_similar_compounds` através de `base_input_path`.

## Persistência do estado da execução

A coluna autoritativa `runs.stages` guarda a configuração, o estado e os
descritores de cada arquivo produzido. O SQLite reescreve a linha inteira para
qualquer coluna dela, de modo que uma única atualização de progresso custaria a
regravação de todos os descritores da execução. A gravação é separada por tipo
de mudança:

| Mudança | Gravação |
| --- | --- |
| Resultados, estado do bloco, `log_path`, `job_id`, horários, erro ou pausa | Linha autoritativa da execução, mais a projeção de leitura |
| Apenas o progresso do bloco em andamento | Revisão de leitura e sobreposição de estado da projeção; a linha autoritativa não é tocada |

A revisão publicada em `result_read_versions` continua sendo incrementada pelo
trigger quando a coluna autoritativa muda e é anunciada diretamente pela
execução quando só o progresso mudou, de modo que o acompanhamento percebe a
mudança nos dois casos. O progresso do bloco em execução vive na sobreposição da
projeção; depois do término, o estado final é gravado na coluna autoritativa.

O registro da execução no histórico do projeto — que percorre e verifica todos os
arquivos do projeto — ocorre **depois** do commit do estado final, em transação
própria. Uma falha nesse registro é diagnosticada e não transforma uma execução
concluída em falha. O banco do workspace usa journal WAL, então leituras de um
projeto não esperam pela escrita de sua execução; quando o sistema de arquivos
não oferece a memória compartilhada necessária, o modo anterior é mantido.

A interface lê o estado da execução pela projeção de provas (`review_run`,
`list_review_runs`) e carrega descritores de arquivos apenas quando apresenta
resultados ou configura um bloco, por `get_result_run` e `list_result_runs`.

## Limites e evolução

No workspace, `PipelineService` reaproveita etapas concluídas por projeto e ID
do bloco. A chave inclui parâmetros resolvidos, conexões, templates, código
científico e hashes dos dados de entrada; os hashes dos artefatos são verificados
antes do reaproveitamento. Posição e título do bloco não alteram essa chave.
Arquivos ausentes ou alterados exigem nova execução. Resultados antigos sem
metadados de cache podem ser adotados; entradas editadas após sua conclusão
impedem essa migração. A interface pergunta se o usuário deseja reaproveitar;
escolher **Não, executar novamente** ignora o cache de etapas. A seleção anterior
é restaurada para resultados compatíveis, inclusive após reinicialização. A adoção
entre versões verifica a proveniência original e reavalia entradas/configurações;
recalcular com um ambiente diferente continua sendo uma decisão científica explícita.

A curadoria de compostos verifica autoria, permissão, execução ativa e versão
do CSV sob transação SQLite. A substituição é atômica, com cópia original privada
e registro em `compound_edits`. Os manifestos das etapas que compartilham o CSV
são atualizados: a coleta permanece reaproveitável e os hashes das entradas
invalidam análises dependentes. Consultas usam leitura incremental e paginação;
a representação 3D gera um conformero RDKit e renderiza com canvas Flet local.

`data_access.QueryService` endereça tabelas por ocorrência do catálogo ou por
entidade científica, em vez de execução, etapa e arquivo. Ele não lê CSV: traduz
o endereço lógico para o leitor que a interface já usa na etapa
(`DockingResults`, `CompoundTables` ou `ResultTables`) e acrescenta projeção de
colunas, busca exata em lote e um cursor fixado na versão do conteúdo, que
reporta uma alteração entre páginas em vez de absorvê-la. `locate` é o único
ponto que conhece o endereço físico. O CSV continua autoritativo, e o
`ResultIndex` continua restrito a tabelas de 512 KiB ou mais
([ADR-006](adr/0006-analytical-dataset-storage.md),
[ADR-007](adr/0007-unified-data-access.md)).

Os painéis de resultados leem pelos mesmos leitores. A origem de cada arquivo é
nomeada em lote, uma vez por listagem; uma execução recém-decodificada é
projetada sem cópia profunda; a verificação de reuso da aba de resultados lê
cada arquivo uma vez por abertura. `QueryService` também serve grafos e pares de
dinâmica molecular por ocorrência. Imagens derivadas (EGG do ADMET, relatório do
grafo) ficam em `view_cache.ViewCache`, sob `.biomolexplorer/cache/views`,
com chave pelo SHA-256 das fontes, pelos parâmetros, pela versão do renderizador
e pelas revisões da execução e do projeto. Uma entrada corrompida é refeita
([ADR-011](adr/0011-visualization-data-retrieval.md)).

Esta implementação é um backend **local em Linux**, adequado à pilha científica
existente e à interface Flet desktop ou servida por um backend Python.
SQLite, subprocessos e locks locais não constituem uma fila distribuída. Para
múltiplos servidores, a camada de tarefas deverá ser substituída por workers
externos e armazenamento compartilhado; os contratos de operações são a fronteira
para essa evolução. Flet estático no navegador e mobile não executam diretamente
esta pilha de ferramentas nativas. Um aplicativo empacotado deve configurar
`worker_python` para um interpretador Python com o ambiente científico instalado.

A geração de fingerprints e a escrita de arestas usam blocos. O índice LSH e o
grafo NetworkX continuam em memória; grafos densos, comparações exaustivas e
visualizações grandes ainda têm custo elevado. A similaridade compara todos os
pares por padrão. O modo LSH (`approximate=True`) aproxima a seleção de
candidatos e não garante recuperar todos os pares acima do limiar; vale somente
para Tanimoto, e as demais métricas usam sempre a busca exata. O custo da busca
exata cresce com o quadrado do número de compostos. Não foram realizados benchmarks com milhões de
compostos.

As classes BBB/HIA locais são heurísticas. O backend ADMET-AI opcional acrescenta modelos treinados, com saídas e versões registradas; esta implementação não valida sua aplicabilidade a novas séries nem transforma os resultados em evidência experimental.
Score, protonação, preparação de receptores, referências de RMSD e critérios de
consenso de docking exigem validação científica com os dados do estudo. O módulo
alternativo `caad/redocking.py` continua disponível, mas o wrapper ativo usa
`caad/docking.py`; consolidar essas implementações exige comparar seus resultados.

Não há instalador automático: o antigo `install.sh` foi removido em 15/12/2026,
porque não instalava o pacote, dependia de instaladores locais e de `sudo` e
relatava sucesso mesmo após falhas. O [guia de instalação](installation.md)
descreve o ambiente Conda e as ferramentas externas, e `biomolexplorer-check`
confere o ambiente, Chimera e DOCK6 antes da execução. Instalar as ferramentas
científicas continua sendo necessário para executar docking.

A CLI aceita caminhos locais confiáveis, incluindo caminhos absolutos. O workspace
Flet aplica autorização por projeto e restringe entradas, artefatos e configurações
ao seu escopo. Contas, convites, uploads e DAGs são persistidos em SQLite;
`PipelineService` coordena os workers e conserva snapshots por execução.
Consulte [o guia da interface](frontend.md) para instalação, formatos e limites.
Não há API HTTP pública dos serviços científicos nem isolamento por containers.

## Verificação

A suíte contém testes que executam importação sem rede, validação dos contratos, caminhos com
espaços, preservação de CSVs, propagação de erros, exclusões ADMET, deduplicação
PubChem e cache. Há integração real de worker ADMET, cancelamento, timeout,
histórico persistido e encadeamento fingerprints → similaridade → grafos.
A preparação de centros/cadeias também é testada com os motores simulados.
Convites de leitor/editor, recusa, mudança de papel, revogação e isolamento de
resultados têm testes de autorização. Os visualizadores têm testes de artefatos,
PNG/EGG, metadados moleculares, grafos vazios e sem arestas, empates no MCC,
hover/clique e pontos sobrepostos. A verificação local no navegador também cobre
convites, edição, acesso de leitor, revogação e exploração de gráficos.
Há regressões para convites alterados antes da aceitação, fechamento de janelas
após perda de acesso, respostas de consultas após logout e seleção de compostos
cuja renderização termina fora de ordem. Atualizações de colaboradores são
carregadas quando não há rascunho local, preservando o controle de revisões.
As consultas ChEMBL/PubChem são simuladas nos testes de recuperação; não foi
executada uma recuperação completa real nem um estudo de docking externo.
A construção e importação de wheel fora da árvore do projeto também são
verificadas, incluindo seus filtros e templates.

## Versionamento, portabilidade e colaboração

`project_locations` mapeia projetos para pastas escolhidas sem alterar o esquema
original de projetos. `project_state.py` mantém snapshots de metadados, membros,
assets, execuções concluídas, curadoria e arquivos por SHA-256 em `.history/`.
`project_history` identifica ação, autor e momento. Restaurações preparam os arquivos
e conferem os blobs antes da substituição; o diretório corrente é conservado para
recuperação se a operação falhar. Não há expurgo automático das versões; snapshots
na forma completa de versões anteriores podem ser compactados sob pedido, byte a byte
([ADR-009](adr/0009-project-migration-and-compatibility.md)).

`project_archive.py` exporta esses estados e arquivos sem credenciais; a versão 2
guarda cada conteúdo distinto uma vez em `objects/`, e a versão 1 ainda é lida. Importação
verifica manifesto, hashes, limite de expansão, caminhos e identificadores; ajusta
referências internas e adota resultados anteriores com configuração e integridade
compatíveis. Convites importados exigem aceite. `project_merge.py` reúne alterações
independentes; campos concorrentes geram conflito explícito. A interface salva
edições e consulta atualizações a cada dois segundos, preservando formulários abertos.

`bindings.py` compartilha as referências múltiplas entre canvas, DAG e cache.
`input_validation.py` valida os formatos científicos e une CSVs sem alterar os
originais. `provided_results` suspende as dependências de cálculo e registra
artefatos fornecidos. ADMET fornecido gera apenas a visualização dos descritores
existentes. Testes cobrem migração entre workspaces sem chamar o worker novamente,
restauração de arquivos e permissões, colisões de IDs, caminhos maliciosos, união
de entradas, validação e conflitos de colaboração. Veja [o guia de projetos](projects.md).

## Análises independentes de grafos

No modo individual, cada arquivo de similaridade selecionado gera uma análise
própria. No modo merge, relações e compostos selecionados são combinados em uma análise. Apenas blocos de
similaridade se conectam à entrada; arquivos externos validados e tabelas
opcionais de compostos também são aceitos.
`graph_inputs.py` percorre a cadeia de produtores para localizar os SMILES,
inclusive em fingerprints antigos sem metadados. Os caminhos resolvidos ficam
restritos ao projeto. A execução e a resolução do cache usam a configuração
guardada na execução; edições concorrentes do projeto não alteram uma análise
em andamento. As chaves incluem hashes dos arquivos e dos compostos inferidos,
independentemente dos caminhos da execução de origem.

`caad/graph_results.py` consome relações prontas validadas sem recalcular
similaridade. Arquivos externos sem tabela de compostos ainda geram topologia;
a interface informa que as estruturas e o fragmento estão indisponíveis.
A operação de grafos rejeita fingerprints e parâmetros de cálculo. Os helpers
científicos legados continuam disponíveis para chamadas Python independentes.
Arestas prontas duplicadas mantêm o maior peso, sem recalcular o conjunto.
Grafos completos preservam nós isolados. Layouts próprios do MCC, graus
normalizados, proveniência e estado da busca do fragmento acompanham os modelos
versionados. O visualizador nativo oferece escala de grau, zoom, organização
alternativa e popups moleculares. Serviços autorizados exportam os compostos
do MCC escolhido e uma figura com o fragmento e os painéis de graus.

O perfil químico por componente (`component_profiles.py`) é derivado sob
demanda do artefato salvo e fica em `view_cache.ViewCache`. Não altera
artefatos nem a identidade de `graphs`. Um cálculo interrompido não é gravado.
A aba Componentes (`ui/component_table.py`) lê esse perfil e liga cada linha
à rede e às estruturas.
O perfil inclui pontes, articulações e diversidade de scaffolds por componente,
e `network_thresholds.py` recalcula componentes em limiares maiores a partir das
arestas já gravadas — limiares menores exigiriam nova execução.

A seleção por componente é um filtro de entrada, não um arquivo novo:
`selection_views.py` reconhece `component_id` como um filtro de grupo, lido da
coluna `graph_component`, e `pipeline.py` prefere a tabela do grafo completo e
materializa a seleção como visão em cache antes do docking e do ADMET.

Os testes cobrem individual e merge, nomes arbitrários de similaridade, rejeição
de fingerprints como entrada direta, aliases, conflitos de códigos entre entradas, timeout
de MCS, proveniência, permissões, invalidação de cache e controles na própria
etapa. Veja o [guia do frontend](frontend.md) para interpretação e limites.


## Revisão de contratos e localização

`flow.input_types` compartilha o contrato variável de redocking entre canvas, seletor e formulário. `artifact_contracts.INTERNAL_PORTS` declara as portas que publicam resultados sem serem entrada de outro bloco — hoje as poses do redocking, cujo controle de RMSD não é um conjunto de dados — e `flow` as exclui dos tipos conectáveis, mantendo a proveniência e o papel de cada artefato intactos. O consenso mantém o alias Vina sincronizado e reúne todas as seleções antes da interseção por receptor e código molecular. `docking_inputs.py` restringe DOCK6 aos candidatos e referências correspondentes. A materialização preserva auxiliares preparados e filtra centros/metadados pela mesma referência. Scores degenerados no consenso recebem normalização finita.

`ui/localization.py` usa um tradutor por sessão e catálogos JSON empacotados. Traduz controles e mensagens conhecidas ao renderizar/atualizar, sem alterar valores editáveis, chaves de seleção ou dados persistidos. `verbatim` protege conteúdos fornecidos pelo usuário e identificadores científicos. A escolha fica no login e o idioma inicial em `--language`; não há estado global compartilhado entre usuários. Logs científicos permanecem na linguagem original.

A [validação do pipeline](pipeline_validation.md) reúne matriz, regressões e limites. O [manual do usuário](user_manual.md) descreve a execução completa. Ambos têm tradução e navegação nas páginas HTML geradas.


## Avaliação da dependência Chimera

O [guia de preparação com Chimera](chimera_migration.md) descreve os pontos de entrada ativos, opções de receptor e ligante, formatos exportados e diagnóstico. Chimera é a ferramenta de preparação; Vina e DOCK6 executam seus respectivos protocolos.

## Avaliação da dependência DMS

O [relatório do porte DMS](dms_migration.md) descreve a implementação SES nativa em `biomolexplorer.molecular_surface`, chamada diretamente pela preparação DOCK6. O formato DMS permanece como contrato com sphgen. NumPy e SciPy substituem a instalação do aplicativo; 31 superfícies de referência geradas pelo C validam o porte. Os fixtures não abrangem execução real de sphgen/docking.

## Recuperação flexível

`biomolexplorer.retrieval` centraliza modos, validação de identificadores e nomes seguros de coleções. PDB combina construtores RCSB com paginação POST limitada, retentativas/timeouts, downloads concorrentes validados e relatório de resultados. ChEMBL distingue busca de evidências por alvo de busca direta de moléculas; os campos da interface seguem o modo. Consulte [recuperação](retrieval.md) para contratos e limites.


## Controles de recuperação e curadoria de ligantes

`ui/color_palette.py` mantém códigos de cor internos e apresenta amostras visuais. Tags continuam aceitas no armazenamento para compatibilidade com projetos antigos, mas não são expostas nem utilizadas na busca da interface. `ui/folder_browser.py` uniformiza seleção no desktop/web, omite diretórios ocultos e cria e seleciona subpastas a partir do local atual.

`ui/pdb_results.py` oferece ações por estrutura nos resultados e na seleção de entradas. `ResultFiles.pdb_ligands` e `set_pdb_ligands` autorizam a estrutura e seu CSV pela execução/etapa, validam os resíduos reais, detectam conflitos por digest e salvam atomicamente com histórico e atualização dos manifests. O pipeline conserva a transferência automática dos metadados. `pdb_view.py` autoriza capacidades temporárias para o visualizador WebGL 3Dmol.js empacotado. O servidor desktop é restrito a loopback; `ui/web_host.py` monta as rotas privadas antes do Flet na mesma origem web.

`ui/activity_measures.py` pagina o snapshot público de `standard_type` em uma grade responsiva, preservando nomes científicos e seleção. O catálogo embarcado funciona sem novas chamadas de rede e aceita nomes adicionais. Organismos usam sugestões editáveis; ensaios usam os seis códigos oficiais descritos nos dois idiomas. Nenhuma dependência adicional foi necessária.


`project_folders.py` implementa destinos nomeados, confirmação vinculada ao estado da pasta e remoção permanente. A API `create_project_in_parent` recebe a pasta principal; `create_project(directory=...)` e a importação conservam o destino exato para compatibilidade. Operações de substituição/exclusão verificam propriedade, sobreposição, caminhos simbólicos e execuções ativas dentro de uma transação SQLite. A pasta antiga é movida para um diretório oculto irmão, permitindo restaurá-la se a criação falhar antes do commit. A exclusão física ocorre depois do commit, com registro persistente para repetir a limpeza em caso de falha. O visualizador converte endereços Flet `ws://`/`wss://` em páginas `http://`/`https://`, preservando host e porta.

## Regressões de redocking e idioma

A revisão inclui registros estruturados do pandas (que não aceitam fatiamento como listas), seleção pré-configurada sem nova solicitação, ausência de pares, resíduos inválidos, ferramentas ausentes, caminhos com espaços, cofatores e centros preparados. Erros de preparação são propagados com sua causa em vez de retornar um conjunto vazio.

Os testes percorrem formulários de todas as operações em inglês, verificam mensagens aninhadas de workers e preservam valores científicos e nomes personalizados. Rótulos dos templates, nomes padrão das etapas e seletores também acompanham o idioma da sessão. Mensagens originalmente em inglês são traduzidas para português quando apresentadas nessa sessão.

Os testes automatizados de integração substituem ferramentas externas na fronteira de execução. Após a análise dos logs de 6 de outubro de 2026, também foi executado o caso real 4M0E / 1YL / 604 / A com Chimera, Open Babel, Vina e PyMOL: com as opções originais, incluindo minimização do receptor e do ligante, o redocking concluiu e produziu RMSD de aproximadamente 0,149 Å. O teste complementar sem minimização produziu aproximadamente 0,215 Å. As execuções utilizaram cópias temporárias da entrada; esses resultados verificam o fluxo desse caso, sem estabelecer tolerâncias científicas para outros complexos.

## Consulta de resultados do redocking

`redocking_results.py` resolve simulações de etapas concluídas a partir dos metadados e do manifesto autorizado por `ResultFiles`. A identidade inclui a origem dos metadados e o par, mantendo coleções importadas independentes mesmo quando seus identificadores PDB coincidem. O serviço agrupa receptor, referência, poses e metadados associados; downloads ZIP preservam caminhos relativos para evitar colisões entre nomes. Cada leitura revalida a autorização do projeto.

`ui/redocking_results.py` apresenta a tabela paginada de RMSD e o popup de arquivos por simulação. Etapas em execução ou com falha continuam usando a consulta genérica de artefatos. `pdb_view.py` emite acessos temporários ao visualizador PDB/PDBQT/MOL2; troca de projeto ou sessão invalida ações pendentes. A visualização abre no navegador e usa o mesmo componente 3D dos PDBs recuperados.

Consulte [Logs e diagnóstico](logging.md) para o formato comum, contexto por execução, códigos de falha, resumo do job e o comando `PYTHONPATH=src python -m biomolexplorer.log_report`.


A camada `docking_data.py` preserva código, SMILES e pose nos dois sentidos Vina ↔ DOCK6. `result_tables` usa os resumos de todos os lotes e exclui tabelas redundantes por receptor. `DockingResults` e `DockingResultsTable` compartilham paginação, visualização das poses autorizadas e remoção auditada para os dois motores e o consenso. A seleção de esferas DOCK6 usa o centro do sítio preparado, permitindo candidatos independentes sem conformação Vina prévia.


`prepare_structures` também recebe `base_selected_mols`, `mol_filename` (padrão `compounds`), `receptor_prepared` e `docking_engines` (`vina`, `dock6` ou `both`; `vina` exporta o PDBQT que o Vina e o GNINA leem, e por isso `both` cobre os três motores). O pipeline identifica automaticamente receptores preparados nas entradas do redocking. Receptores prontos são copiados com seus arquivos complementares e centros, sem repetir o preparo; PDBs brutos seguem o preparo usado pelo redocking. Os candidatos externos são preparados em `Target/Compounds/compounds.csv`, com códigos e SMILES preservados e colunas `prepared_pdbqt` e/ou `prepared_mol2`. Vina e DOCK6 reutilizam esses arquivos sem outra minimização. O manifesto informa os formatos disponíveis; uma ferramenta cujo formato não foi exportado não pode usar essa saída. O CSV e todos os arquivos referenciados devem acompanhar a entrada. Chamadas legadas sem `base_selected_mols` continuam preparando somente estruturas.

Use um bloco separado para cada modo de receptor: não combine PDBs brutos com receptores preparados no mesmo bloco. O pH continua disponível para o preparo dos candidatos quando o receptor é reutilizado. Antes de preparar os compostos, o bloco verifica os centros do sítio (três coordenadas finitas) e os arquivos do receptor exigidos pela saída escolhida. Vina requer `.dockprep.pdbqt`; DOCK6 requer também `.dockprep.mol2` e `.noH.pdb`. O PDBQT permanece como arquivo de seleção do receptor nos dois casos. Arquivos ausentes interrompem o processo com o nome do arquivo necessário, sem refazer o preparo do receptor.

## Importação tipada e recuperação ZINC

`import_inputs.py` centraliza tipos por arquivo e validação de conjuntos, com fallback para `kind` em blocos antigos. `ui/import_files.py` oferece upload e seleção de arquivos do projeto na tabela de tipos, nomes e remoção. A interface valida o conteúdo ao enviar ou mudar o tipo; o pipeline revalida os grupos e publica a união dos tipos presentes em `asset_types`.

`zinc_retrieval.py` interpreta listas URI e scripts de download como dados, sem executá-los. Extrai e valida links, aplica retentativas e verifica redirecionamentos. Um `ThreadPoolExecutor` realiza até `download_workers` downloads simultâneos (padrão 4, limite 16), com sessão HTTP própria por tarefa e antecipação limitada. A consolidação molecular segue a ordem da lista na thread principal, evitando concorrência sobre a tabela e a escolha de conformeros. Downloads comprimidos são lidos por fluxo; MOL2s são separados em conformações individuais. Identificadores e estruturas são consolidados em `compounds.csv`, e `retrieval_report.json` registra a origem e os hashes. A materialização carrega as conformações referenciadas com a tabela; a preparação e os motores distinguem conformações de biblioteca de poses calculadas.

## Ajuda dos blocos, seleção de compostos e confirmação do docking

`ui/block_help.py` utiliza os contratos de `flow.py` para descrever entradas e saídas no popup de informação da biblioteca e do canvas. Conexões recusadas por validação são avisos esperados na interface, sem traceback; a edição permanece transacional e conserva o histórico de desfazer.

As referências de compostos do docking podem conter `compound_id`. `InputEditor` e `FileSelection` conservam a seleção por arquivo. `_materialize_docking_compounds` filtra cada referência, preserva conformações e arquivos preparados e só depois deduplica os compostos. A configuração da entrada faz parte da chave de materialização, separando seleções distintas do mesmo CSV. Um identificador ausente é recusado.

`requires_curation` preserva a seleção posterior para conexões automáticas. Docking Vina/DOCK6 com receptor e compostos previamente definidos por arquivo explícito executa sem repetir a confirmação. A validação dos arquivos, parâmetros e autorizações continua ocorrendo na resolução e na execução.

## Cenas moleculares e interações: revisão de 10 de outubro de 2026

`docking_scene.py` seleciona a pose e calcula contatos entre átomos pesados nas
coordenadas originais. `docking_interactions.py` recupera a topologia com RDKit,
classifica π–π paralelo/em T, ligações de hidrogênio com H explícitos, contatos
hidrofóbicos e van der Waals geométricos. Cada relação inclui tipo, cor, resíduo,
distância e extremos 3D; a paleta acompanha o payload da cena. A classificação
não executa o PLIP completo nem calcula energia.

`docking-viewer.js` usa os controles independentes de receptor/ligante e de H
preservados no arquivo. Formas 3D tracejadas mantêm espessura e geometria para
picking: callbacks de hover mostram tipo, resíduo, cadeia e distância. A legenda,
os filtros e a lista usam a mesma paleta. Relações coincidentes recebem um desvio
apenas no traçado, preservando extremos e distância química. Redesenho, filtros e
ocultação das camadas limpam formas e tooltip anteriores. `pdb-viewer.js` aplica os
mesmos estilos e filtro de H a estruturas isoladas.

`pdb_view.py` mantém as autorizações e os assets locais versionados por hash.
Topologia insuficiente desabilita classificação, preservando contatos. O guia
[Visualizador molecular](molecular_viewer.md) descreve o fluxo; o
[relatório de validação](validation/viewer_controls_2026-10-10.md) delimita a
cobertura geométrica e WebGL.

## ADMET, execução em lotes e manutenção de resultados

`admet_config.py` valida perfis e intervalos; `admet_predictors.py` resolve o preditor opcional e valida suas saídas; `admet_ai_runner.py` permite inferência em um ambiente Python isolado; `egg_plot.py` centraliza geometria e exportação. A interface `ui/admet_settings.py` separa objetivo, critérios e opções avançadas. Consulte [métodos e limitações](admet_research.md).

`vina_session.py` mantém mapas de afinidade por configuração no worker; alterações de receptor/caixa invalidam a sessão. `dock6_validation.py` verifica entradas e saídas MOL2. `preparation_failures.py` mantém a lista por composto, compartilhada com o pipeline. O fluxo DOCK6 usa grid comum por sítio e subprocessos independentes para candidatos. Erros globais continuam propagados. `stage_cache.py` inclui implementações de preparação, interoperabilidade e validação na assinatura, evitando reaproveitar resultados incompatíveis após mudanças de código.

`ui/action_help.py` organiza ajuda contextual; `ui/run_presentation.py` apresenta resumos de execução. A remoção de artefatos em `result_files.py` verifica permissão e execuções ativas, registra histórico e invalida referências. Veja [guia da interface](frontend.md#navegacao-canvas-e-execucoes-concluidas) e [evidências de execução](pipeline_validation.md#validacao-de-lotes-vina-e-dock6).

## Índice incremental de cálculos de docking

`calculation_cache.py` complementa o cache integral de `stage_cache.py` com
SQLite no diretório de cache configurado (que pode ser compartilhado entre jobs/projetos). `experiments(namespace,key,metadata)` identifica o protocolo;
`artifacts(namespace,experiment_key,role,sha256)` relaciona seus arquivos;
`objects(sha256,size)` deduplica o conteúdo. A publicação é transacional, depois
da validação. `subjects(namespace,experiment_key,role,identifier,input_sha256)`
permite consultas indexadas por composto, receptor, referência e hash de entrada.
A publicação usa locks compartilhados por chave, com até 64 arquivos de lock.
Objetos são conferidos por SHA-256 antes do
reuso; reflinks (ou cópias independentes) protegem o cache de alterações nas
saídas. Metadados preservam a origem de projeto/run/job quando disponível.

`structure_cache.py` separa receptores e ligantes de referência;
`redocking_cache.py` também publica pares concluídos para retomada independente
do estado final do run. `vina_batch.py` identifica cada cálculo pelo conteúdo
do receptor/ligante, opções efetivas e versão/binário do Vina, publicando poses
válidas antes de avançar. `dock6_cache.py` separa sítio/grids e cálculos por
composto, incluindo templates efetivos, executáveis e parâmetros DOCK6.
Hashes de arquivos grandes são memorizados por assinatura de arquivo durante
o lote, evitando reler grids a cada composto.

O scheduler mantém o atalho de etapa/lote integral e incorpora a identidade das
ferramentas no cache científico. Lotes com falhas individuais não são tratados
como resultados integralmente completos: a próxima execução reaproveita os
sucessos e tenta novamente os demais. A escolha de reuso existente é propagada
ao worker e controla também os checkpoints, sem novas opções na interface.

## Contrato atual de execução e resultados

[Ordem do DAG, seleção tardia, pausa/cancelamento, limpeza e reúso incremental](projects.md#execucao-selecao-tardia-e-preservacao-de-resultados). [Nomes públicos e linhagem](projects.md#nomes-publicos-e-rastreabilidade).

## Artefatos científicos e referências semânticas

As conexões novas persistem o identificador do bloco produtor, a porta tipada,
o modo dinâmico ou fixo e, quando aplicável, uma seleção de entidades. O
executor segue `referência → manifesto da execução → ocorrência do artefato →
entidade → armazenamento`; nomes de arquivos são usados somente pelos
adaptadores das ferramentas e pela compatibilidade explícita com projetos
antigos. `artifact_contracts.py` é a definição compartilhada de tipos,
cardinalidade e compatibilidade usada pelo canvas, validador e executor.

O registry SQLite registra manifestos, ocorrências imutáveis, hashes,
dependências, proveniência e entidades. `artifact_catalog.py` separa as quatro
identidades de um artefato em linhas consultáveis: o conteúdo em
`content_objects`, identificado pelo SHA-256 dos bytes; o artefato lógico em
`artifact_instances`, inalterado; a entidade científica em `artifact_entities`;
e a operação — uma execução de um bloco — em `operations`, com suas entradas e
saídas como arestas. Uma execução que reaproveita um resultado em cache aponta
para a operação que o produziu, de modo que o reuso é referência e não cópia. As
consultas por entidade, conteúdo, produtor, montante e jusante respondem apenas
pelos índices, sem percorrer diretórios. `catalog_schema.py` aplica as mudanças
de esquema em ordem, uma vez, de forma idempotente e não destrutiva, registradas
em `schema_migrations`; o modelo está em
[ADR-001](adr/0001-artifact-identity-model.md) e
[ADR-002](adr/0002-catalog-technology.md).

`content_store.py` é a única implementação do armazenamento endereçado por
conteúdo: publica em temporário, verifica o digest dos bytes escritos, marca o
objeto como somente-leitura e só então renomeia. `objects/<prefixo>/<digest>` é
o layout que `calculation_cache` já usava, que passa a delegar a ele sem mudar
tabelas, leitores nem endereços. `artifact_manager.py` é a fronteira entre o
catálogo e os bytes: adota um artefato publicado — o caminho publicado e o
objeto passam a ser dois nomes de um só inode somente-leitura, sem custo em
bytes, e `storage_ref` deixa de ser nulo ([ADR-013](adr/0013-published-result-management.md)) —,
resolve conteúdo com o digest verificado, entrega-o a um job compartilhado e somente-leitura — um hard
link, que não custa bytes onde não há copy-on-write — ou como cópia isolada e
gravável para um motor que reescreve a própria entrada, e explica a procedência
a partir das operações. `artifact_validation.py` aplica o contrato de conteúdo
de cada tipo, declarado em `artifact_contracts.CONTENT_CONTRACTS`: conteúdo que
falha nele não é publicado nem reusado. Como um resultado publicado é um nome do seu
objeto, apagar resultados varre também os objetos que nenhuma linha referencia
mais: a curadoria de um complexo, a poda ao salvar o pipeline e o Clear All
liberam os bytes que removeram. `storage.copy_out` é o caminho de saída: copiar
um objeto para fora devolve um arquivo que o dono pode escrever. Quando nada no
store do projeto guarda aquele conteúdo e o cache de checkpoints do run guarda,
a adoção **empresta o inode** do cache em vez de criar uma segunda cópia dele:
o resultado publicado, o objeto do cache e o objeto do projeto passam a ser um
inode com três nomes, e um doador ausente, não verificável ou em outro
dispositivo é apenas ignorado (#40). Os bytes
chegam ao armazenamento antes de qualquer linha os referenciar, de modo que uma
interrupção pode deixar bytes inertes, nunca uma referência pendente; as decisões estão em
[ADR-003](adr/0003-content-addressable-storage.md) e
[ADR-008](adr/0008-transactional-publication.md). A publicação indexa automaticamente
compostos, estruturas/cadeias, receptores, poses, comunidades e pares. Uma
seleção como `pdb:4M0E, chain:A` pode ser configurada antes da recuperação; após
a publicação, ela é conferida contra o índice e materializada apenas na
fronteira do programa científico. Seleções múltiplas de compostos criam uma
visão determinística em `.input-cache`, sem alterar o artefato de origem.

Referências dinâmicas acompanham a porta da execução corrente. Referências
fixas incluem execução e identidade do artefato e são resolvidas pelo manifesto
histórico, inclusive quando a mesma ocorrência foi reutilizada por mais de um
consumidor. O cache mantém sua assinatura científica; compartilhamento entre
blocos equivalentes é permitido durante a execução ativa, sem fazer um bloco
novo herdar silenciosamente o resultado histórico de outro ID.

Na abertura, gravação e importação, referências antigas recebem uma porta
somente quando há uma única compatibilidade válida. Casos incompatíveis ou
ambíguos permanecem intactos para revisão e são registrados em
`artifact_migration_issues`. O backfill é idempotente e não move, renomeia nem
reassocia silenciosamente arquivos científicos.

O JSON da execução é a autoridade sobre o que ela fez; o catálogo é derivado dele e
pode ser reconstruído (`recovery.rebuild_catalog`). Cada resultado publicado tem um
nível de proveniência (`full`, `partial`, `none`) derivado do que a execução
registrou; o planejador nunca adota automaticamente um resultado `none`, mas ele
continua visível e pode ser escolhido explicitamente
([ADR-012](adr/0012-metadata-authority-and-provenance.md)).
`legacy_index.index_project` indexa no lugar um projeto de versão anterior e guarda
os hashes observados separados dos publicados. `store_adoption` traz para a
gestão os resultados que já estão em disco, pelas mesmas duas chamadas da
limpeza: a simulação só lê e devolve o digest da lista, a aplicação recusa um
digest vencido, adota em lotes confirmados e grava a auditoria; um resultado
cujos bytes divergem da identidade registrada é recusado e deixado como está. `integrity.assess` informa falhas sem
repará-las, e `lifecycle` recupera dados derivados e restos só depois de uma
simulação confirmada pelo seu digest, sem tocar em envios, em nada que uma execução
referencie nem no conteúdo do histórico
([ADR-010](adr/0010-artifact-lifecycle-and-retention.md)). Os bytes são
relatados por duas regras distintas, porque um resultado publicado tem dois
nomes: uma classe recuperável informa o que apagar **aquele** nome libera, zero
quando o inode tem outro; o conjunto protegido e a pasta de um projeto excluído,
onde todos os nomes saem juntos, contam cada inode uma vez.
`scripts/catalog_maintenance.py` executa a avaliação somente leitura, e é também a
porta de entrada dos dois passos: `plan` imprime a simulação e `clean` aplica a
listagem que aquele digest cobre (#40). Antes disso o segundo passo não tinha
chamador em nenhum lugar, nem aqui nem na interface, para toda classe que não
fosse `history_snapshots`.


## Fluxo estrutural e de resultados atual

```mermaid
flowchart LR
    Inputs[Targets e compostos tipados] --> Preparation[Preparo Chimera ou checkpoints compatíveis]
    Preparation --> Vina[Docking Vina]
    Preparation --> Dock[Busca ou avaliação de pose conforme o modo DOCK6]
    Preparation --> Gnina[Docking GNINA, motor opcional]
    Vina --> Consensus[Uma linha ECR por fonte conectada]
    Dock --> Consensus
    Gnina --> Consensus
    Consensus --> Poses[Referências estruturais correspondentes ao alvo]
    Poses --> Sanitation[Saneamento genérico e parâmetros coerentes]
    Sanitation --> Amber[Amber Score nativo ou compatível em cópia local]
    Amber --> Results[Estruturas, energias, proveniência e cache verificado]
```

Consulte o [modelo de consenso](docking_consensus.md), o [suporte AMBER](amber_score_structural_support.md), a [referência exata da API](current_reference.md) e o [contrato de exclusão](projects.md#excluir-resultados-amber-e-solicitar-novo-calculo). Índices atendem à apresentação; não existe operação científica separada de análise relacional registrada.


## Compatibilidade de portas semânticas MD legadas

`md_semantic.semantic_context` cria um contexto destacado da execução atual para produtores de targets consumidos pelo Amber Score. Em um manifesto legado misto, pode completar a porta receptor-PDB ausente somente para produtor tipado de target, PDB disponível na execução atual e descritor sem porta declarada. Preserva identidades, caminhos e proveniência; não reescreve artefatos salvos, não substitui outra porta declarada e não toma publicações de outra execução. Referências fixadas e saídas realmente ausentes continuam sujeitas à resolução estrita.
