# Reaproveitar, recalcular, limpar e migrar

Este guia responde quatro perguntas práticas sobre os seus dados: o que a
próxima execução vai reaproveitar, como pedir um cálculo novo, o que pode ser
apagado com segurança e o que acontece quando um projeto vem de outra versão ou
de outro computador.

Quem quiser as decisões por trás do comportamento encontra-as nas
[ADRs](architecture_decisions.md). Para montar o pipeline passo a passo, veja o
[manual do usuário](user_manual.md); para pastas, histórico e equipe, veja
[projetos e versões](projects.md).

## O que é reaproveitado

O reaproveitamento acontece em dois níveis, e a diferença importa quando algo
não é reaproveitado:

| Nível | O que é | Quando é reaproveitado |
| --- | --- | --- |
| **Etapa** | O resultado publicado de um bloco inteiro | A configuração, as entradas e o código da operação são os mesmos, e os arquivos publicados conferem com os hashes registrados |
| **Unidade** | O menor cálculo que vale guardar: um par receptor–ligante, um receptor preparado, um ligante preparado, uma resposta de serviço | A assinatura da unidade é a mesma e o conteúdo guardado confere |

Por isso uma etapa pode ser recalculada **e ainda assim** terminar em minutos:
ela refaz a contabilidade, mas cada par que não mudou vem do checkpoint. E por
isso mudar um parâmetro de um bloco não joga fora o trabalho dos outros.

O que entra na assinatura de uma unidade é a pergunta científica inteira: a
operação e a sua versão, os parâmetros, as entradas **pelo conteúdo** (não pelo
caminho), as ferramentas com as suas versões e a implementação. Mover a pasta do
projeto, renomear um arquivo de entrada ou copiar o projeto para outro
computador não muda nenhuma dessas coisas — e não causa recálculo.

## Ver o que vai acontecer antes de executar

Quando o projeto já tem resultados, a execução pergunta se deve reaproveitá-los
("Reaproveitar dados e resultados?"). A resposta vale para a execução inteira:

- **Sim, reaproveitar**: cada bloco compatível com arquivos íntegros é
  considerado concluído; no redocking, receptores e pares compatíveis de
  execuções concluídas são reaproveitados, e só os pares novos ou alterados são
  calculados e acrescentados à tabela.
- **Não, executar de novo**: nada é adotado, **nos dois níveis**. Recusar o
  reuso também desliga os checkpoints verificados de preparação e de cálculo,
  não só os resultados das etapas, e cada unidade registra a decisão com o
  motivo `reuse_disabled`. Os arquivos guardados não são apagados: eles voltam a
  valer na execução seguinte, se você aceitar o reuso.

O plano da execução é calculado antes de começar e guardado com ela. Ele diz,
por bloco, se o desfecho previsto é reaproveitar, recalcular, ignorar o cache ou
ficar bloqueado por falta de entrada, e o motivo. O plano é uma **previsão
conservadora**: um bloco cuja entrada vai ser recalculada aparece como
"recalcular", porque as entradas dele ainda não são conhecidas. Se a etapa
anterior produzir exatamente os mesmos bytes, a execução ainda encontra acerto —
um acerto onde o plano previa recálculo é um resultado melhor, não uma
contradição.

Depois da execução, a decisão **registrada** diz o que de fato aconteceu, com o
motivo de cada recusa:

| Motivo | O que significa para você |
| --- | --- |
| `reused` | Veio de um checkpoint verificado |
| `no_candidate` | Nada guardado tem essa assinatura; é a primeira vez que esse cálculo é pedido |
| `signature_changed` | Existe um cálculo parecido, com outra assinatura; a diferença diz qual componente mudou |
| `content_changed` | Existe um checkpoint com essa assinatura, mas o conteúdo dele não confere com o hash registrado; ele não é adotado |
| `reuse_disabled` | O reuso foi desligado nesta execução |

`signature_changed` vem acompanhado do campo que divergiu — por exemplo "o
modelo de cargas difere: publicado `gas`, solicitado `am1bcc`". É a resposta à
pergunta "por que isto está sendo calculado de novo?".

## Pedir um cálculo novo

Há quatro caminhos, do mais local ao mais amplo:

| O que você quer | Como |
| --- | --- |
| Refazer um bloco e o que depende dele | Forçar o bloco pelo serviço (`submit(..., forced=[bloco])`); a cascata alcança os descendentes, porque um resultado novo muda as entradas deles |
| Ignorar o cache de um bloco só, sem cascata | `submit(..., bypass=[bloco])` |
| Refazer tudo nesta execução | Responder "Não, executar de novo" na pergunta de reaproveitamento |
| Apagar os resultados para recalcular do zero | "Remover todos os resultados" — remove os resultados gerados **e os caches de preparo** do projeto, preservando blocos, conexões, configurações, biblioteca, logs e histórico — ou remover o resultado de uma etapa |

Nesta versão, forçar um bloco e ignorar o cache de um bloco estão disponíveis
apenas pelo serviço Python (`PipelineService.submit`); a interface oferece a
pergunta de reaproveitamento e a remoção de resultados. Vale saber disso antes
de procurar um botão que não existe. A CLI `biomolexplorer <operação>` executa
uma operação isolada, fora do pipeline, e não aceita `forced` nem `bypass`; nela,
`BIOMOL_REUSE_RESULTS=0` e `BIOMOL_REUSE_PREPARATIONS=0` desligam o
reaproveitamento dos checkpoints de resultados e de preparação.

Pelo mesmo serviço também é possível:

| O que você quer | Como |
| --- | --- |
| Ver o plano sem executar | `execution_preview(token, projeto, stage_ids=..., bypass=..., forced=...)` devolve, por bloco, o desfecho previsto e o motivo |
| Saber o que uma execução interrompida ainda vale | `resume_plan(token, execução)` lista os blocos concluídos cujos arquivos publicados ainda conferem com os hashes registrados |
| Continuar uma execução interrompida | `continue_interrupted(token, execução)` inicia uma **nova** execução que adota os blocos que ainda conferem e força os demais, de modo que o que depende deles também é recalculado; a execução interrompida continua registrada como estava |

Uma execução interrompida nunca é retomada sozinha: continuar é sempre uma ação
explícita, e nenhum bloco é adotado apenas porque o seu estado registrado diz
"concluído" — o conteúdo precisa conferir.

Para os resultados AMBER, que têm o seu próprio fluxo de exclusão e recálculo,
veja [excluir resultados AMBER](projects.md#excluir-resultados-amber-e-solicitar-novo-calculo).

## Limpar espaço com segurança

A limpeza é sempre **duas etapas**: uma simulação que lista o que cada classe
recuperaria, com os bytes, e a aplicação, que recalcula a lista e **recusa** se
ela mudou desde que você olhou. A exclusão passa pelo diário de transações: os
arquivos vão primeiro para o `.history` do projeto, o banco confirma, e só então
eles são removidos. Uma interrupção de qualquer lado da confirmação é recuperada
na próxima abertura, e toda aplicação fica registrada em um arquivo de auditoria.

**O que nunca é apagado**, recalculado em cada simulação: os arquivos que você
enviou; todo caminho que alguma execução cita — resultados publicados, entradas
recuperadas, logs — inclusive de execuções em andamento; o conteúdo do histórico
que algum snapshot referencia; a pasta `.exports`, que guarda o que você
exportou de propósito; e os checkpoints de cálculo, que são trabalho científico
reaproveitável, não dados derivados.

**O que pode ser recuperado**, por classe:

| Classe | Padrão | O que é |
| --- | --- | --- |
| `derived_views` | sim | Índices de tabelas e imagens em cache; são refeitos quando necessários |
| `input_views` | sim | Visões de entrada que nenhuma execução referencia |
| `orphaned_objects` | sim | Objetos do armazenamento por conteúdo que nada referencia |
| `interrupted_leftovers` | sim | Restos de operações interrompidas |
| `orphaned_history` | não | Conteúdo do histórico que nenhum snapshot referencia |
| `history_snapshots` | não | Snapshots antigos com cópia completa das execuções, reescritos na forma compacta verificada |
| `materialized_inputs` | não | Cópias de entradas nas pastas das execuções que nenhuma execução referencia |
| `unreferenced_run_files` | não | Outros arquivos intermediários de execuções concluídas que nenhuma execução referencia |

Os bytes que a simulação informa são **os bytes que a remoção de fato libera**.
Uma visão de entrada é um link rígido para um objeto do store dentro de
`.input-cache`, então conteúdo idêntico é guardado uma vez, por mais
combinações que o selecionem: apagar uma visão não libera nada enquanto o objeto
existe, e o objeto fica reclamável — pela mesma classe `input_views` — quando
nenhuma visão o referencia. Uma limpeza que remove a visão e depois o objeto
informa os bytes no segundo passo, não no primeiro.

O mesmo vale para um resultado publicado, que desde esta versão é um nome do seu
objeto no armazenamento: apagar o nome publicado não libera nada por si. O que
você pede para remover — a curadoria de um complexo, a poda ao salvar o pipeline
e o Clear All — leva os objetos junto e informa quantos saíram.

Já o **conjunto protegido** da simulação responde a outra pergunta: não quanto
apagar um nome liberaria, e sim quanto o seu projeto ocupa. Ali cada arquivo é
contado uma vez, por mais nomes que ele tenha, e `shared` informa a parte que o
armazenamento também guarda sob o seu próprio endereço — paga uma vez para os
dois nomes juntos. O tamanho de um projeto excluído, na simulação da purga,
segue a mesma regra, porque a pasta inteira sai de uma vez.

As quatro classes padrão são derivadas ou restos. As outras quatro só entram se
você as escolher, e a mais valiosa delas costuma ser `history_snapshots`: na
medição da PHASE-07, os 463 snapshots do projeto grande ocupavam 211,7 GB e
caberiam em 19,6 GB na forma compacta, sem perder uma restauração.

Desde esta versão a forma compacta é a que uma alteração auditada **escreve**,
sem sinalizador: o snapshot guarda o JSON das execuções num objeto endereçado
por conteúdo e passa a referenciá-lo. As execuções que a forma completa repetia
eram dois terços daqueles 211,7 GB no projeto medido, e esse crescimento para.
A classe `history_snapshots` continua, porque trata do que as versões
anteriores já escreveram: ela lista apenas snapshots na forma completa e nunca
compacta um sem a sua confirmação. A forma completa continua sendo lida, então
um projeto escrito por uma versão anterior continua abrindo e restaurando, e a
exportação `.bme.zip` mantém as execuções embutidas, porque o pacote não leva
objeto para elas.

A simulação roda assim, e não escreve nada no workspace:

```bash
python scripts/catalog_maintenance.py plan --project <id> --all-classes --yes
```

**Apagar** o que a simulação lista exige o digest que ela imprimiu, e nada mais
acontece sozinho:

```bash
python scripts/catalog_maintenance.py clean --project <id> --all-classes --yes --digest <digest>
```

A aplicação refaz a simulação, recusa se o digest não confere mais, recusa
enquanto houver execução ativa e remove exatamente o que foi listado — pelo
diário de transações, então uma interrupção é recuperada na próxima abertura.
Deixa uma linha em `lifecycle_actions` e um arquivo de auditoria em
`.history/cleanup/` com cada caminho e cada tamanho. A seleção de classes faz
parte da listagem que o digest cobre: pedir a aplicação com outras classes é
recusado pelo digest, sem precisar de uma segunda conferência.

Até a #40 este segundo passo não existia em nenhum lugar — nem aqui nem na
interface, que nunca chamou `lifecycle.apply`. A ADR-010 descrevia dois passos e
só o primeiro tinha porta de entrada, para toda classe que não fosse
`history_snapshots`. Ligar a remoção à interface continua em aberto, e é uma
decisão de produto: um comando pede o digest, um botão não.

**Reescrever os snapshots antigos** na forma compacta, por outro lado, tem
comando próprio, porque é a migração de quem já tem histórico gravado pela
forma completa. Ele aplica uma classe só, `history_snapshots`, e não apaga nada:
cada snapshot é substituído por um equivalente cujo digest foi conferido, ou
fica como estava. São dois passos, e o segundo exige o digest do primeiro:

```bash
python scripts/catalog_maintenance.py plan --project <id> --classes history_snapshots --yes
python scripts/catalog_maintenance.py compact-history --project <id> --digest <digest> --yes
```

Se o projeto mudar entre um passo e o outro, o digest não confere e a aplicação
é recusada. Cada aplicação deixa uma linha em `lifecycle_actions` e um arquivo
de auditoria em `.history/cleanup/`. Com `--verbose`, o comando informa cada
snapshot à medida que o reescreve.

**Trazer para o armazenamento os resultados que já estão em disco** é a outra
migração com comando próprio, para quem tem resultados publicados por uma versão
anterior a esta. Ela não copia e não apaga: cada resultado passa a ser um nome do
seu próprio objeto, o que não custa bytes, e onde o mesmo conteúdo estava
guardado duas vezes a duplicata é liberada. Um resultado cujos bytes não
correspondem mais à identidade registrada é **recusado e deixado como está**.
São dois passos, e o segundo exige o digest do primeiro:

```bash
python scripts/catalog_maintenance.py plan-adoption --project <id> --yes
python scripts/catalog_maintenance.py adopt-results --project <id> --digest <digest> --yes
```

A simulação informa quantas ocorrências examinou, quantos arquivos cobrem,
quantos bytes entram na gestão e quantos a deduplicação libera. Cada aplicação
deixa uma linha em `lifecycle_actions` e uma auditoria em `.history/adoption/`.
Uma interrupção não precisa ser desfeita: um resultado ainda não adotado
continua sendo lido do seu caminho publicado, com o digest conferido lá, e
repetir o comando termina a migração.

Antes de qualquer um deles, vale rodar a avaliação de integridade, que só lê:

```bash
python scripts/catalog_maintenance.py assess --output relatorio.json
```

## Resultados concluídos não são reescritos

Um resultado publicado é entregue ao bloco seguinte por referência, sem cópia,
sempre que o consumidor lê uma única tabela idêntica ao artefato do produtor.
Para que isso seja seguro, cada operação roda com uma **barreira de escrita**:
numa pasta que não é dela, a operação pode criar arquivos novos, mas não pode
sobrescrever nem apagar um arquivo que já existia; a própria pasta de saída e a
pasta do job continuam livres. A barreira é aplicada no ponto em que os arquivos
são publicados e, depois da operação, um censo compara o estado dos arquivos
observados. Uma escrita proibida faz a etapa **falhar antes** de o resultado ser
registrado, com a mensagem que nomeia o arquivo e a ação (sobrescrever,
sobrescrever com uma cópia, remover).

Permissões de arquivo não bastariam: a publicação grava um temporário e o
renomeia sobre o destino, o que só exige permissão de escrita na pasta. Ações
explícitas do dono do resultado — a curadoria de ligantes do PDB, o reparo de
artefatos descrito abaixo e as renomeações da publicação — continuam podendo
reescrever, porque registram o novo conteúdo no manifesto.

## Manutenção do workspace pela linha de comando

Todas as manutenções ficam em `scripts/catalog_maintenance.py` e seguem a mesma
regra: nada roda sozinho, e o que altera o workspace exige `--yes` e, quando
apaga ou reescreve, o `--digest` impresso pela simulação correspondente. Se o
workspace mudar entre os dois passos, o digest não confere e a aplicação é
recusada. Somente `assess` e `plan-vacuum` abrem o banco em modo somente leitura
e dispensam `--yes`; os demais comandos abrem o workspace normalmente (o que
pode migrar o esquema) e por isso exigem `--yes` mesmo quando são simulações.

| Comando | Escopo | O que faz |
| --- | --- | --- |
| `assess` | workspace ou `--project` | Avaliação de integridade somente leitura; `--content` confere cada hash e `--history` lê todos os snapshots. Sai com código 1 se encontrar problemas |
| `index` | `--project` | Indexa no lugar um projeto de versão anterior; com `--adopt`, também traz para o armazenamento, por link, o conteúdo verificado |
| `rebuild` | `--project` | Reconstrói o catálogo do projeto a partir do JSON das execuções, que é a autoridade |
| `plan` / `clean` | `--project` | Simulação e aplicação da limpeza por classes (`--classes`, `--all-classes`) |
| `compact-history` | `--project` | Reescreve snapshots antigos na forma compacta verificada |
| `plan-adoption` / `adopt-results` | `--project` | Traz para o armazenamento os resultados já publicados |
| `plan-vacuum` / `vacuum` | workspace | Devolve ao sistema de arquivos as páginas livres do banco |
| `plan-locations` / `reconcile-locations` | workspace | Torna consistente o registro das pastas dos projetos |
| `plan-artifact-repair` / `repair-artifacts` | workspace | Restaura índices de produtor reescritos por engano, quando a restauração pode ser provada |

Opções comuns: `--data-dir` (padrão `~/.local/share/biomolexplorer`), `--output`
para gravar o relatório JSON e `--verbose` para acompanhar o progresso.

### Devolver ao disco o espaço do banco

Apagar resultados libera páginas dentro do banco SQLite, mas o arquivo não
encolhe: o SQLite só devolve páginas livres ao sistema de arquivos num `VACUUM`,
e nenhuma ação da aplicação o executa automaticamente.

```bash
python scripts/catalog_maintenance.py plan-vacuum
python scripts/catalog_maintenance.py vacuum --digest <digest> --yes
```

A simulação só lê e informa o tamanho do arquivo e do WAL, as páginas livres e a
sua fração, o tamanho estimado depois, o espaço temporário necessário — da ordem
do tamanho do banco — e o espaço livre no disco. A aplicação recusa se o digest
mudou, se não houver espaço temporário suficiente ou se o banco já acusar erro de
integridade. Ela conta as linhas de cada tabela e roda `integrity_check` antes e
depois, informa os bytes liberados e registra a ação em `lifecycle_actions`.
Feche a interface antes: o `VACUUM` reescreve o arquivo inteiro.

### Reconciliar as pastas dos projetos

```bash
python scripts/catalog_maintenance.py plan-locations --yes
python scripts/catalog_maintenance.py reconcile-locations --digest <digest> --yes
```

A simulação diz, para cada projeto, como a pasta é resolvida e o que está
inconsistente:

| Situação | Ação aplicada |
| --- | --- |
| Projeto excluído cuja linha nomeia uma pasta que não existe | As linhas do projeto são removidas |
| Pasta presente no caminho padrão, sem linha registrada | A linha é gravada, e a localização passa a ser explícita |
| Projeto **não** excluído cuja pasta desapareceu | Apenas relatado: só o dono decide |
| Sem linha e sem pasta no caminho padrão | Apenas relatado: é o que uma cópia do banco produz para um projeto íntegro |

### Reparar artefatos reescritos

Versões anteriores do redocking reescreviam a tabela `pdb_codes.csv` dentro da
pasta do bloco que havia recuperado as estruturas, truncada aos pares que
sobreviveram ao preparo; a partir daí, as unidades que dependiam dela deixavam
de ser reaproveitáveis.

```bash
python scripts/catalog_maintenance.py plan-artifact-repair --yes
python scripts/catalog_maintenance.py repair-artifacts --digest <digest> --yes
```

O reparo **restaura** em vez de registrar o estado atual: a tabela é reconstruída
a partir dos arquivos intactos ao lado dela e só é aceita se o seu SHA-256 for
igual ao digest que as unidades afetadas registraram. Nada é escrito sobre bytes
que não se possa provar; casos ambíguos — reconstrução que não confere, mais de
um digest compatível, linhas a mais no arquivo em disco, arquivo com mais de um
nome no sistema de arquivos ou arquivos de apoio ilegíveis — são relatados e
deixados como estão.

### Reconstruir o catálogo

```bash
python scripts/catalog_maintenance.py rebuild --project <id> --yes
```

O JSON de cada execução é a autoridade sobre o que ela fez; o catálogo é uma
projeção dele. `rebuild` recupera transações interrompidas, apaga as operações
catalogadas do projeto e as deriva de novo, informando as contagens antes e
depois. Use-o quando `assess` acusar divergência entre catálogo e execuções.

### Medir as raízes de cache

```bash
python scripts/audit_cache_roots.py --output inventario.json
python scripts/audit_cache_roots.py --project-dir <pasta-do-projeto> --content --output projeto.json
```

O inventário só lê. Ele informa onde fica cada raiz de cache (por exemplo
`BIOMOL_CACHE_DIR` e `BIOMOL_PREPARATION_CACHE`), o que ela guarda e, com
`--content`, quanto do conteúdo já está no armazenamento do projeto ou no
catálogo. Serve para decidir com medições antes de remover uma raiz à mão;
`--published` compara os armazenamentos com uma árvore de saída de execução.

## Abrir um projeto de outra versão ou de outro computador

Nada é convertido às escondidas e nada é adivinhado.

**Projeto de uma versão anterior.** Ele abre e funciona. Na primeira abertura, o
catálogo é preenchido a partir do que as execuções registraram — uma operação
idempotente, que pode ser interrompida e retomada. Arquivos que não existem mais
ou que não podem ser lidos são **registrados** como lacuna, não inventados: um
resultado sem o hash da saída continua visível e baixável, mas não é adotado
como acerto de cache, porque não há como verificá-lo. Essa é a diferença entre
"está ali" e "confere".

Indexar um projeto antigo no lugar, quando você quiser antecipar isso:

```bash
python scripts/catalog_maintenance.py index --project <id> --yes
```

**Outro computador.** Exporte o projeto e importe-o no destino; o arquivo
exportado é desduplicado e verificado na importação, e o formato anterior
continua sendo lido. Dois projetos que compartilham conteúdo podem ser
importados no mesmo workspace. A importação **não** desduplica entre projetos do
destino: cada projeto mantém o seu próprio armazenamento, o que mantém a
exclusão de um projeto independente dos outros. O passo a passo da exportação
está em [projetos e versões](projects.md#migrar-para-outro-computador).

**Caminhos que mudaram.** Como as entradas entram na assinatura pelo conteúdo, e
não pelo caminho, mover a pasta do projeto não causa recálculo. Referências que
não podem mais ser resolvidas são registradas como incompatíveis ou ambíguas, e
a interface pede a sua escolha em vez de escolher por você.

## Se algo não confere

| Sintoma | O que fazer |
| --- | --- |
| Um bloco recalcula e você não sabe por quê | Veja o motivo registrado da decisão; `signature_changed` nomeia o componente que mudou |
| Um resultado antigo não é adotado | Provavelmente não tem o hash da saída registrado (resultado de uma versão anterior); ele continua visível, mas não é reaproveitado |
| O projeto ocupa mais do que deveria | Rode a simulação de limpeza com `--all-classes` e olhe as classes opcionais antes de decidir |
| Você suspeita de arquivo corrompido | Rode `assess`; com `--content` ele confere os hashes byte a byte, e só lê |
| O banco continua grande depois de apagar resultados | Rode `plan-vacuum`; o arquivo só encolhe num `VACUUM` |
| Um projeto não abre porque a pasta não é encontrada | Rode `plan-locations --yes` e leia a situação informada |
| `assess` acusa divergência entre catálogo e execuções | Rode `rebuild --project <id> --yes` |
| Unidades de redocking deixaram de ser reaproveitadas | Rode `plan-artifact-repair --yes` para ver se há índice de produtor a restaurar |
| Uma etapa falhou citando um arquivo que ela tentou sobrescrever | É a barreira de escrita: a operação tentou alterar o resultado de outro bloco; relate o caso com o log da etapa |
