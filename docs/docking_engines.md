# Motores de docking: instalação, modos e interpretação

[Portal de documentos](../index_doc.html) · [English](en/docking_engines.md) · [Modelo do consenso](docking_consensus.md) · [Instalação](installation.md)

A plataforma executa três motores de docking. Este guia descreve o que cada um calcula, como instalar e configurar o GNINA, a diferença entre escore, reavaliação e docking completo, como montar um consenso híbrido e o que cada número pode e não pode sustentar.

**Nenhuma afirmação de desempenho preditivo superior é feita aqui.** Não há, neste repositório, uma validação prospectiva com ativos e decoys que compare os três motores; enquanto não houver, "mais motores" significa mais evidência independente a inspecionar, não um ranking melhor.

## 1. Os três motores

| Motor | O que calcula | Coluna `score` | Direção | Obrigatório |
| --- | --- | --- | --- | --- |
| AutoDock Vina | Busca conformacional com função empírica | Afinidade em kcal/mol | Ascendente (menor é melhor) | Sim |
| DOCK6 6.11 | Busca com ancoragem/grade, Grid Score e AMBER Score, footprint por resíduo | Energia do escore escolhido | Ascendente | Sim |
| GNINA | Busca conformacional pontuada por rede convolucional, ou reavaliação de poses existentes | A métrica declarada em `ranking_metric` | **Depende da métrica** | Não |

Vina e DOCK6 são verificados pelo `biomolexplorer-check` como protocolos obrigatórios: sem eles, os grupos correspondentes aparecem como bloqueados. O GNINA é **opcional em toda a plataforma** — uma máquina sem ele não é uma máquina quebrada, e nenhum protocolo existente depende da resposta ser sim.

O GNINA lê exatamente os mesmos arquivos preparados que o Vina: o receptor e o ligante em PDBQT, produzidos pela mesma preparação. Por isso a escolha de motores na preparação oferece "Vina e GNINA (mesmo PDBQT)" como uma opção só — não há um preparo próprio do GNINA a executar.

## 2. O engano mais caro: escore, reavaliação e docking completo

As três coisas abaixo produzem números com a mesma aparência e significados diferentes.

| | O que faz com a geometria | Custo | O que o número responde |
| --- | --- | --- | --- |
| **Escore** (`--score_only`) | Nada: pontua a pose exatamente onde ela está | Uma avaliação por pose | "Quanto esta pose vale segundo esta função?" |
| **Reavaliação** (bloco *Reavaliar poses com GNINA*) | Nada: é o escore aplicado em lote às poses que outro motor publicou | Uma avaliação por pose, em lote | "Como a rede ordena as poses que o Vina/DOCK6 já encontrou?" |
| **Docking completo** (bloco *Docking com GNINA*) | Gera conformações novas dentro de uma caixa declarada | Uma busca por composto, ordens de grandeza mais cara | "Que poses este motor encontraria, e como as ordena?" |

A consequência prática é a independência da evidência. Uma reavaliação **não** é uma medição independente do motor que produziu a pose: a geometria é a mesma, só a função que a pontua muda. Um docking completo é uma busca própria, e aí sim as poses podem divergir.

Por isso o bloco de reavaliação aceita apenas a estratégia `rescore`, a única que pontua sem mover o ligante. O GNINA aceitaria `refinement` e as variantes Metropolis, que otimizam a conformação enquanto a pontuam — mas uma pose refinada já não é a pose que o Vina publicou, e a comparação que o bloco existe para fazer passaria a ser entre uma pose medida e uma pose melhorada. A estratégia `none` fica de fora por outro motivo: sem a rede, a execução informa apenas a afinidade empírica, que é o número que o Vina já publicou, e o bloco custaria uma execução por pose para dizer o que a campanha já sabia.

### Uma pose por arquivo

O GNINA lê **uma** conformação por arquivo de ligante. Os motores não publicam assim: a Vina põe todas as poses de um composto num único PDBQT, envoltas em `MODEL`/`ENDMDL`, e o próprio GNINA publica seu docking em SD files de vários registros. O bloco de reavaliação recorta a pose citada antes de chamar o motor, copiando as linhas de átomo caractere por caractere, e publica em `conformer_index` e `conformers_in_file` qual pose leu e de quantas.

Isso não é detalhe de implementação: entregar o arquivo publicado como está faz o GNINA recusar o PDBQT com `Unknown or inappropriate tag` — a campanha falha inteira — e, pior, faz o SD file **passar**, com o motor respondendo sobre todos os registros e o primeiro número sendo publicado sem dizer de qual pose veio. As duas coisas aconteceram em dados reais antes da correção; veja [gnina_real_engine_2026-12-21](validation/gnina_real_engine_2026-12-21/README.md), seções 2 e 3.

No bloco de docking, todas as estratégias são aceitas, inclusive `none`: ali mover o ligante é o objetivo, e desligar a rede para deixar a função empírica decidir é uma campanha legítima — um docking Vinardo, por exemplo — e não um caso degenerado.

## 3. Métricas do GNINA e para que lado cada uma aponta

O GNINA publica três números por pose, e eles não apontam para o mesmo lado:

| Métrica | Significado | Melhor quando |
| --- | --- | --- |
| `CNNscore` | Qualidade da pose prevista pela rede | Maior |
| `CNNaffinity` | Afinidade de ligação prevista pela rede | Maior |
| `minimizedAffinity` | Escore empírico de docking, em kcal/mol | Menor |

`CNNvariance` é gravada quando o GNINA a imprime, e sua ausência não é saída malformada.

Os rótulos foram lidos do código-fonte do próprio GNINA (`gninasrc/main/main.cpp` para a saída padrão e `gninasrc/lib/result_info.cpp` para os arquivos de pose), não da documentação, que não os descreve. A mesma quantidade aparece como `Affinity:` na saída padrão e `minimizedAffinity` no arquivo de pose; a plataforma normaliza o nome em vez de usar a grafia que por acaso foi lida.

**As três vêm da mesma passagem da mesma rede.** São correlacionadas por construção, e a plataforma trata o motor como **uma** fonte de ranqueamento. O formulário ranqueia por uma métrica declarada; as outras duas continuam gravadas por pose, para auditoria. Entregar duas métricas ao consenso como se fossem fontes distintas deixaria um modelo votar duas vezes numa média que supõe independência, e por isso exige declaração explícita (veja a [seção 7.1 do modelo](docking_consensus.md)).

`CNNaffinity` e `minimizedAffinity` discordam com frequência. Duas campanhas que ranquearam por métricas diferentes produziram fontes diferentes, ainda que ambas se chamem `gnina` — e é por isso que a métrica e sua direção viajam em toda linha publicada.

## 4. Instalar o GNINA

O motor é o programa em [github.com/gnina/gnina](https://github.com/gnina/gnina) — aquele cujo `--score_only` imprime CNNscore, CNNaffinity e Affinity, e cujo `--cnn_scoring` aceita `none`, `rescore`, `refinement`, `metrorescore`, `metrorefine` e `all`. Um programa diferente com o mesmo nome responderia `--version` e discordaria de todo o resto.

A instalação não é feita por `pip` nem pelo `requirements.yml`: o GNINA depende de bibliotecas que a plataforma não gerencia, e por isso não é declarado como dependência deste repositório. Há dois caminhos.

**Pelo instalador**, que é o recomendado:

```bash
python scripts/setup_gnina.py --check   # esta máquina aguenta?
python scripts/setup_gnina.py           # se aguentar
```

Ele instala o binário que o upstream publica — um só, `gnina.cuda12.8.static`, para Linux em x86_64 contra CUDA 12.8 — com o `sha256` conferido contra o publicado. Preferir o release ao HEAD tem uma razão que é nossa e não do upstream: **a versão fica identificável**, e é ela que vai para `gnina_version` em cada linha publicada; um build do HEAD reportaria uma versão de desenvolvimento, e um resultado que não sabe nomear a versão do seu motor não é reproduzível.

Três coisas que esse binário ensina sobre o seu próprio nome:

- **"Static" não quer dizer autocontido.** Ele exige o runtime CUDA 12 e o cuDNN 9, cerca de 2,8 GB que não vêm junto. O instalador os põe num ambiente conda próprio e grava o caminho no executável, para dispensar `LD_LIBRARY_PATH`.
- **O `ldd` subestima essa dependência.** O cuDNN 9 carrega suas partes por `dlopen`, então elas não aparecem como dependências de ligação. Consequência direta: um `--version` bem-sucedido não prova que a rede roda. Só um escore com `--cnn_scoring` exercita o cuDNN.
- **Gravar o caminho altera os bytes.** O digest do binário instalado nunca é igual ao que o upstream publica. Como é o instalado que entra no registro de runtime do resultado, o manifesto `.gnina-install.json` guarda os dois, e é ele que liga a proveniência ao release.

**Compilando por conta própria**, seguindo as instruções do upstream, também funciona: a plataforma não exige que o motor tenha vindo do instalador, e não há manifesto nesse caso — o relatório informa a versão e onde achou o executável, sem alegar release nem digest de upstream.

Em qualquer dos dois casos, a plataforma encontra o executável nesta ordem:

1. O caminho que o administrador configurou em `--gnina-path`.
2. A variável de ambiente `BIOMOL_GNINA_PATH`.
3. O `PATH`, como o worker científico o vê — a pasta do Python do worker primeiro, depois o `PATH` do processo.
4. As pastas de compilação usuais: `~/progs/gnina/build/bin`, `~/progs/gnina` e `~/gnina`.

Tanto `--gnina-path` quanto a variável aceitam o executável ou a pasta que o contém. Um caminho configurado e ausente **não é substituído em silêncio** por outro: a resposta é "não há motor", para que o relatório mostre a configuração em vez de rodar um binário diferente do que foi pedido.

```bash
# Conferir o que esta máquina encontraria
biomolexplorer-check --gnina-path ~/progs/gnina/build/bin/gnina

# Subir a interface com o motor configurado para todos os projetos
biomolexplorer-ui --web --gnina-path ~/progs/gnina/build/bin/gnina
```

O verificador nunca bloqueia nada por causa do GNINA. Um motor ausente é reportado como ausente, no nível informativo. Um caminho que foi configurado e não roda vira **aviso**, porque alguém pediu aquele motor pelo nome. Um executável que roda mas se recusa a dizer sua versão também vira aviso: é usável, mas um resultado que não sabe nomear a versão do motor que o produziu não é reprodutível.

### Por que o campo é somente leitura na interface

`gnina_path` é **instalação do administrador**, como o caminho do DOCK6. No formulário o campo aparece preenchido e somente leitura, com a versão detectada ao lado. Um projeto não pode nomear o executável que o servidor vai rodar: num servidor web multiusuário isso seria um campo de execução arbitrária para qualquer editor de projeto. Se a etapa chega ao validador com um caminho próprio e o servidor tem motor configurado, o caminho do servidor substitui o do projeto; se o servidor não tem motor nenhum, a etapa é recusada pelo nome, não executada.

## 5. CPU e GPU

| Parâmetro | Efeito |
| --- | --- |
| `use_gpu` | Opcional **nos dois sentidos**: desmarcado, a plataforma passa `--no_gpu`; marcado, usa a GPU |
| `gpu_device` | Qual GPU usar quando há mais de uma; só tem efeito com a GPU habilitada |
| `cpu_count` | Núcleos por composto (docking) ou por pose (reavaliação); `0` deixa o GNINA decidir |
| `seed` | A semente que a busca recebe; em branco, o GNINA sorteia a sua e o resultado registra que não houve semente. **Ela sozinha não torna a execução repetível** — veja abaixo |
| `timeout` | Um composto ou pose que exceder esse tempo é registrado como falha e não interrompe o lote |
| `exhaustiveness` | Proporcional ao tempo. O padrão do GNINA é 8; a plataforma usa 20, como no Vina |
| `num_modes` | Quantas poses por composto o GNINA pode devolver; todas ficam gravadas |

Uma máquina sem GPU roda os dois blocos em CPU. Uma máquina com GPU só a usa quando a campanha pede, porque **qual dispositivo executou um cálculo faz parte do que precisa ser reprodutível** — cada linha publicada grava `hardware` como `cpu` ou `gpu`. O bloco de reavaliação roda em CPU por construção nesta versão.

A GPU muda o tempo de execução, não o significado do escore. Na reavaliação, medido no motor real, ela rende 2,4× e os números batem até a quarta casa decimal — não há busca ali, só a passagem pela rede. No docking a diferença é outra: 27× mais rápido e **resultados diferentes**.

**A semente fixa a busca junto com a contagem de linhas de execução, não sozinha.** Duas execuções do docking no mesmo dispositivo, com a mesma semente, divergiram em 4 compostos de 5, e entre CPU e GPU divergiram nos 5, com a ordem final mudando em todas as posições. Com `cpu_count=1` as execuções voltam a ser idênticas. Quem quebra é o paralelismo, não a semente.

Por isso a tabela do docking grava `cpu_threads`, `gpu_device` e `repeatable`, esta última verdadeira só quando há semente, sem GPU, com uma linha de execução. Para repetir um docking com GNINA: `cpu_count=1` e sem GPU — ao custo de abrir mão dos 27×. As medições estão em [gnina_real_engine_2026-12-21](validation/gnina_real_engine_2026-12-21/README.md), seção 10.

## 6. A caixa de busca é declarada, nunca derivada

O GNINA sabe inferir uma caixa a partir de um ligante de referência (`--autobox_ligand`). A plataforma **não usa** essa opção. O centro vem do mesmo `centers.csv` que os outros motores leem, e as dimensões vêm do formulário, com o mesmo significado das dimensões do Vina.

O motivo é o consenso: uma campanha que dá ao Vina um centro e um tamanho e ao GNINA uma caixa inferida não deu aos dois motores o mesmo sítio, e a comparação que vem depois seria entre buscas de volumes diferentes. Uma etapa que chega sem centro é recusada — ancorar o ligante na origem produziria poses de aparência válida.

## 7. Exemplos de consenso híbrido

O consenso tem uma porta tipada por motor: `base_vina_path`, `base_dock6_path` e `base_gnina_path`. A porta do GNINA aceita os dois modos, porque ambos ranqueiam compostos contra receptores. Uma porta conectada é a única declaração de que aquele motor participa: uma pasta `Gnina` ao lado da campanha não é convite, e um projeto de dois motores salvo publica exatamente o que publicava.

**Três motores, cobertura completa.** O modelo pronto `Três motores → consenso` monta `retrieve_structures → redocking → retrieve_compounds → docking_vina → docking_dock6 → docking_gnina → consensus`. Mantenha `pairing` em `all`: cada composto só recebe linha onde os três avaliaram o mesmo alvo. É a política mais conservadora e a que produz o número mais comparável.

**Dois motores, com o GNINA no lugar do Vina.** DOCK6 + GNINA é um consenso válido e não exige o Vina. Conecte as duas portas; a plataforma não procura uma pasta `Vina` de uma campanha que não existe.

**Um motor que entrou depois.** Se o GNINA rodou só em parte dos alvos, `pairing='all'` apaga as linhas em que ele faltou — possivelmente todas. `any-two` mantém o composto visto por pelo menos duas fontes, com a cobertura real declarada na tabela. A ausência continua penalizada nos dois casos; o que muda é quem recebe linha. O [exemplo 6 do modelo](docking_consensus.md) mostra a mesma campanha sob as duas políticas, com números.

**Reavaliação como segunda fonte.** Conectar Vina e uma reavaliação GNINA das poses do próprio Vina é tecnicamente possível e cientificamente delicado: as duas fontes compartilham a geometria, e o consenso vai tratá-las como se fossem independentes. Se o objetivo é comparar funções de pontuação sobre a mesma pose, leia a tabela da reavaliação, que traz o escore de origem e as métricas do GNINA lado a lado — essa comparação é mais direta do que uma média.

**Precedência de pose.** A linha do consenso cita uma pose, e a ordem é declarada em `pose_order`; o padrão conserva a precedência histórica (`dock6`, depois `vina`). Footprint e procedência vêm somente da fonte que fala pela linha, sem alternativa: uma fonte sem footprint deixa a linha sem footprint, em vez de apresentar a geometria de outro motor como sendo a desta linha.

## 8. O que cada número é: quatro tipos de evidência

Esta seção existe porque a tabela publicada mistura os quatro, com a mesma aparência.

**Dado calculado.** Coordenadas de pose, RMSD, energias empíricas (Vina, Grid Score, `minimizedAffinity`), contatos e footprints por resíduo. São o resultado determinístico de uma função declarada sobre uma geometria declarada. Erram pela aproximação da função, não pela incerteza de um modelo ajustado.

**Modelo treinado.** `CNNscore` e `CNNaffinity`. São a saída de uma rede convolucional ajustada a um conjunto de complexos, e herdam o que esse conjunto contém e o que ele omite. A plataforma registra **qual modelo** produziu o número (`cnn_model`, vazio quando é o conjunto padrão do GNINA) porque trocar o modelo muda o que a métrica significa; não reafirma aqui a composição do treino, que pertence ao GNINA e à versão instalada. Uma previsão de afinidade não é uma medição de afinidade.

**Heurística da plataforma.** A normalização de ranks em [0,1], a relevância exponencial, a média geométrica entre alvos, a penalização de cobertura, a política de pareamento e os pesos iguais de 1/S. São escolhas explícitas do BioMolExplorer, documentadas no [modelo do consenso](docking_consensus.md), inspiradas no ECR publicado mas não idênticas a ele. Um valor de consenso não é energia, probabilidade de ligação, p-valor nem confiança calibrada.

**Evidência experimental.** Nada nesta tabela. Atividades medidas vêm das bases consultadas (ChEMBL, PubChem) e de literatura; poses cristalográficas vêm do PDB. A comparação entre o que a plataforma calculou e o que foi medido é trabalho do estudo, e é o único tipo de evidência capaz de sustentar uma afirmação de desempenho preditivo.

## 9. Reprodutibilidade

Cada linha publicada pelos blocos do GNINA grava a métrica e sua direção (`ranking_metric`, `ranking_direction`), a versão do motor (`gnina_version`), a estratégia (`cnn_scoring`), o modelo da rede (`cnn_model`), a função empírica (`empirical_scoring`), o dispositivo (`hardware`), a semente (`seed`) e, no docking, o esforço de busca (`exhaustiveness`, `num_modes`) e a caixa (`box_center`, `box_size`), além de `poses_generated` e do índice da pose citada.

Para repetir uma campanha de docking: mesma versão do motor, mesmo modelo, mesma estratégia, mesma caixa, mesma semente **e uma linha de execução, sem GPU**. A coluna `repeatable` diz se a execução publicada atende a essas condições; faltando qualquer uma delas, ela diz `False` em vez de sugerir determinismo. A reavaliação não faz busca, então repete em qualquer dispositivo, a menos das últimas casas decimais da rede.

O que **não** é reprodutível a partir da tabela: a composição do conjunto de treino da rede e a soma em ponto flutuante entre dispositivos diferentes.

A identidade do binário não está na tabela, mas está registrada. O `sha256` do executável que rodou entra no registro de runtime do estágio, em `tools.gnina`, nos dois blocos; no docking ele entra também na chave de cache, junto das demais ferramentas científicas. A consequência prática é que um GNINA recompilado com outros pesos **não** é tomado por acerto de cache do anterior, mesmo que responda a mesma string de `--version` — que é justamente o caso em que a versão sozinha não bastaria. O caminho de instalação, esse não faz parte do experimento: o mesmo binário em outra pasta é o mesmo binário.

A identidade de processamento cobre o resto: mudar o código de um bloco muda sua assinatura de cache, e resultados anteriores deixam de ser reaproveitáveis como resultados do novo cálculo. Veja [reaproveitar, recalcular, limpar e migrar](reuse_and_cleanup.md).

## 10. Limites conhecidos

- O docking com GNINA não é repetível em paralelo nem em GPU, mesmo com semente. A coluna `repeatable` declara isso por linha; veja a seção 5.
- Não há comparação prospectiva entre os três motores com ativos e decoys. Nenhuma afirmação de superioridade preditiva é feita, e nenhuma deve ser derivada da existência do bloco.
- O consenso não penaliza discordância entre fontes nem garante desempenho mínimo em cada alvo; veja os exemplos 4, 5 e 6 do [modelo](docking_consensus.md).
- A reavaliação não produz evidência independente do motor que gerou a pose.
- As métricas do GNINA não são comparáveis entre modelos nem entre versões do motor.

## 11. Referências

- [GNINA](https://github.com/gnina/gnina): código-fonte, flags e rótulos de saída usados pela plataforma.
- [AutoDock Vina](https://vina.scripps.edu/): motor empírico obrigatório.
- [DOCK6](https://dock.compbio.ucsf.edu/): Grid Score, AMBER Score e footprints.
- [Modelo matemático do consenso](docking_consensus.md): normalização, agregação, pareamento e precedência de pose.
- [Instalação e configuração](installation.md): ambiente científico, Chimera, DOCK6 e verificação.
- `gnina_tools.py`, `gnina_engine.py`, `gnina_config.py`, `gnina_docking_config.py`, `wrappers/gnina.py` e `wrappers/gnina_docking.py`: fonte da verdade para descoberta, flags, contratos e colunas publicadas.
