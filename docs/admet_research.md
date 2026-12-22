# ADMET orientado à hipótese de pesquisa

[Documentação](README.md) · Português · [English](en/admet_research.md)

Revisão e implementação: 10/10/2026. O objetivo é permitir exploração reproduzível de compostos, sem transformar um conjunto de regras físico-químicas em uma afirmação de segurança ou eficácia.

## O que foi encontrado na implementação anterior

O módulo calculava seis descritores RDKit, classificava BBB/HIA por elipses locais e penalidades e estimava P-gp por uma contagem de características. PAINS e pequenos conjuntos SMARTS próprios causavam exclusão automática, descrita como toxicidade. Não havia modelo de metabolismo, excreção ou toxicidade experimental, nem escolha de hipótese ou relatório dos critérios que rejeitavam cada molécula.

A nova implementação separa descritores calculados, estimativas QSPR, regras de seleção, alertas estruturais e modelos treinados opcionais. Resultados antigos não são recalculados automaticamente. Configurações antigas, sem perfil, continuam no modo `legacy`; novos blocos começam em exploração ampla, com saída descritiva.

## Fundamentos e escolhas metodológicas

| Método | Papel na exploração | Implementação e interpretação |
|---|---|---|
| Wildman–Crippen e TPSA | Lipofilicidade e polaridade | RDKit calcula WLOGP/TPSA a partir da estrutura submetida. WLOGP não é logD em um pH específico. |
| Lipinski | Triagem de pequenas moléculas com hipótese oral | Contagem de MW > 500, WLOGP > 5, HBD > 5 e HBA > 10. Não é uma regra universal para outras vias, produtos naturais ou macrociclos. |
| Veber | Flexibilidade e polaridade em seleção oral | Violações de RB > 10 e TPSA > 140 Å². A evidência original envolve biodisponibilidade em ratos; não equivale a absorção humana medida. [Veber et al., 2002](https://pubmed.ncbi.nlm.nih.gov/12036371/). |
| Regra de três | Bibliotecas para descoberta por fragmentos | MW ≤ 300, WLOGP ≤ 3, HBD/HBA ≤ 3, com extensões RB ≤ 3 e TPSA ≤ 60. A extensão é identificada no nome da regra e pode ser substituída por intervalos próprios. [Congreve et al., 2003](https://pubmed.ncbi.nlm.nih.gov/14554012/). |
| QED | Caracterização contínua de semelhança com espaço de fármacos | Valor de 0 a 1, sem corte obrigatório. O QED RDKit pode diferir da implementação da publicação. Não mede potência, exposição ou toxicidade. [Bickerton et al., 2012](https://www.nature.com/articles/nchem.1243), [documentação RDKit](https://www.rdkit.org/docs/source/rdkit.Chem.QED.html). |
| ESOL adaptado ao RDKit | Estimativa de solubilidade aquosa | `ESOL_logS`, em log10 mol/L, usa o refit RDKit documentado por Pat Walters, com MW, MolLogP, RB e proporção aromática. Não é a equação original com CLOGP nem o ESOL SwissADME. A forma cristalina, pH e formulação não são modelados. [Implementação e referência de Delaney](https://github.com/PatWalters/solubility). |
| Potts–Guy adaptado | Hipóteses cutâneas e comparação de permeação | `logKp = −6.3 + 0.71 × WLOGP − 0.0061 × MW`, em log10 cm/s. A substituição do logP pelo RDKit é explícita. Veículo, estado da pele e ionização não são modelados. [Potts & Guy, 1992](https://pubmed.ncbi.nlm.nih.gov/1608900/). |
| PAINS/BRENK/NIH | Revisão de interferência, reatividade e motivos estruturais | Os nomes dos padrões encontrados ficam no CSV. O padrão é anotar; rejeitar exige escolha do pesquisador. Um match não comprova toxicidade. [RDKit: catálogos e referências](https://www.rdkit.org/docs/GettingStartedInPython.html#filtering-unwanted-substructures). |

Também são registrados átomos pesados, anéis, anéis aromáticos, fração de carbonos sp³, carga formal, fragmentos desconectados e avisos sobre a estrutura submetida. A interpretação de sais, misturas e espécies ionizadas deve considerar que esses descritores não representam automaticamente a espécie predominante no ensaio.

### BBB, HIA e o EGG

O BOILED-Egg publicado organiza a permeação passiva intestinal e cerebral no espaço WLOGP–TPSA. Ele não estabelece exposição livre no cérebro, transporte ativo ou biodisponibilidade oral completa. [Daina & Zoete, 2016](https://pubmed.ncbi.nlm.nih.gov/27218427/).

O EGG do BioMolExplorer conserva a geometria histórica local: HIA usa centro (75, 2), raios (75, 3); BBB usa centro (42, 2.3), raios (47, 2.2), e o classificador BBB inclui penalidades adicionais. Portanto, um ponto dentro da gema ainda pode ser BBB− pelo classificador. A legenda descreve regiões e classes separadamente. Essas fórmulas não foram validadas aqui como uma reprodução do modelo publicado.

No SwissADME original, a cor dos pontos informa a predição de substrato de P-gp; em nossa ferramenta, laranja/círculo e azul/quadrado informam BBB+/BBB−. A distinção aparece na interface. Não se atribui P-gp por descritores nas análises novas; `PGP=not_evaluated`. O perfil legado conserva a antiga heurística e identifica seu método. [SwissADME, Daina et al., 2017](https://www.nature.com/articles/srep42717).

Um ponto do EGG é uma linha com TPSA e WLOGP finitos: linhas sem esses valores não são plotadas. Por isso o número de pontos não é o denominador do relatório, e o **Resumo da análise** conta as linhas do CSV `_evaluated` do lote, separando linhas, pontos, selecionados, rejeitados e registros sem informação de seleção. Uma classe ausente é relatada como não avaliada, nunca como a classe negativa, e as partições BBB± e HIA± permanecem independentes.

Quando um arquivo importado não traz as colunas `BBB`/`HIA`, a plataforma calcula essas classes com a heurística local no momento da exibição e registra o método com o sufixo `(computed for display)`. Esse registro distingue a classe calculada na exibição da classe gravada pelo worker, de modo que o resumo e as exportações não a apresentem como dado do arquivo de origem.

A ficha de cada composto declara, por valor, unidade, método, origem e disponibilidade, e separa quatro naturezas de evidência: descritor calculado, heurística deste projeto, modelo treinado e evidência experimental — esta última apenas para registrar que a plataforma não produz nenhuma. Os avisos `ADMET_warnings` (sal ou mistura, estrutura carregada, estrutura grande ou polar) acompanham as heurísticas de barreira que eles limitam. Um campo ausente é `não fornecido`; nunca zero e nunca a classe negativa.

Os endpoints do backend treinado são apresentados com o nome, a categoria, a tarefa, a espécie e a unidade registradas em `endpoint_definitions`, e com o **valor bruto** da saída: nenhum limiar genérico de 0,5 é aplicado e nenhum semáforo é exibido. `Pgp_Broccatelli` mede **inibição** de P-gp, não condição de substrato, e `BBB_Martins` é um modelo treinado distinto da heurística BBB local desta ferramenta; ambos são rotulados como tal na interface. Junto deles ficam visíveis `domain_assessment=not_assessed` e `uncertainty=not_provided`: não há verificação de domínio de aplicação nem intervalo de predição. Nenhuma saída é apresentada como risco clínico, toxicidade confirmada ou exposição cerebral livre.

### O modelo publicado e a compatibilidade de descritores

O material suplementar do artigo fornece os parâmetros primários do modelo, e eles passaram a integrar o repositório em `biomolexplorer/boiled_egg.py`. Cada classe é uma elipse no plano TPSA–WLOGP: as Figuras S1 e S2 trazem centro, eixos e ângulo no referencial real; os Dados S1 e S2 trazem os focos e o eixo maior no referencial normalizado; o Método S5 define a pertinência pela soma das distâncias aos dois focos. Os dois conjuntos concordam entre si dentro de 0,006 unidade normalizada, que é o arredondamento das casas decimais impressas. A normalização de cada eixo não é publicada diretamente e foi recuperada ajustando um conjunto contra o outro.

A implementação reproduz **exatamente** as duas classificações publicadas sobre os conjuntos de treinamento do próprio artigo: HIA com 547/67/26/20 (MCC 0,7047; acurácia 0,9303) sobre 660 moléculas, e BBB com 151/82/22/5 (MCC 0,7853; acurácia 0,8962) sobre 260. As 920 moléculas das Tabelas S1 e S2, com SMILES, TPSA, WLOGP e classe do artigo, ficam em `resources/boiled_egg/reference.json` como dado de referência — não são resultado desta plataforma nem evidência experimental.

A reprodução exata, porém, é frágil por natureza: três das 920 moléculas de treinamento ficam a menos de 0,004 unidade normalizada do traço. Qualquer troca de descritor desloca casos de fronteira, e por isso a compatibilidade foi **medida**, não suposta.

O Método S9 pede TPSA pela definição estrita, **incluindo enxofre e fósforo**, e WLOGP em vez de qualquer outro log P. A primeira exigência é atendida: `CalcTPSA(includeSandP=True)` do RDKit difere dos valores publicados por 0,03 Å² na mediana (HIA) e 0,00 Å² (BBB), enquanto o padrão, que exclui S e P, carrega viés de −6,0 e −7,1 Å². Substituir apenas a TPSA não altera nenhuma das contagens publicadas.

A segunda exigência **não** é atendida por nenhuma implementação disponível. O `MolLogP` de Crippen do RDKit, embora também Wildman–Crippen, difere do WLOGP do artigo em 0,81 unidade logarítmica na mediana (HIA) e 0,38 (BBB); apenas 127 das 920 moléculas concordam até 0,01. O logP embutido do OpenBabel — a mesma ferramenta usada pelos autores, mas não o mesmo código — fica ainda mais distante, com medianas de 0,97 e 0,47.

Uma submissão manual de 15 moléculas ao SwissADME, em 21/12/2026, separou as duas causas possíveis. Alimentada com os descritores que o próprio serviço devolve, esta implementação reproduz a classificação dele em **29 das 30** chamadas (15 moléculas × 2 barreiras); com os descritores desta plataforma, em 22. O contorno, portanto, responde pelo serviço quando recebe o descritor dele, e toda a distância entre os dois está no descritor. A mesma submissão mostrou que o serviço de hoje **não** reproduz inteiramente o artigo de 2016: em 13 comparações com gabarito publicado há 2 divergências (gabapentina e maropitanto no BBB), e nas duas esta implementação fica com o artigo. Quem comparar com o SwissADME precisa dizer com qual dos dois está comparando. Detalhes e dados em [`docs/validation/boiled_egg_swissadme_2026-12-21/`](validation/boiled_egg_swissadme_2026-12-21/).

A consequência, medida sobre os conjuntos do próprio artigo com os descritores que esta plataforma calcula, é desigual entre as duas classes. Em HIA o custo é pequeno: MCC de 0,7047 para 0,6943, com 14 das 660 moléculas (2,1%) mudando de lado. Em BBB o custo é grande: MCC de 0,7853 para 0,6683 e acurácia de 0,8962 para 0,8423, com 14 das 260 (5,4%) mudando de lado. Portanto o desempenho publicado **não** pode ser atribuído a um resultado calculado com os descritores desta plataforma, e qualquer uso do modelo precisa declarar a origem dos descritores junto do método.

### Escolher entre os dois modelos

A opção **Como classificar BBB e HIA** escolhe o modelo de barreira da análise. O padrão é `local`, a heurística histórica com elipse local e penalidades; `boiled_egg` usa os contornos publicados, sem nenhuma penalidade — reaproveitá-las produziria um terceiro modelo, não validado por ninguém.

Nenhum resultado existente muda. O padrão calcula exatamente os mesmos descritores e desenha a mesma figura, byte a byte, e isso é verificado por teste, não apenas afirmado. O modelo escolhido entra na chave de cache por molécula, de modo que os dois nunca compartilham uma entrada; e cada análise grava o modelo que a produziu, tanto em `Barrier_model` quanto nos campos `BBB_method` e `HIA_method` de cada linha. Uma visualização gravada antes desta versão não declara modelo algum e é lida como `local`, que é o que de fato a produziu.

No modo publicado, cada linha recebe também `TPSA_SandP` — a TPSA pela definição estrita do Método S9 — e as margens `BBB_margin` e `HIA_margin`, que dizem a que distância do traço o composto ficou. A margem importa porque a classificação de fronteira é decidida por valores pequenos: três das 920 moléculas de treinamento do artigo ficam a menos de 0,004.

O rótulo gravado nomeia os contornos **e** os descritores: `BOILED-Egg contours (Daina-Zoete 2016) + RDKit TPSA(S,P) + Crippen MolLogP v1`. Essa é uma escolha deliberada de honestidade — chamar o resultado de "BOILED-Egg de Daina–Zoete" atribuiria a ele um desempenho que, pela medição acima, não se alcança com os descritores desta plataforma. O gráfico e o relatório trazem a mesma ressalva, e nenhuma saída cita a acurácia publicada.

Mover o modelo de barreira para dentro do pipeline deslocou oito identidades de cache, todas com alias auditado em `processing_compatibility.json` (`audit_2026_12_16_issue_111_published_egg`). Seis delas — docking, preparo, consenso e dinâmica — se moveram apenas porque `admet_config.py` ganhou uma opção e está no fecho de importação dessas operações; nenhum arquivo dessas áreas foi tocado. O digest bruto de `caad/admet.py` não recebe alias, por desenho, mas as entradas por molécula já calculadas são adotadas sob a chave nova em vez de recalculadas.

## Bibliotecas avaliadas

| Recurso | Adequação ao BioMolExplorer | Decisão |
|---|---|---|
| RDKit | Cálculos determinísticos locais e catálogos interpretáveis, já disponível no ambiente científico | Base obrigatória desta ampliação; não é apresentado como preditor universal ADMET. |
| ADMET-AI | Inferência local com modelos Chemprop treinados em conjuntos TDC; disponível como API Python | Adaptador opcional para a linha 2.x, com extra fixado em 2.0.1. Sem chamadas a serviço remoto ou percentis DrugBank. [Repositório dos autores](https://github.com/swansonk14/admet_ai), [distribuição 2.0.1](https://pypi.org/project/admet-ai/2.0.1/). |
| Therapeutics Data Commons | Definições de endpoints, conjuntos de dados e avaliação para treinamento/comparação | Referência para significado dos endpoints; importar a biblioteca não cria, por si só, um modelo validado. [TDC](https://tdcommons.ai/single_pred_tasks/overview/). |
| DeepChem | Framework para treinamento e avaliação de modelos específicos | Adequado a uma futura hipótese com dados próprios; exige escolha de dados, splits, arquitetura e validação externa. Não substituído por um modelo genérico inventado. [Documentação oficial](https://deepchem.readthedocs.io/en/stable/index.html). |
| OpenADMET | Ferramentas para construir e usar modelos de propriedades com conjuntos experimentais | Alternativa para desenvolvimento e validação de modelos por projeto; exige integração e validação por endpoint. [Projeto](https://www.openadmet.org/), [exemplo de inferência](https://demos.openadmet.org/en/latest/demos/05_Ensemble_Model_Inference/05_Model_Ensemble_Inference.html). |
| SwissADME | Referência científica e ferramenta web | Usado para fundamentar interpretação, não como dependência de scraping ou promessa de equivalência numérica. |

ADMET-AI v2 e v1 foram treinados separadamente e podem produzir valores diferentes. O relatório registra a versão usada. Os endpoints, nomes, tipos de tarefa, espécies e unidades são lidos dos metadados que acompanham a instalação. Não se aplica corte 0.5 universal nem se substitui a classe BBB local por uma saída de rede neural.

### Cobertura que depende de modelos treinados

A API opcional acrescenta as saídas disponíveis naquela versão, prefixadas por `ML_`. Elas abrangem absorção/permeabilidade e solubilidade; distribuição, ligação a proteínas e volume de distribuição; metabolismo por CYP; meia-vida e clearance; e endpoints como hERG, AMES e DILI. A presença de uma saída não garante sua confiabilidade para a série química estudada. Os significados e escalas devem ser conferidos por endpoint. [TDC ADME](https://tdcommons.ai/single_pred_tasks/adme/), [TDC toxicidade](https://tdcommons.ai/single_pred_tasks/tox/).

Um exemplo crítico é `ML_Pgp_Broccatelli`: trata-se de **inibição de P-gp**, não de classificação de substrato. Não é usado para colorir o EGG ou inferir efluxo. `ML_BBB_Martins` também permanece distinto de `BBB`, calculado pela heurística local. Os limites personalizados podem selecionar qualquer saída `ML_` efetivamente retornada. Valor ausente não atende a um limite exigido.

O preditor pode ser instalado em um ambiente isolado da aplicação, sem substituir as dependências científicas existentes:

```bash
python scripts/setup_admet_ai.py
```

O instalador usa o Python que o invoca para preparar `.admet-env` com PyTorch CPU e ADMET-AI 2.0.1, verifica uma inferência e só então marca o ambiente como pronto. O worker descobre esse ambiente automaticamente. Para outra localização, configure `BIOMOL_ADMET_PYTHON` com o caminho do Python correspondente. Também é possível instalar o extra `admet-ml` diretamente em um worker dedicado. A configuração mostra a disponibilidade antes de executar. Use um Python compatível; o ambiente verificado utiliza Python 3.12. Consulte [instalação e diagnóstico do preditor](installation.md#preditor-admet-ai-opcional).

O adaptador processa SMILES únicos em lotes limitados, verifica identidade/ordem e valores finitos e reutiliza a predição para estruturas repetidas. Nesta implementação foi executada inferência real para etanol e ácido acético, retornando 41 endpoints via ambiente isolado. Essa verificação funcional não constitui validação científica dos modelos para uma biblioteca de pesquisa; domínio de aplicabilidade e incerteza continuam não avaliados.

## Como configurar uma hipótese

| Perfil | Ponto de partida | Cuidados na interpretação |
|---|---|---|
| Exploração ampla | Todos os compostos válidos, anotação de alertas | Não perder diversidade antes de conhecer a série. |
| Candidatos orais | HIA+, Lipinski com até uma violação, Veber sem violações | Absorção passiva não inclui metabolismo de primeira passagem. |
| Acesso ao SNC | BBB+ local | Investigar efluxo, pKa/logD, ligação e exposição cerebral livre. |
| Restrição periférica | BBB− local | Não demonstra ausência de exposição cerebral. |
| Fragmentos | Regra de três ampliada, sem violações | Ajustar para estratégia de ligação e crescimento de fragmentos. |
| Produtos naturais / além da regra de cinco | Sem corte oral obrigatório | Macrociclos, transporte ativo e outras vias podem exigir modelos próprios. |
| Personalizada | Combinação livre de critérios | Documentar racional e unidades de cada limite. |
| Legado | Exclusão histórica por padrões | Apenas compatibilidade; os padrões não constituem toxicidade validada. |

O perfil oferece valores iniciais. BBB e HIA aceitam não restringir, positivo ou negativo. Regras, tolerância de violações, catálogos e tratamento dos alertas são editáveis. Intervalos são inclusivos, e todos os critérios são combinados com **E**. Um mínimo ou máximo vazio não restringe aquele lado. Não há aprovação por média que oculte uma falha relevante.

`Anotar todos os compostos` envia todos os avaliados ao próximo bloco e apenas marca a hipótese. `Filtrar pela hipótese` filtra o CSV principal. Ambos preservam uma tabela `_evaluated.csv`, `ADMET_selected` e `ADMET_reasons`; análises novas também exportam `_selected.csv`, `_rejected.csv`, BBB± e HIA±. O relatório `_admet_report.json` registra configurações, versões, métodos, quantidades e limitações. Registros moleculares inválidos continuam tratados pelo relatório de qualidade molecular do pipeline.

Exemplo: uma hipótese periférica oral pode combinar BBB−, HIA+, regras orais e `ESOL_logS ≥ −4`. Esse último corte é uma escolha do pesquisador, não uma recomendação clínica. A exploração de produtos naturais pode manter todos os compostos, registrar QED e solubilidade e revisar alertas sem exclusão automática.

## Visualização e interpretação

Um EGG pode combinar até oito arquivos. Selecione uma análise e use **Incluir na visualização** ou **Ver somente esta**. **Origem dos dados** lista a procedência e permite remover cada arquivo, exceto o último. O preenchimento do ponto indica a classe BBB; o contorno indica o arquivo. O mesmo composto com TPSA, WLOGP, BBB e HIA iguais em vários arquivos aparece uma vez, com contorno escuro e todas as origens. Registros que discordam em qualquer desses campos ficam separados. Os downloads do gráfico e dos compostos cobrem todos os arquivos incluídos.

O EGG interativo mede seu próprio painel e redesenha eixos, regiões e pontos na largura disponível. O painel usa altura de 560 px; detalhes e downloads passam para baixo em larguras menores. O ajuste não altera os descritores, não desloca pontos por jitter e inclui outliers com margem nos limites. Hover identifica código, TPSA, WLOGP e classificações; clique permite consultar estrutura e propriedades. Pontos coincidentes continuam disponíveis pelo seletor já existente.

Laranja/azul com círculo/quadrado reduz dependência da percepção de cor. Grade discreta, eixos com unidades, legenda explícita e contraste moderado favorecem leitura. O PNG usa a mesma geometria e codificação. Esta aplicação dos princípios visuais é uma decisão de interface, apoiada na discussão de acessibilidade e transparência das figuras científicas, sem reivindicar avaliação de usabilidade experimental. [Crameri et al., 2020](https://www.nature.com/articles/s41467-020-19160-7), [Nature Methods, Points of View, 2026](https://www.nature.com/articles/s41592-026-03143-5).

[Veja um EGG exportado](../imgs/examples/admet-egg.png) e suas [estruturas de entrada e propriedades calculadas](../imgs/examples/admet-example.json). O exemplo ilustra a triagem local; não é uma predição SwissADME validada.

## Limites atuais e evolução científica necessária

Nenhuma regra, alerta ou saída neural constitui medição experimental. Não há ainda avaliação validada de domínio de aplicabilidade por composto, intervalos de predição, pKa/logD, permeação de espécies dependentes de pH, agregação coloidal experimental, exposição livre cerebral ou integração de dados específicos do ensaio. O relatório marca domínio/incerteza como não avaliados, em vez de gerar uma confiança fictícia.

Para uma hipótese específica, o próximo avanço científico é reunir dados relevantes à espécie, tecido, via e ensaio; definir splits que evitem vazamento de séries; comparar modelos e baselines; avaliar calibração, extrapolação e desempenho externo; e confirmar os compostos selecionados em ensaios apropriados. Os perfis implementados facilitam essa exploração, mas não substituem essa validação.

## Organização da configuração e gestão dos resultados

Os campos são agrupados por objetivo/saída e critérios de seleção, em duas colunas quando há largura suficiente e uma coluna em telas estreitas. Alertas e intervalos ficam em seções recolhíveis; as explicações extensas ficam na ajuda contextual. A organização aplica proximidade entre campos relacionados, espaçamento consistente e divulgação progressiva, conforme [agrupamento e espaço em formulários](https://www.nngroup.com/articles/form-design-white-space/) e [divulgação progressiva](https://www.nngroup.com/articles/progressive-disclosure/).

A execução respeita seletores de arquivos explícitos e nomes de arquivos salvos nos blocos; solicita curadoria quando alguma entrada conectada ainda usa seleção automática. Cada etapa dispõe de “Remover todos os resultados”, com confirmação. A remoção inclui os arquivos auxiliares e invalida referências reaproveitadas; preserva registro e log e permite restauração pelo histórico. Execuções ativas bloqueiam a remoção.

As exportações do esquema 4 identificam cada saída no relatório: BBB± e HIA± particionam independentemente todos os compostos avaliados; `rules-<regra>.csv` aplica somente as regras escolhidas; `alerts.csv` contém colunas booleanas por catálogo. A tabela principal conserva a seleção global da hipótese. Seleções antigas qualificadas por lote são migradas apenas quando produtor e papel da saída correspondem sem ambiguidade.
