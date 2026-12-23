# Documentação / Documentation

Referência científica integrada: [Português](scientific_documentation.md) · [English](en/scientific_documentation.md). Ela registra equações, parâmetros, módulos de origem, referências e ausências explícitas; o portal separa essa trilha dos guias técnicos.

Relatório desta composição: [auditoria integrada de 15/11/2026](documentation_audit_2026-11-15.md). Revisão de 13/12/2026: [auditoria de paridade e rede](documentation_audit_2026-12-13.md). Revisão anterior: [auditoria de funcionalidades e documentação de 26/11/2026](documentation_audit_2026-11-26.md), que acrescentou o guia de [validação de poses](pose_validation.md) e corrigiu as divergências de contagem, matriz, visualizador e execução.

[Apresentação da plataforma](../index.html) · [Portal no navegador / Browser portal](index.html)

## Português

| Guia | Conteúdo | Ler no navegador |
| --- | --- | --- |
| [Instalação e configuração](installation.md) | Download do GitHub, Chimera 1.17, DOCK6 6.11 e verificações antes de iniciar | [HTML](pt/installation.html) |
| [Manual do usuário](user_manual.md) | Passo a passo completo: idioma, projeto, arquivos, operações, resultados e migração | [HTML](pt/user_manual.html) |
| [Workspace Flet](frontend.md) | Instalação da interface, contas, compartilhamento, projetos, pipelines e arquivos próprios | [HTML](pt/frontend.html) |
| [Uso do backend](backend_usage.md) | Ambiente científico, CLI, serviços de tarefas, parâmetros e operações | [HTML](pt/backend_usage.html) |
| [Arquitetura e revisão técnica](architecture.md) | Organização do código, contratos, correções, execução, verificações e limites | [HTML](pt/architecture.html) |
| [Declarar um bloco novo](block_contracts.md) | Portas, tipos de artefato, contrato de conteúdo, assinatura de cache e identidade do processamento | [HTML](pt/block_contracts.html) |
| [Decisões de arquitetura (ADRs)](architecture_decisions.md) | Processo, modelo e índice das decisões sobre artefatos, catálogo, cache e procedência | [HTML](pt/architecture_decisions.html) |
| [Projetos e versões](projects.md) | Pastas, migração, colaboração, histórico, rollback e múltiplas entradas | [HTML](pt/projects.html) |
| [Reaproveitar, recalcular, limpar e migrar](reuse_and_cleanup.md) | O que a próxima execução reaproveita, como pedir cálculo novo e o que pode ser apagado | [HTML](pt/reuse_and_cleanup.html) |
| [Configuração do redocking](redocking_configuration.md) | Pares, cadeia, cofatores, preparação, RMSD, downloads e visualização 3D | [HTML](pt/redocking_configuration.html) |
| [Motores de docking: instalação e modos](docking_engines.md) | Vina, DOCK6 e GNINA, instalação e configuração do GNINA, CPU e GPU, escore contra docking completo e tipos de evidência | [HTML](pt/docking_engines.html) |
| [Recuperação flexível da informação](retrieval.md) | Critérios PDB, modos ChEMBL, filtros e rastreabilidade | [HTML](pt/retrieval.html) |
| [Visualizador molecular e interações 3D](molecular_viewer.md) | Poses Vina, DOCK6 e GNINA, receptor e referência, estilos, superfície do sítio, hidrogênios, cores e identificação pelo mouse | [HTML](pt/molecular_viewer.html) |
| [Validação de poses](pose_validation.md) | Critérios físicos e geométricos, tolerâncias, relatório, tabela de resultados e limites | [HTML](pt/pose_validation.html) |
| [Exploração da rede de similaridade](graph_explorer.md) | Busca exata e aproximada, perfis de componentes, sensibilidade e Gephi | [HTML](pt/graph_explorer.html) |
| [ADMET por hipótese de pesquisa](admet_research.md) | Perfis, descritores, alertas, preditor opcional, EGG e limites científicos | [HTML](pt/admet_research.html) |
| [Logs e diagnóstico](logging.md) | Contexto, causas, códigos de erro, resumos e filtros | [HTML](pt/logging.html) |
| [Validação do pipeline](pipeline_validation.md) | Matriz de conexões, regressões e limites da verificação | [HTML](pt/pipeline_validation.html) |

[Preparação molecular com Chimera](chimera_migration.md) · [HTML](pt/chimera_migration.html): operações ativas, configurações, formatos e diagnóstico.

[Porte nativo DMS e validação](dms_migration.md) · [HTML](pt/dms_migration.html): superfície SES em Python, contrato sphgen e referências do algoritmo C.

[Preparação molecular e backends](molecular_preparation.md) · [HTML](pt/molecular_preparation.html): preparação ativa com Chimera, opções de receptor/ligante, formatos nativos e reúso verificado.

## English

| Guide | Contents | Read in your browser |
| --- | --- | --- |
| [Installation and configuration](en/installation.md) | GitHub download, Chimera 1.17, DOCK6 6.11 and checks before starting | [HTML](en/installation.html) |
| [User manual](en/user_manual.md) | Complete walkthrough: language, projects, files, operations, results and migration | [HTML](en/user_manual.html) |
| [Flet workspace](en/frontend.md) | UI installation, accounts, sharing, projects, pipelines and user-supplied files | [HTML](en/frontend.html) |
| [Backend usage](en/backend_usage.md) | Scientific environment, CLI, job services, parameters and operations | [HTML](en/backend_usage.html) |
| [Architecture and technical review](en/architecture.md) | Code organization, contracts, fixes, execution, verification and limitations | [HTML](en/architecture.html) |
| [Declaring a new block](en/block_contracts.md) | Ports, artifact types, content contract, cache signature and processing identity | [HTML](en/block_contracts.html) |
| [Architecture decisions (ADRs)](en/architecture_decisions.md) | Process, template and index of the decisions on artifacts, catalog, caching and provenance | [HTML](en/architecture_decisions.html) |
| [Projects and versions](en/projects.md) | Folders, migration, collaboration, history, rollback and multiple inputs | [HTML](en/projects.html) |
| [Reuse, recompute, clean up and migrate](en/reuse_and_cleanup.md) | What the next run reuses, how to ask for a fresh calculation and what can be deleted safely | [HTML](en/reuse_and_cleanup.html) |
| [Redocking configuration](en/redocking_configuration.md) | Pairs, chain, cofactors, preparation, RMSD, downloads and 3D viewing | [HTML](en/redocking_configuration.html) |
| [Docking engines: installation and modes](en/docking_engines.md) | Vina, DOCK6 and GNINA, installing and configuring GNINA, CPU and GPU, scoring versus full docking and kinds of evidence | [HTML](en/docking_engines.html) |
| [Flexible information retrieval](en/retrieval.md) | PDB criteria, ChEMBL modes, filters and traceability | [HTML](en/retrieval.html) |
| [Molecular viewer and 3D interactions](en/molecular_viewer.md) | Vina, DOCK6 and GNINA poses, receptor and reference, styles, binding-site surface, hydrogens, colors and hover identification | [HTML](en/molecular_viewer.html) |
| [Pose validation](en/pose_validation.md) | Physical and geometric criteria, tolerances, report, results table and limits | [HTML](en/pose_validation.html) |
| [Similarity network explorer](en/graph_explorer.md) | Exact and approximate search, component profiles, threshold sensitivity and Gephi exports | [HTML](en/graph_explorer.html) |
| [Hypothesis-driven ADMET](en/admet_research.md) | Profiles, descriptors, alerts, optional predictor, EGG and scientific limits | [HTML](en/admet_research.html) |
| [Logs and diagnostics](en/logging.md) | Context, causes, error codes, summaries and filters | [HTML](en/logging.html) |
| [Pipeline validation](en/pipeline_validation.md) | Connection matrix, regressions and verification limits | [HTML](en/pipeline_validation.html) |

[Molecular preparation with Chimera](en/chimera_migration.md) · [HTML](en/chimera_migration.html): active operations, settings, formats and diagnostics.

[Native DMS port and validation](en/dms_migration.md) · [HTML](en/dms_migration.html): native Python SES surfaces, sphgen contract and C reference comparisons.

[Molecular preparation and backends](en/molecular_preparation.md) · [HTML](en/molecular_preparation.html): active Chimera preparation, shared receptor/ligand settings, native formats and verified reuse.

## Manutenção / Maintenance

O site e as páginas HTML usam `imgs/new_BioMolLogo.png` para a marca completa e `imgs/new_logo.png` para o símbolo/favicon, dimensionados por CSS. Os arquivos originais são preservados; cabeçalhos escuros harmonizam com o fundo embutido nas imagens.

The website and HTML guides use `imgs/new_BioMolLogo.png` for the wordmark and `imgs/new_logo.png` for the symbol/favicon, sized with CSS. Original assets are preserved; dark headers match their embedded background.

Os documentos Markdown são a fonte. Após editar uma versão, atualize sua tradução
e gere novamente as páginas HTML na raiz do projeto:

The Markdown documents are the source. After editing a guide, update its
translation and regenerate the HTML pages from the project root:

```bash
python scripts/build_docs.py
python scripts/validate_docs.py
```

O gerador usa apenas a biblioteca padrão Python. As páginas geradas são estáticas,
não dependem de serviços externos e podem ser abertas diretamente pelo navegador
ou publicadas junto com `index.html`.

The generator uses only the Python standard library. Generated pages are static,
require no external services and can be opened directly in your browser or
published alongside `index.html`.

## Revisão documental de 31/10/2026 / Documentation review

[Relatório e limites](validation/documentation_review_2026-10-31/README.md) · [Convenção de nomes](artifact_naming.md) · [Fluxograma atual PNG](../imgs/BioMolExplorer.png).

O site institucional usa somente CSS/JavaScript locais em `docs/assets/site.*`, sem acessar APIs da aplicação. Relatórios de validação antigos são evidências datadas, não instruções de instalação ou promessas sobre a versão atual. O original `index (Cópia).html`, já presente como arquivo não versionado antes da auditoria, não integra a publicação nem foi modificado.

The institutional site uses only local CSS/JavaScript in `docs/assets/site.*` and does not call application APIs. Historical validation reports are dated evidence, not current installation instructions or capability claims.

## Manter o novo portal / Maintaining the new portal

O layout do portal é mantido em `docs/assets/portal.template.html`; categorias, palavras-chave e ícones ficam em `portal-catalog.json`, e os textos da interface em `portal-translations.json`. O registro `GUIDES` e os títulos/resumos bilíngues de `scripts/build_docs.py` fornecem os guias efetivamente publicados. Não edite os portais gerados para mudanças permanentes.

The portal layout lives in `docs/assets/portal.template.html`; `portal-catalog.json` provides categories, keywords and icons, and `portal-translations.json` provides interface translations. The builder's `GUIDES` registry and bilingual titles/summaries supply the published guides. Edit these sources rather than generated portals for permanent changes.

`docs/index.html` abre em inglês; `docs/pt/index.html` abre em português. O seletor PT/EN atualiza os destinos de cartões, acessos rápidos e percursos. `?lang=pt` ou `?lang=en` permite compartilhar a escolha no endereço. Os atalhos para o manual completo abrem os guias, em vez de retornar à própria página. Busca e filtros são locais ao catálogo; os links continuam acessíveis sem JavaScript.

`docs/index.html` defaults to English; `docs/pt/index.html` defaults to Portuguese. PT/EN changes guide, quick-access and learning-path destinations. Share the selected language using `?lang=pt` or `?lang=en`. Full-manual shortcuts open the guides rather than looping back to the portal. Search/filter controls operate locally; guide links remain accessible without JavaScript.

```bash
python scripts/build_docs.py
python scripts/validate_docs.py
```

A geração preserva o novo layout nos dois idiomas e não exige mais correção manual dos resumos após a geração. A validação inclui destinos PT/EN usados dinamicamente e ignora o template, que é fonte e não uma página publicada.

Generation retains the new design in both languages and requires no manual summary patch afterwards. Validation includes dynamic PT/EN destinations and excludes the source template from published-page checks.

## Auditoria de 13/11/2026 / 2026-11-13 audit

| Português | English |
| --- | --- |
| [Referência derivada do código](current_reference.md) | [Source-derived reference](en/current_reference.md) |
| [Consenso por composto](docking_consensus.md) | [Compound-level consensus](en/docking_consensus.md) |
| [Suporte estrutural AMBER](amber_score_structural_support.md) | [AMBER structural support](en/amber_score_structural_support.md) |

[Relatório da auditoria documental e lista de arquivos alterados](documentation_audit_2026-11-13.md). Os guias adicionais são acessíveis por estes links e pelos manuais; o registro executável do gerador não foi alterado. Relatórios em [validation](validation/README.md) são evidências datadas, não instruções atuais de instalação.

[Documentation audit and per-file change list](documentation_audit_2026-11-13.md). Additional references are linked here and from the manuals; the executable builder registry was not changed. [Validation reports](validation/README.md) are dated evidence rather than current installation instructions.

## Acesso direto ao modelo de consenso / Direct consensus model access

O [portal principal `index_doc.html`](../index_doc.html) agora reúne 24 cartões pesquisáveis, com os guias novos e destaque para o [modelo matemático do consenso](pt/docking_consensus.html). O guia explica ranks, transformação exponencial, média geométrica, cobertura ausente, média entre motores, exemplos completos e limites de interpretação. Também estão no catálogo a referência do código atual, o suporte estrutural AMBER e o relatório da auditoria anterior.

The [main `index_doc.html` portal](../index_doc.html) now offers 24 searchable cards, including the new references and a prominent link to the [mathematical consensus guide](en/docking_consensus.html). Its examples explain ranks, exponential relevance, geometric target aggregation, missing coverage, engine averaging and interpretation limits. Code reference, AMBER structural support and the previous audit report are also in the catalog.
