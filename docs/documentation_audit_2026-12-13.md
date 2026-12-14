# Auditoria da documentação — 13/12/2026

## Resultado

A documentação ativa foi sincronizada com os contratos de rede de similaridade, perfis de componentes, composição ADMET e preparação molecular. O guia da rede foi completado, traduzido e publicado no portal. As páginas inglesas atrasadas foram completadas. Alterações documentais que já estavam no working tree antes desta revisão foram preservadas. Nenhum código científico foi alterado e nenhum commit foi criado.

## Método do inventário

| Fonte consultada | Contrato conferido |
| --- | --- |
| `src/kernel/descriptors.py`, `src/biomolexplorer/catalog.py`, `src/biomolexplorer/ui/graph_explorer.py` | Busca exata e MinHash LSH somente para Tanimoto; indicação do método e relatório JSON |
| `src/biomolexplorer/component_profiles.py`, `src/biomolexplorer/ui/component_table.py`, `src/biomolexplorer/network_thresholds.py` | Perfil químico, MCS, topologia, exportação e sensibilidade inclusiva ao limiar |
| `src/biomolexplorer/admet_composition.py`, `src/biomolexplorer/ui/dataset_origin.py`, `src/biomolexplorer/ui/stage_results.py` | Composição EGG, procedência, sobreposição e downloads |
| `src/biomolexplorer/chimera_preparation.py`, `src/caad/docking.py` | Dock Prep e fluxo ativo de tipagem/cargas |
| `scripts/build_docs.py`, `scripts/validate_docs.py`, `docs/assets/portal-catalog.json` | Registro de guias, páginas geradas, links e âncoras |

A revisão também comparou os títulos e a quantidade de palavras de cada par `docs/*.md` e `docs/en/*.md`. Os relatórios datados anteriores permaneceram intactos.

## Funcionalidade não documentada

`docs/graph_explorer.md` não cobria a busca aproximada, a aba **Componentes**, os perfis químicos e a sensibilidade ao limiar. Agora explica o padrão exato, o risco de arestas omitidas por MinHash LSH, as ações da tabela, o suporte do scaffold, empates, topologia, MCS, cache e exportações. `docs/en/graph_explorer.md` é a versão inglesa completa, publicada nos índices e no portal. Os manuais apontam para o guia de seu idioma.

Os manuais e o guia ADMET agora explicam a composição de até oito arquivos EGG, a lista de origem, o contorno, a fusão ou separação de registros e o alcance dos downloads. A versão inglesa da referência científica e os guias ingleses de AMBER Score, consenso e preparação foram completados. A seção inglesa de diagnóstico de Redocking foi traduzida para o português.

## Divergências corrigidas

| Divergência | Correção |
| --- | --- |
| O guia português de preparação dizia que Chimera Dock Prep reconstruía cadeias laterais incompletas | O helper atual define `incompleteSideChains=False`; o texto português foi corrigido. Completar átomos por templates AMBER é outra etapa, descrita no guia de suporte estrutural. |
| Os guias de preparação diziam que uma falha de cargas repetia automaticamente o preparo | `Docking.prepare_on_chimera` não repete o preparo após falha de cargas. A única nova tentativa automática troca `addh` por `addh hbond false` para contornar um erro conhecido do Chimera e registra a recuperação em `.preparation.json`. Corrigido nos dois idiomas. |
| O guia inglês de documentação científica remetia ao português para equações e referências | A versão inglesa agora contém a referência completa, incluindo critérios físicos, tabelas, bibliografia e rastreabilidade. |
| O guia da rede só existia em português e não estava no portal | Guia traduzido e registrado no gerador, catálogo, índices e README principal. |
| O guia português de redocking omitia a seção de diagnóstico presente no inglês | Seção acrescentada na mesma posição. |
| Manuais e guia do workspace afirmavam que recuperação de senha não existia | Alteração preexistente no working tree: fluxo **Esqueceu a senha?**, SMTP, opções de inicialização e variáveis `BIOMOL_SMTP_*` documentados em `user_manual`, `installation` e `frontend`, nos dois idiomas. |
| Guia de reúso atribuía à CLI controles de forçar/ignorar cache de bloco que ela não aceita | Alteração preexistente: serviço Python distinguido da CLI; `execution_preview`, `resume_plan`, `continue_interrupted`, barreira de escrita, 14 comandos de manutenção, vacuum, locations, reparo, rebuild, auditoria de raízes e cinco diagnósticos descritos. Exemplo `plan` corrigido com `--yes`. |
| README principal continha caminho pessoal absoluto e faltavam links | Alteração preexistente: caminho usa `$CONDA_PREFIX`; links foram acrescentados. |
| Ajuda textual de `catalog_maintenance.py` não mencionava `--yes` em `compact-history` | Alteração preexistente apenas na docstring e mensagem de erro. |

## Descrições obsoletas

O termo histórico `centroids` foi explicitado: a pasta guarda MCS do MCC, não centroides químicos. MCS não é o scaffold frequente do perfil. Resultados de rede anteriores não são reescritos retroativamente. Nenhum relatório datado anterior foi editado.

## Arquivos alterados

| Grupo | Arquivos |
| --- | --- |
| Rede, portal e índices | `docs/graph_explorer.md`, `docs/en/graph_explorer.md`, `scripts/build_docs.py`, `docs/assets/portal-catalog.json`, `docs/README.md`, `README.md` |
| Paridade científica | `docs/en/scientific_documentation.md`, `docs/en/amber_score_structural_support.md`, `docs/en/docking_consensus.md`, `docs/en/molecular_preparation.md`, `docs/redocking_configuration.md`, `docs/molecular_preparation.md` |
| ADMET | `docs/user_manual.md`, `docs/en/user_manual.md`, `docs/admet_research.md`, `docs/en/admet_research.md` |
| Alterações documentais preexistentes preservadas | `docs/frontend.md`, `docs/en/frontend.md`, `docs/installation.md`, `docs/en/installation.md`, `docs/reuse_and_cleanup.md`, `docs/en/reuse_and_cleanup.md`, `scripts/catalog_maintenance.py` |
| Páginas geradas | `docs/pt/*.html`, `docs/en/*.html`, `docs/index.html`, `docs/pt/index.html`, `index_doc.html` |
| Auditoria | `docs/documentation_audit_2026-12-13.md` |

## Verificações e limites

- `python scripts/build_docs.py`: 46 páginas de guia e três entradas de portal geradas.
- `python scripts/validate_docs.py`: validação de arquivos, IDs, âncoras e cobertura das operações executada sem erros.
- Os pares Markdown PT/EN foram conferidos por contagem de títulos e razão de palavras; todos alcançaram títulos iguais e razão entre 0,8 e 1,0.
- Esta verificação cobre consistência documental estática. Não é uma validação prospectiva das heurísticas, execução de motores científicos ou aceitação visual interativa.
