# O segundo passo da ADR-010, e o que medir antes de remover uma raiz — 07/12/2026

A [#40](https://github.com/mpiress/BioMolExplorer/issues/40) pede um inventário
medido das raízes de cache e **uma remoção em dois passos**. O
[inventário de 05/12](../cache_roots_inventory_2026-12-05/README.md) mediu as
raízes e concluiu que a redundância era estrutural; as três correções que ele
listou foram implementadas (a última, o empréstimo de inode na publicação, em
[07/12](../checkpoint_inode_2026-12-07/README.md)). Faltava o critério nº 3, e
ao medi-lo no workspace de referência o pedido se revelou outro do que parecia.

## A medida que decide a ordem

O projeto vivo do workspace de referência tem **220 GiB** (501.082 arquivos,
234.393.732.149 B somados por inode). As raízes de cache que existem nele somam
**41 MB — 0,019%**:

| Parte do projeto | Em disco (`du`, GiB) |
| --- | ---: |
| `.history/snapshots` | **198** |
| `.history/run-stages` | 9,1 |
| `runs` | 8,3 |
| `.history/blobs` | 2,8 |
| `.input-cache` | 2,1 |
| `.biomolexplorer/cache/result-index` | 0,02 (21 MB) |
| `.input-cache/.calculation-cache` | 0,02 (20 MB, 37 arquivos) |
| `.curation` | 0,002 (1,6 MB) |
| `.exports` | — (4 KB) |

Todas as outras raízes declaradas no inventário — `preparation/receptors`,
`store`, `ligand-preparation`, `calculations`, `molecular`, `pubchem`, o store
do projeto — **não existem** nesse projeto. Remover uma raiz de cache
recomputaria trabalho científico válido para devolver um décimo de milésimo do
projeto, enquanto o passivo real está no histórico, que já tem comando próprio
desde a [#41](../history_compact_default_2026-12-06/README.md).

Então o critério nº 3 não é "escolha uma raiz e remova". É **poder aplicar o que
a simulação lista**, e era aí que estava a lacuna.

## A lacuna, nomeada

`lifecycle.apply` não era chamada por **nenhum** caminho de `src/`. Fora da
aplicação havia `scripts/catalog_maintenance.py plan`, que só imprime, e
`compact-history`, que aplica uma classe e não apaga nada. O docstring do
próprio script dizia que apagar "vai pela aplicação, como dono" — e a aplicação
nunca teve esse caminho. A ADR-010 descrevia dois passos desde o início; o
segundo existia como mecanismo testado e **sem porta de entrada**.

`clean` é essa porta:

```bash
python scripts/catalog_maintenance.py plan  --project <id> --all-classes --yes
python scripts/catalog_maintenance.py clean --project <id> --all-classes --yes --digest <digest>
```

Nada novo no mecanismo, que já era o da ADR-010 e já tinha testes de
propriedade: a aplicação refaz a simulação, recusa se o digest não confere mais,
recusa enquanto houver execução ativa, move pelo diário de transações (ADR-008),
grava a linha em `lifecycle_actions` e a auditoria em `.history/cleanup/` com
cada caminho e cada tamanho. A seleção de classes faz parte da listagem que o
digest cobre, então pedir a aplicação com outra seleção é recusado pelo digest —
não é preciso conferir a seleção duas vezes.

O que **não** foi feito, e por quê: ligar a remoção à interface. Um comando pode
exigir o digest de uma simulação revisada; um botão não. Fica registrado como
decisão de produto, não como pendência técnica.

## A raiz que a simulação já removia

`cache/result-index` é derivada: índices de tabelas refeitos sob demanda. A
classe `derived_views` sempre a listou, e com `clean` ela passa a ser removível
de fato, pasta e tudo — é a única raiz de cache que a medição recomenda remover,
porque é a única cujo conteúdo não é trabalho científico. `.calculation-cache`
continua protegida pelo guarda de checkpoints, como a ADR-010 manda.

O teste `test_the_script_applies_the_cleanup_it_showed_and_nothing_else` cobre
as duas pontas: `clean` sem `--yes`, sem `--digest`, com digest errado e com
outra seleção de classes são quatro recusas que não removem nada; a aplicação
confirmada remove exatamente o que foi listado, apaga a pasta `result-index`,
deixa intactos o upload, o resultado publicado, a visão de entrada referenciada
e os três checkpoints de cálculo, grava a auditoria com o digest do plano, e
repetir o mesmo digest é recusado porque o projeto mudou.

## A simulação no workspace real, e a prova de que ela só lê

Medida sobre uma cópia **apenas do banco** (API de backup do SQLite a partir de
uma conexão `mode=ro`), com `WorkspaceStore` construído na cópia e as pastas
lidas onde estão — que é o que a simulação faz por contrato. A prova não é
suposta: um censo de tamanho e mtime de cada arquivo é tirado antes e depois de
cada classe e comparado por digest, então um único byte escrito nas pastas do
dono reprovaria a medição. Antes de abrir a cópia, a medição confere que não há
recuperação pendente (`pending_deletions`, `result_file_transactions` e diários
em `.history/.result-transactions`), porque abrir um workspace conclui uma
exclusão estacionada e recupera uma transação interrompida, e as duas agiriam
nas pastas reais.

Resultado: **`workspace_in_use_unchanged: true`** nos cinco projetos, com o
censo idêntico antes e depois de cada uma das oito classes.

O que a simulação informa no projeto vivo (501.082 arquivos,
234.393.732.149 B):

| Classe | Arquivos | Bytes | Tempo da simulação |
| --- | ---: | ---: | ---: |
| `history_snapshots` | 291 | **192.062.838.577** | 2.135,6 s |
| `materialized_inputs` | 58.464 | 2.311.810.378 | 137,7 s |
| `input_views` | 73.338 | 1.974.512.732 | 77,9 s |
| `unreferenced_run_files` | 68.092 | 1.750.605.272 | 108,6 s |
| `derived_views` | 14 | **21.893.120** | 65,5 s |
| `interrupted_leftovers` | 0 | 0 | 65,9 s |
| `orphaned_history` | 0 | 0 | 1.771,0 s |
| `orphaned_objects` | 0 | 0 | 68,6 s |
| **Total** | | **198.121.660.079** | |

Conjunto protegido: 122.785 arquivos e 3.699.676.967 B referenciados, mais
nenhum envio. Os 198,1 GB que a simulação lista são **84,5% dos bytes do
projeto**, e 192,1 GB deles são os 291 snapshots ainda na forma completa, que a
`compact-history` reescreve sem perder uma restauração — não são bytes
apagados. (A pasta `.history/snapshots` ocupa 198 GiB, ou seja 212,7 GB: a
diferença são os snapshots que já estão na forma compacta e que a classe não
lista.)

Os `derived_views` são exatamente os 21 MB de `cache/result-index`: a raiz de
cache que a medição recomenda remover, listada pela classe que já existia e
agora removível pelo segundo passo.

Vale registrar o custo de simular: `history_snapshots` leva 35,6 minutos e
`orphaned_history` 29,5, porque as duas leem os 198 GB de snapshots. As outras
seis somam menos de 9 minutos.

Evidência: [cleanup_plan_real_workspace.json](cleanup_plan_real_workspace.json)
(sem os digests do censo, que nomeiam cada caminho absoluto do dono).

### Correção de 07/12/2026: um projeto medido contra a pasta errada

A primeira versão deste arquivo informava **zero em todas as classes** para o
projeto excluído `ba933e6a`. Estava errado, e a causa vale mais que o número:
esse projeto **não tem linha em `project_locations`**, então numa cópia do banco
`store.project_dir` cai no padrão `<cópia>/projects/<id>`, que não guarda
arquivo nenhum. Todas as classes foram medidas contra uma pasta vazia.

O censo de antes e depois usava a pasta real e estava certo, o que é justamente
o que escondeu o erro: o arquivo informava 5.727 arquivos e 386.006.347 B na
pasta e zero para recuperar, uma combinação que devia ter chamado atenção.

Remedido no mesmo estado do workspace, com a linha de localização injetada na
cópia: **90.843.787 B**, sendo `history_snapshots` 34.397.680 em 78 snapshots,
`unreferenced_run_files` 55.311.064 em 2.708 arquivos, `materialized_inputs`
810.745 em 5 e `input_views` 324.298 em 2.

Os números do projeto vivo — os 198,1 GB e a tabela acima — **não são
afetados**: aquele projeto tem linha de localização e foi resolvido onde
realmente está. O `protected` do `ba933e6a` também não muda de natureza, porque
os caminhos referenciados são absolutos e resolvem contra os arquivos reais
mesmo com a raiz errada; só o total vai a 91.115.521 B.

A lição de método, para a próxima medição em cópia: **um projeto sem linha em
`project_locations` precisa da linha injetada**, ou a simulação mede o vazio.


## A duplicação que a medição encontrou de passagem

Os caches de PubChem dos projetos excluídos não estão numa raiz compartilhada:
há **8 cópias**, uma por saída de recuperação, porque sem `BIOMOL_CACHE_DIR` o
crawler cai em `<saída>/cache`.

| Medida | Valor |
| --- | ---: |
| Raízes `pubchem` encontradas | 8 |
| Arquivos | 6.785 |
| Bytes somados | 95.800.179 |
| Conteúdos distintos | 3.735 (72.747.003 B) |
| **Bytes duplicados** | **23.053.176** |
| Conteúdos presentes em mais de uma raiz | 1.480 |

Os 1.480 conteúdos repetidos são 1.480 respostas do PubChem buscadas de novo
porque o cache não atravessou a execução seguinte. É a primeira medida real do
fallback por saída que o inventário separou, e não foi corrigida aqui: mudar o
fallback muda **onde a chave procura**, não só onde os bytes ficam, e isso é
decisão do dono. Fica como está, medido.

Evidência: [pubchem_duplication.json](pubchem_duplication.json).

## Critério nº 4: o reuso sobreviveu

Duas passagens com motores reais (DOCK6 e Vina, receptor 1ABE e etanol a partir
do SMILES), cache compartilhado e diretório de saída novo em cada uma, como na
PHASE-08:

| Passagem | Unidades | Reaproveitadas | `CHR` | Tempo total |
| --- | ---: | ---: | ---: | ---: |
| A frio | 23 | 1 | 4,3% | 97,07 s |
| A morno (reexecução idêntica) | 24 | 24 | **100,0%** | 8,08 s |

`S_comp = 12,0×`. Os escores das duas passagens são **idênticos**, arquivo a
arquivo. Identidades canônicas de processamento movidas: **0** — nada em `src/`
mudou, só o script de manutenção e um teste.

Evidência: [real_engines_chr.json](real_engines_chr.json).

| Conjunto | A frio | A morno |
| --- | --- | --- |
| `vina_independent` | −2,682 / −6,388 | idem |
| `dock6_independent` | −15,754805 / −39,239243 | idem |
| `vina_to_dock6` | −12,665702 / −33,669125 | idem |
| `dock6_to_vina` | −2,683 / −6,374 | idem |

O `dock6_to_vina` do etanol deu −2,683 aqui, e −2,666 em duas das três
validações de 07/12: o valor oscila entre execuções do mesmo código, como já
registrado, e não é evidência sobre mudança de armazenamento.

## Os critérios de aceite da #40

| Critério | Situação |
| --- | --- |
| Inventário de cada raiz com bytes, entradas e sobreposição | **atendido** em [05/12](../cache_roots_inventory_2026-12-05/README.md), emendado hoje com a medida do projeto vivo |
| Para cada raiz proposta para remoção: leitores, caminho equivalente e teste | **atendido**: a única proposta é `cache/result-index`, derivada, com `derived_views` e o teste novo |
| Simulação e aplicação em dois passos, com digest e auditoria, nada automático | **atendido** por `clean`; nada roda sozinho em nenhum caminho |
| Suíte verde, 0 identidades movidas, `CHR` de reexecução idêntica inalterado | **atendido**: 0 identidades, `CHR` 100% com motores reais |
| Raízes que ficam documentadas com a razão | **atendido** no inventário e na emenda de hoje |

## O que fica em aberto depois disto

Duas decisões que o inventário separou porque mudam **onde a chave procura**:

1. Os dois fallbacks por saída — `<saída>/.calculation-cache` quando
   `BIOMOL_PREPARATION_CACHE` não está definido, e `<saída>/cache` do PubChem
   sem `BIOMOL_CACHE_DIR`. Custo medido do segundo: 23,05 MB e 1.480 respostas
   rebuscadas no workspace de referência.
2. Absorver o `molecular_cache` pelo `calculation_cache`, que mantém um layout
   paralelo para um único chamador.

As duas invalidam cache já calculado, então são do dono, com número na mão.
