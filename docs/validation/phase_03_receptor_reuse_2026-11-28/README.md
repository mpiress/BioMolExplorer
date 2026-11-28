# Piloto de reuso de receptores: PHASE-03 — 28/11/2026

PHASE-03 de #6 ([#10](https://github.com/mpiress/BioMolExplorer/issues/10)),
sobre o catálogo da [PHASE-01](../phase_01_identity_catalog_2026-11-28/README.md)
e o armazenamento da [PHASE-02](../phase_02_content_store_2026-11-28/README.md).
Branch `feat/phase-03-receptor-reuse`, a partir da
[correção do preenchimento](https://github.com/mpiress/BioMolExplorer/pull/22).

A decisão da fase está em [ADR-004](../../adr/0004-cache-signature-model.md),
nos dois idiomas.

| Medida | Antes | Agora |
| --- | --- | --- |
| `unittest discover -s tests` | OK, 1.723 testes | **OK**, 1.758 testes |
| Testes da fase | — | **35** (`test_receptor_reuse`, `test_reuse_decisions`) |
| Falhas esperadas rastreadas | 3 (I1 ×2, I2) | **3** (I1 ×2, I2) |
| Ocupação de 37 pares de um receptor | 41.373.696 B | **1.118.208 B** (−97,3%) |
| Motivo de um reuso recusado | não registrado (F-11) | **registrado, por dimensão** |

## O que a investigação encontrou, antes de construir

Três constatações mudaram o plano da fase, e vale registrá-las porque elas
redefinem o que "piloto de reuso" significa aqui.

**1. `receptor_key` não inclui a operação nem o motor.** O seu conteúdo é
estrutura de origem, cadeia, opções de receptor, cofatores, pH, templates,
ferramentas, implementação e protocolo. Dois blocos que preparem o mesmo
receptor com as mesmas opções produzem a **mesma chave**, e `BIOMOL_CACHE_DIR`
é definido no ambiente dos jobs (`jobs.py`), de modo que o cache está ativo. O
reuso entre redocking, Vina e DOCK6 não precisava ser construído.

**2. O que a PHASE-00 mediu são duas coisas distintas**, e confundi-las levaria
a resolver a errada:

| Achado | O que é | Medida |
| --- | --- | --- |
| **F-06** | **Materialização**: cópias idênticas do receptor nas pastas dos jobs | 36 – 37 cópias do mesmo receptor; 10,15 GB duplicados |
| **F-11** | **Recálculo**: unidades com a mesma assinatura recalculadas, sem motivo registrado | 13 recálculos, 0,92 h |

**3. A F-11 tem causas distinguíveis no ponto de decisão** (`pipeline.py`), e
nenhuma era gravada: não há candidato com a assinatura; há candidato mas não
concluído; há candidato concluído e `manifest_matches` falha porque **o conteúdo
publicado dele mudou**; ou o usuário desligou o reuso.

## F-06 — A materialização, medida com o motor real

O receptor de cada par era copiado para um diretório próprio
(`redocking_dock6.py`), o que produz uma cópia por par. Agora os bytes entram no
armazenamento de conteúdo uma vez e cada par recebe um **hard link para o objeto
somente-leitura**.

Medição com 37 pares de um receptor real do projeto Alzheimer (4M0E_A,
1.112.716 B em dois arquivos), contando **inodes únicos**, porque um hard link
reporta os blocos do inode compartilhado e somar por diretório contaria o mesmo
conteúdo 37 vezes:

| Medida | Valor |
| --- | --- |
| Ocupação antes (37 cópias) | 41.373.696 B |
| Ocupação depois (1 objeto + 37 links) | **1.118.208 B** |
| Economia | 40.255.488 B, **97,3%** — exatamente 37× menos |
| Objetos no armazenamento | 2 (o `.dockprep.mol2` e o `.noH.pdb`) |

### A validação com o DOCK6 real

A troca só é segura se o consumidor não escrever na própria entrada. Todos os
usos de `receptorpath` em `caad/docking.py` montam caminhos de **leitura**, e
`footprint_receptor` lê a origem e escreve um destino separado; o único
`os.remove` é no `outputpath`. Mas ler o código não prova o comportamento, então
a preparação real de superfície e esferas foi executada contra os dois
diretórios:

| Verificação | Resultado |
| --- | --- |
| Arquivos nativos `.dms` (4.233.468 B) e `.sph` (385.154 B) | **Byte a byte idênticos** entre o diretório com links e o com cópias |
| O diretório do receptor foi modificado? | **Não** — mesmos `mtime` e tamanho antes e depois |
| Os objetos do armazenamento seguem válidos depois da execução? | **Sim** |
| Modo dos arquivos materializados | `0444`, 2 hard links |
| Tempo da superfície | 136,94 s com links, 135,53 s com cópias (diferença de 1%, dentro do ruído) |

O modo somente-leitura deixa de ser zelo e passa a ser garantia: se algum dia
algo escrever ali, o núcleo recusa em vez de corromper um receptor que os outros
36 pares estão lendo.

## F-11 — O motivo de um reuso recusado

`reuse_decisions` nomeia os desfechos e as razões, e o ponto de decisão do
pipeline passa a gravar qual delas se aplicou, junto da unidade:

| Razão | Situação |
| --- | --- |
| `reused_same_run` / `reused_history` | Acerto, com a execução de origem |
| `reuse_disabled` | O usuário desligou o reuso |
| `no_candidate` | Nenhum resultado concluído tem a assinatura |
| `not_succeeded` | Existe com a assinatura, mas não concluiu |
| `content_changed` | **Existe, concluído, com a mesma assinatura — e o conteúdo publicado mudou.** É o caso que a F-11 contava sem explicar |
| `no_historical_match` | A varredura do histórico não ofereceu nada para a assinatura |

`content_changed` ganha um evento próprio no log, com a chave e a unidade.

**Um limite declarado em vez de disfarçado.** A busca no histórico recusa por
várias razões internas, espalhadas pela varredura das execuções passadas.
Instrumentar cada `continue` seria invasivo numa função grande e, pior, me faria
atribuir um motivo que não determinei. Quando foi isso que aconteceu, a decisão
diz `no_historical_match`.

## CHR e ACR

| Métrica | Definição adotada |
| --- | --- |
| `CHR` | Unidades reaproveitadas ÷ unidades com decisão registrada |
| `ACR` | Segundos evitados ÷ (evitados + gastos) |

Os segundos que um acerto evitou **nunca foram gastos**, então são estimados
pela mediana das unidades *da mesma operação* que executaram naquela execução.
Uma operação cujas unidades foram todas reaproveitadas não tem essa medida, e o
resumo informa `unknown_units` em vez de inventar um número; a estimativa nunca
cruza operações. Para isso, cada unidade executada passa a registrar o seu tempo
(`seconds`), sem o qual o ACR não é calculável.

O resumo é publicado no log ao fim da execução (`run.reuse_summary`), com as
duas métricas, os segundos evitados e gastos, e a contagem por razão.

## Compatibilidade de receptores: onze dimensões, recusa por dimensão

O problema era estrutural: `receptor_key` guarda o **hash** das dimensões, o que
acha uma correspondência exata e nunca explica uma falha. A publicação passa a
gravar o **descritor** ao lado dos arquivos, e `receptor_compatibility` compara
valor por valor:

| Dimensão | Regra |
| --- | --- |
| Estrutura de origem, cadeia, modelo, solvente, cofatores, protonação, pH, modelo de cargas, minimização, ferramentas | Igualdade |
| Formatos exigidos pelo consumidor | **Continência**: mais formatos do que o pedido serve; menos, não |

Exemplo do que o usuário passa a ver:

```
O modelo de cargas difere: publicado "gas", solicitado "am1bcc".
```

`formats` é continência porque um arquivo que falta teria de ser produzido de
todo modo, e um reuso parcial é como começa uma inconsistência silenciosa. Essa
recusa é **mais restritiva** que o comportamento anterior, de propósito.

Uma entrada publicada antes do descritor continua utilizável pela própria chave
exata e **não** é elegível para reuso por outro módulo: procedência insuficiente
não é reusada automaticamente (REQ-PROV-002).

Um erro que cometi e corrigi: a primeira versão de `describe` substituía os
defaults pelas opções do par em vez de mesclá-los. Passou a espelhar exatamente
o que `receptor_key` lê — `dict(DEFAULTS,**options.get('receptor',{}))` e os
cofatores como conjunto ordenado.

## Arestas de dependência

As operações do piloto já registram operação, arestas de saída e assinatura, pela
derivação da PHASE-01, agora com a assinatura construída pelo modelo da ADR-004:

| Operação | Operação registrada | Arestas de saída | Assinatura |
| --- | --- | --- | --- |
| `prepare_structures`, `redocking`, `docking_vina`, `docking_dock6` | sim | sim | sim |

Nenhuma máquina nova foi acrescentada para isto; o que a fase fez foi verificar
que a cobertura existe e trocar a assinatura provisória pela definitiva.

## Identidades de cache

`pipeline.py`, `caad/docking.py`, `preparation_cache.py` e `redocking_dock6.py`
entram no `implementation_digest`, de modo que identidades se deslocaram e foram
registradas como equivalência auditada em `resources/processing_compatibility.json`
(`audit_2026_11_28_receptor_reuse`). O fundamento: registrar a decisão de reuso,
gravar o descritor e materializar por link em vez de copiar não muda nenhuma
receita, parâmetro, ajuste de motor ou byte científico — a prova direta é que os
arquivos nativos do DOCK6 saíram idênticos.

**Nenhuma chave existente muda.** `receptor_key`, `stage_key`,
`preparation_identity`, a identidade do `vina_batch` e as chaves do
`dock6_cache` seguem exatamente como eram: a ADR-004 as **mapeia**, não as
reescreve, justamente porque elas são a identidade de horas de cálculo já feito.

## Estado dos requisitos

| Identificador | Estado | Evidência |
| --- | --- | --- |
| AC-03-01 | `IMPLEMENTED` | `receptor_key` já reaproveita entre módulos; descritor e compatibilidade verificados |
| AC-03-02 | `IMPLEMENTED` | `ReceptorCompatibilityTests`, um teste por dimensão |
| AC-03-03 | `IMPLEMENTED` | DOCK6 real: `.dms` e `.sph` byte a byte idênticos com e sem link |
| AC-03-04 | `IMPLEMENTED` | 37 pares: −97,3% de ocupação |
| AC-03-05 | `IMPLEMENTED` | ADR-004 nos dois idiomas |
| REQ-CACHE-001, REQ-CACHE-002 | `IMPLEMENTED` | Modelo declarado e as cinco assinaturas mapeadas |
| REQ-ID-004 | `IMPLEMENTED` | A assinatura provisória da PHASE-01 passou ao modelo definitivo |
| REQ-REUSE-002, REQ-REUSE-003 | `IMPLEMENTED` | Recusa por dimensão; decisão e razão registradas |
| REQ-REUSE-001 | `IMPLEMENTED` nesta fase | Receptores compatíveis reaproveitados entre redocking, Vina e DOCK6 |
| REQ-STO-003, REQ-STO-006 | `IN_PROGRESS` | Entradas de receptor compartilhadas somente-leitura; os resultados publicados seguem nas pastas das execuções (ADR-010) |
| REQ-DEP-001 | `IN_PROGRESS` | Arestas das operações do piloto verificadas; execuções sem saída são da PHASE-04 |
| REQ-PERF-002 | `IN_PROGRESS` | `R_storage` e as métricas de reuso medidas; o conjunto completo é da PHASE-08 |

## Limites desta fase

- **`preparation_cache`, `structure_cache` e `redocking_cache` não foram
  movidos para o catálogo.** O armazenamento de conteúdo passou a atender a
  materialização dos receptores, que é onde estava o custo medido; mover os
  índices desses caches é trabalho da PHASE-05, com a unificação do acesso.
- **A estimativa de ACR é uma mediana por operação**, e uma operação totalmente
  reaproveitada não tem medida.
- **`difference` compara um nível de aninhamento.**
- **A validação científica cobriu a preparação de superfície e esferas**, que é
  onde a troca de materialização atua. Comparar `docking_results.csv` de uma
  execução completa com e sem reuso exige o pipeline grande, que custa horas por
  execução; o relatório da PHASE-00 registra esse limite e a PHASE-08 fecha a
  medição final.
- Fora de #6, segue aberta a investigação do passo 1 da triagem: topologia ou
  tipos atômicos MOL2 respondem por 694 compostos excluídos.

## Reprodução

```sh
conda activate BioMolExplorer
export PYTHONPATH=src:tests PYTHONDONTWRITEBYTECODE=1
python -m unittest discover -s tests
python -m unittest test_receptor_reuse test_reuse_decisions -v
```

A validação com motores reais usou um receptor preparado real copiado para fora
do projeto (somente leitura na origem), com `DOCK6_ROOT` apontando para a
instalação do DOCK6 6.11 e Chimera, Vina, `grid`, `sphgen` e `showbox`
disponíveis no `PATH`.
