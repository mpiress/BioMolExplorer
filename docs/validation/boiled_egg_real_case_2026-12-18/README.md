# BOILED-Egg publicado em um caso real (#111, escopo 5)

Os dois modelos de barreira executados lado a lado, sobre as mesmas cinco
moléculas, no `biomolexplorer-ui --web`. É a validação que a #107 pede como
critério de aceite e a parte do escopo 5 da #111 que não depende de material
externo.

- **Issue:** #111, fração do escopo 5 da #107.
- **Código:** `src/biomolexplorer/boiled_egg.py`, `caad/admet.py`, `egg_plot.py`,
  `ui/results_viewer.py`.
- **Quem conferiu:** mpiress (dono do repositório), com Claude Opus 5, em 18/12/2026.

## 1. O caso

Projeto "ADMET AChE · dois modelos": um bloco de entrada com cinco inibidores
conhecidos da acetilcolinesterase, e **dois blocos ADMET lendo o mesmo arquivo**,
um com `barrier_model='local'` e outro com `barrier_model='boiled_egg'`. Demais
parâmetros idênticos (`annotate`, RDKit local, Lipinski). Três etapas, 3/3
concluídas em 00:02:19, 21 arquivos registrados, 0 etapas reaproveitadas.

Os SMILES vêm do PubChem e os cinco InChIKeys foram conferidos contra o próprio
PubChem. Donepezila, tacrina, galantamina e rivastigmina são fármacos de uso
oral com ação no sistema nervoso central; a quinacrina é um antiprotozoário de
uso oral.

## 2. O que os dois modelos dizem

As margens são as do classificador publicado: negativo é dentro do contorno,
positivo é fora, em unidades normalizadas.

| Composto | TPSA (Å²) | WLOGP | local | publicado | margem HIA | margem BBB |
|---|---:|---:|---|---|---:|---:|
| Donepezila | 38,77 | 4,36 | BBB+ HIA+ | BBB+ HIA+ | −0,459 | −0,825 |
| Tacrina | 38,91 | 2,70 | BBB+ HIA+ | BBB+ HIA+ | −0,419 | −0,828 |
| Galantamina | 41,93 | 1,85 | BBB+ HIA+ | BBB+ HIA+ | −0,407 | −0,822 |
| Rivastigmina | 32,78 | 2,76 | BBB+ HIA+ | BBB+ HIA+ | −0,374 | −0,809 |
| **Quinacrina** | 37,39 | 5,97 | BBB− **HIA−** | BBB− **HIA+** | −0,414 | **+0,012** |

**Quatro concordâncias e uma divergência**, e a divergência é informativa. A
quinacrina tem WLOGP 5,97: a elipse local de HIA é alinhada aos eixos e termina
antes disso, enquanto o contorno publicado é rotacionado e, em TPSA baixa,
alcança lipofilicidade bem maior. O contorno publicado a coloca dentro da região
de absorção, o que é coerente com um fármaco administrado por via oral; a
heurística local, não. Essa é precisamente a diferença estrutural que a #111
descreve ao exigir suporte a elipse rotacionada, agora observável em um caso.

> **Resolvido em 21/12/2026.** A ressalva abaixo estava certa, e a submissão
> manual ao SwissADME fechou a pergunta que ela deixava aberta: com o descritor
> dos próprios autores, a quinacrina é **BBB+** (margem −0,2243), e o serviço diz
> o mesmo (`BBB permeant: Yes`). O `BBB−` registrado nesta tabela está do lado
> errado, por conta do nosso WLOGP, não do contorno. O `HIA+` está confirmado,
> com margem folgada. Ver
> [boiled_egg_swissadme_2026-12-21](../boiled_egg_swissadme_2026-12-21/), §6.

**A classificação BBB− da quinacrina não é robusta.** A margem é +0,012, ou seja,
a molécula está a doze milésimos de unidade normalizada de fora do contorno. A
substituição de descritores desta plataforma desloca as moléculas por muito mais
do que isso (mediana de 0,38 a 0,81 unidade logarítmica em WLOGP), de modo que o
lado em que a quinacrina cai no BBB é consequência do descritor, não do contorno.
Nenhuma conclusão sobre exposição cerebral deve se apoiar nela.

## 3. O que a interface mostra

- A configuração do bloco nomeia o modelo — "Contornos BOILED-Egg com descritores
  RDKit" — e traz a ressalva medida ao lado: 2,1% de reclassificação em HIA e
  5,4% em BBB sobre os conjuntos do próprio artigo.
- As duas figuras exportadas são visivelmente diferentes: elipses alinhadas aos
  eixos com legenda "região local" numa, contornos rotacionados com "BOILED-Egg
  (Daina–Zoete 2016)" na outra, cada uma com seu rodapé.
- Cada linha do CSV grava o método que a classificou (`BBB_method`,
  `HIA_method`), e o relatório grava `barrier_model` e o parágrafo sobre os
  descritores. O resultado da heurística local permanece gravado como heurística
  local: **nada foi reclassificado**.

## 4. Um defeito que só a execução mostrou

A linha de resumo acima do gráfico dizia, em inglês, **"Exploração ampla · 4 / 5
compounds meet the hypothesis in the original evaluation."** O objetivo de
pesquisa é vocabulário nosso, mas estava unido à frase num texto só, ocupando o
primeiro espaço de um padrão — e um espaço é preservado como foi escrito. A
auditoria de localização não vê isso: ela confere que o literal tem tradução,
não qual literal foi escolhido nem como foi composto.

Corrigido escrevendo a linha em partes (`runtime_message`), com o rótulo do
objetivo como palavra nossa e as contagens como dado do leitor. Teste
`test_the_analysis_line_names_the_objective_in_the_reader_language`.

## 5. O que continua em aberto no escopo 5

A comparação com **amostras do SwissADME** não foi feita. Os termos de uso do
serviço não permitem coleta automatizada, então essa parte depende de alguém
submeter manualmente um punhado de moléculas e registrar as saídas. Enquanto
isso não acontece, o escopo 5 está cumprido apenas na parte que não depende do
serviço: os casos de referência publicados (#118, com as 920 moléculas das
Tabelas S1 e S2) e este caso real.

## 6. Arquivos deste relatório

- `compounds.csv` — as cinco moléculas de entrada, com SMILES e InChIKey.
- `local_evaluated.csv`, `local_admet_report.json`, `local_egg.png` — a execução
  da heurística local.
- `published_evaluated.csv`, `published_admet_report.json`, `published_egg.png` —
  a execução dos contornos publicados.

São as saídas da execução, copiadas sem edição. Os valores de `BBB_method` e
`HIA_method` em cada linha, e o `barrier_model` de cada relatório, são o que
distingue uma da outra.
