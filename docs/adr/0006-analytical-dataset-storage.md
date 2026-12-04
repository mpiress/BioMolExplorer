# ADR-006 — Armazenamento de conjuntos de dados analíticos

- **Status:** Aceita
- **Data:** 2026-12-02
- **Fase:** PHASE-05 (#12)
- **Requisitos:** REQ-API-003, REQ-ENG-006, REQ-PERF-002, AC-05-02, AC-05-04, AC-05-05
- **Autores e revisores:** Michel

## Contexto

As tabelas científicas da plataforma são CSV: compostos recuperados,
propriedades ADMET, escores de docking, consenso, similaridade. O CSV é o
formato **autoritativo**: é ele que o usuário exporta, que os pacotes `.bme.zip`
carregam e que o manifesto de cada etapa verifica por hash.

Para tabelas de 512 KiB ou mais, `result_index.ResultIndex` já mantém um índice
SQLite **descartável** em `.biomolexplorer/cache/result-index/`, com ordinais
das linhas, até oito visões de busca e ordenação e verificação do carimbo do
arquivo em cada chamada. Abaixo do limiar, `CompoundTables` lê o arquivo e
mantém uma visão em memória.

A issue pede duas decisões, baseadas em medição:

1. Um formato colunar ou derivado, como Parquet, se justifica? Ele exigiria
   `pyarrow`, uma dependência nova, e a REQ-ENG-006 só admite dependência nova
   com benefício medido.
2. O `ResultIndex` deve cobrir também as tabelas abaixo de 512 KiB?

`pyarrow`, `duckdb` e `polars` estão ausentes do ambiente; `pandas` 2.1.4 está
presente.

### Medições

`scripts/benchmark_analytical_storage.py` abre o workspace em modo somente
leitura, escolhe uma tabela real de cada faixa de tamanho, copia-a para uma
pasta de sondagem e mede ali (mediana de 5 repetições;
[storage.json](../validation/phase_05_data_access_2026-12-02/storage.json)):

| Faixa | Tamanho | Linhas × colunas | Construir o índice | Página pelo índice (primeira / ordenada / profunda / busca) | Ler e ordenar o CSV inteiro |
| --- | --- | --- | --- | --- | --- |
| grande | 10,4 MB | 2.390 × 139 | 0,488 s | 0,9 / 1,0 / 0,8 / 1,0 ms | 71,8 ms |
| limiar | 502 KB | 211 × 100 | 0,198 s | 0,6 / 0,7 / 0,7 / 0,7 ms | 3,5 ms |
| pequena | 122 KB | 30 × 49 | 0,183 s | 0,6 / 0,7 / 0,6 / 0,6 ms | 0,6 ms |
| mínima | 20 KB | 4 × 49 | 0,183 s | 0,2 / 0,3 / 0,3 / 0,4 ms | 0,1 ms |

E sobre todo o workspace:

| | Arquivos | Bytes |
| --- | --- | --- |
| CSV com 512 KiB ou mais (já indexados) | 463 | 1,45 GB |
| CSV abaixo do limiar | 4.570 | 200 MB |
| Construir o índice de todos os abaixo do limiar | — | ~837 s (0,183 s cada) |
| Espaço desse índice (razão medida 3,47×) | — | ~694 MB |

## Alternativas consideradas

| Alternativa | Vantagens | Desvantagens | Evidência |
| --- | --- | --- | --- |
| A — Manter CSV autoritativo e o `ResultIndex` atual, com o limiar de 512 KiB *(selecionada)* | Nenhuma dependência nova; páginas abaixo de 1 ms já nas maiores tabelas; nada a migrar | O índice ocupa cerca de 3× o CSV que indexa | Tabela acima |
| B — Parquet derivado com `pyarrow` | Leitura colunar e compressão | Dependência nova sem latência a remover: a página indexada já custa 0,8–1,0 ms; um segundo derivado a manter coerente com o CSV e com o índice | REQ-ENG-006 |
| C — Indexar todas as tabelas, sem limiar | Um só caminho de leitura | Abaixo do limiar o índice é **mais lento** que ler o arquivo (0,18 s de construção contra 0,1–3,5 ms de leitura); ~837 s e ~694 MB para ganhos de no máximo 3 ms por consulta | Tabela acima |
| D — Baixar o limiar para algo entre 120 KB e 512 KiB | Meio-termo | Na faixa do limiar, ler e ordenar o arquivo leva 3,5 ms; construir o índice leva 57 vezes isso, e a construção só se paga depois de dezenas de consultas distintas à mesma versão | Tabela acima |

## Solução selecionada

1. **O CSV continua autoritativo.** Nenhum formato colunar é introduzido e
   `pyarrow` não entra nas dependências.
2. **O `ResultIndex` permanece o único derivado**, descartável, fora dos
   artefatos científicos, e continua restrito a tabelas de 512 KiB ou mais
   (`MIN_INDEX_BYTES`). Abaixo do limiar, a leitura direta com visão em memória
   continua.
3. A reavaliação é **por medição, não por suposição**: o mesmo script mede as
   duas perguntas de novo. Um formato colunar volta à mesa se a página indexada
   da maior tabela passar de 100 ms, ou se surgir uma consulta analítica que
   agregue colunas de muitas tabelas — algo que nenhum leitor atual faz.

## Justificativa

O que um formato colunar resolveria é a leitura de poucas colunas de uma tabela
grande. Isso já está resolvido por outro caminho: o índice serve uma página de
25 linhas em menos de 1 ms, ordenada ou não, rasa ou profunda, na maior tabela
real medida, enquanto ler e ordenar o arquivo inteiro leva 72 ms. Não há latência
que justifique a dependência exigida pela REQ-ENG-006.

O limiar se justifica pela forma do custo. A construção do índice é quase
constante (cerca de 0,18 s), dominada pela trava, pelo esquema e pelo commit, e
não pelo tamanho. Abaixo de 512 KiB, ler o arquivo inteiro custa de 0,1 a
3,5 ms. Indexar essas tabelas tornaria a primeira consulta de cada uma de 50 a
1.800 vezes mais lenta para economizar, depois, alguns milissegundos invisíveis
ao usuário.

## Compromissos

- O índice ocupa de 3 a 3,5 vezes o CSV de origem. É espaço descartável, em
  cache, e só existe para as 463 tabelas que precisam dele.
- Uma consulta que agregue uma coluna através de muitas tabelas continua lendo
  cada tabela pela sua página. Nenhum leitor faz isso hoje.
- A visão em memória abaixo do limiar é por instância de leitor: uma sessão nova
  relê o arquivo. Medido, isso custa no máximo 3,5 ms.

## Implicações científicas

Nenhuma. Os valores servidos são os do CSV, lidos pelo mesmo leitor; o índice
guarda o texto de cada célula e só a ordenação usa a conversão numérica, já
existente em `table_sort.value_key`. Nenhum algoritmo, protocolo ou precisão
numérica muda.

## Implicações de migração

Nenhuma. Nada muda no formato gravado, nos pacotes `.bme.zip` nem nos índices
existentes.

## Requisitos de validação

- AC-05-02: uma página de tabela indexada não lê o CSV nem decodifica linhas,
  medido em bytes lidos e linhas decodificadas, num serviço sem cache em
  memória (`tests/test_data_access.py`, `SelectiveLoadingTests`). Com o índice
  desligado, o mesmo teste falha: cada página lê 1,2 MB e decodifica 6.000
  linhas.
- AC-05-04: as medições acima, reproduzíveis por
  `scripts/benchmark_analytical_storage.py`.

## Desvios da especificação de referência

Nenhum. A issue pedia decidir com medição se um formato colunar se justificava
e se o limiar deveria cair; as duas respostas medidas foram não.
