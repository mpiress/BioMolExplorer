# GNINA em caso real: o que foi verificado e o que está bloqueado (#136)

Esta fração pede um caso real no `biomolexplorer-ui --web` **ou** a declaração
escrita do bloqueio. As duas coisas estão aqui: o caso real com GNINA está
bloqueado e declarado na seção 1; o que não depende do GNINA foi executado sobre
dados reais de campanha e está na seção 2.

- **Issue:** #136, fração E6 do escopo da #5.
- **Código:** `src/biomolexplorer/consensus_model.py`,
  `src/biomolexplorer/gnina_tools.py`, `src/biomolexplorer/gnina_engine.py`,
  `src/wrappers/docking.py`, `src/wrappers/gnina.py`,
  `src/wrappers/gnina_docking.py`.
- **Quem conferiu:** Claude Opus 5, em 20/12/2026, com o dono do repositório.
- **Evidências nesta pasta:** `environment_check.txt` (saída do verificador),
  `consensus_real_data.json` (medições da seção 2) e `consensus_real_data.py`
  (o script que as produziu, somente leitura sobre os dados do projeto).

## 1. O bloqueio, declarado

> **Resolvido em 21/12/2026.** O motor foi instalado na #146 e a verificação
> que esta seção dava como pendente foi executada na #144. Os números estão em
> [`../gnina_real_engine_2026-12-21/`](../gnina_real_engine_2026-12-21/README.md),
> e a primeira execução real encontrou um defeito que esta suíte, verde, não
> podia encontrar: o Modo A falhava em 30 das 30 poses publicadas pela Vina.
> O que segue nesta seção é o registro do bloqueio como ele era, preservado
> porque a #136 foi entregue sob ele.

**O GNINA não está instalado neste ambiente de desenvolvimento.** Não há
executável `gnina` no `PATH` nem nas pastas de compilação usuais, e não há
`torch` no ambiente científico (`ModuleNotFoundError: No module named 'torch'`).
Há GPU compatível — uma NVIDIA RTX A4000 Laptop GPU —, de modo que o
impedimento é a ausência do motor compilado, não do hardware.

Consequência: **nenhum número produzido pelo GNINA aparece neste repositório**.
Os blocos *Docking com GNINA* e *Reavaliar poses com GNINA* foram implementados
e testados com mocks e fixtures — 120 testes nas quatro frações anteriores —, e
isso verifica contratos, parâmetros, colunas publicadas e recusas, não a
concordância com o motor real.

O que fica pendente até haver uma instalação:

1. Uma campanha real com os dois blocos, em CPU e em GPU, com a versão do motor
   registrada.
2. A conferência das métricas lidas (`CNNscore`, `CNNaffinity`,
   `minimizedAffinity`, `CNNvariance`) contra a saída bruta do GNINA na mesma
   pose, para confirmar os rótulos que hoje são lidos do código-fonte dele.
3. Um consenso de três motores sobre dados reais, com a cobertura e o
   pareamento que a campanha tiver.
4. A medição do custo por composto nos dois modos e nos dois dispositivos.

**O que o verificador confirma hoje** (`environment_check.txt`, saída completa,
`--language en`): a ausência do GNINA é reportada no nível informativo e **não
bloqueia nada**. O verificador sai com status 0 e declara prontos os quatro
grupos de protocolos — recuperação e descritores, preparação com Chimera e Vina,
docking DOCK6 e Amber Score:

```text
  [INFO]    GNINA not found; optional engine, no protocol depends on it
  [INFO]    ADMET-AI not installed (optional; the local RDKit backend works without it)
```

Esse é o comportamento que a #132 definiu — um motor opcional ausente é um fato,
não um defeito — e é verificável nesta máquina.

## 2. O que foi executado em dados reais: o consenso generalizado

O modelo de N fontes não depende do GNINA, e foi verificado sobre a campanha
real do projeto Alzheimer já existente nesta máquina, em modo somente leitura:
as tabelas foram lidas de `.input-cache`, nada foi escrito no projeto.

Como reproduzir, sem escrever nada no projeto:

```bash
python -I consensus_real_data.py \
  CAMINHO/base_vina_path/docking_results.csv \
  CAMINHO/base_dock6_path/docking_results.csv
```

**Os dados.** 5.451 avaliações do Vina e 5.075 do DOCK6, 1.817 e 1.729 compostos
distintos, nos mesmos três alvos (`2QMG_A`, `2WSL_A`, `4M0E_A`). O consenso
produz **1.729 linhas**, uma por composto elegível.

| Verificação | Resultado |
| --- | --- |
| `consensus_rows(vina, dock6)` contra `ranked_consensus` com duas fontes ascendentes e `pose_order=POSE_ORDER` | **Linhas idênticas**, ordem de colunas incluída |
| `pairing='any-two'` com duas fontes | **Tabela idêntica** à de `all`, como `min(2, S)` exige |
| Fonte descendente alimentada com os escores negados do Vina | **Fatores e consenso idênticos** aos da fonte ascendente original, em 12 casas |
| Tempo do par publicado / da forma geral | 0,41 s / 0,31 s para as 1.729 linhas |

Ou seja: sobre dados reais, e não apenas sobre a fixture de regressão, a forma
geral **é** a forma publicada quando recebe duas fontes ascendentes.

### A precedência de pose decide algo visível

Chamar `ranked_consensus` sem declarar `pose_order` move o footprint das **1.729
linhas**: sem ordem declarada, a precedência é a ordem de declaração, e quem
fala pela linha passa a ser o Vina em vez do DOCK6. As demais colunas não mudam
— a diferença está exatamente em `footprint_file` e `footprint_origin`.

Isso é o comportamento documentado, e não um defeito: `consensus_rows` passa
`POSE_ORDER` explicitamente, que é o que conserva a precedência histórica do par
publicado. Vale registrar porque mostra que a declaração da #131 não é
decorativa: sem ela, uma campanha de dois motores publicaria o footprint do
outro motor em todas as linhas.

### Uma terceira fonte, como exercício mecânico

A tabela do DOCK6 carrega `vina_input_score`: o escore do Vina para a pose de
onde o DOCK6 partiu. Usá-la como terceira fonte faz o caminho de N fontes rodar
sobre números reais, e **não é evidência independente** — é o Vina pontuando uma
pose que o Vina já pontuou. Registrado como demonstração do mecanismo, não como
resultado científico:

- 1.729 linhas, agora com colunas `vina_input`, `vina_input_raw` e
  `vina_input_target_coverage` ao lado das do Vina e do DOCK6.
- O consenso do primeiro colocado sobe de 0,6858203505 para 0,7452354017,
  porque a terceira fonte concorda com a primeira por construção.
- **7 dos 10 primeiros compostos permanecem**, e 3 trocam.

É exatamente o efeito que a seção 7.1 do [modelo](../../docking_consensus.md)
descreve: uma fonte correlacionada deixa um motor votar duas vezes e desloca o
ranking sem acrescentar informação. Que o deslocamento seja mensurável em dados
reais é o motivo de `metric_sources` recusar duas métricas do mesmo motor sem
declaração explícita.

## 3. O que estas medições não sustentam

- **Nada sobre desempenho preditivo.** Não há aqui ativos e decoys, métrica de
  enriquecimento, nem comparação com atividade medida. Que o consenso rode em
  0,31 s e concorde com a forma publicada não diz se ele seleciona melhor.
- **Nada sobre o GNINA.** As verificações da seção 2 não tocam o motor.
- **Nada sobre a interface.** Os tempos cobrem a função do modelo, não a
  renderização no navegador nem a publicação do pipeline.
- **Nada sobre outras campanhas.** Os números são desta campanha, destes três
  alvos e desta biblioteca; `target_count` e as coberturas mudam com a campanha.

## Summary in English

GNINA is **not installed** in this development environment: no `gnina`
executable and no `torch`, though a compatible GPU (NVIDIA RTX A4000 Laptop) is
present. The real-case validation that #136 asks for is therefore **declared
blocked**, and section 1 lists the four checks that remain pending. What the
environment does confirm is that the absence blocks nothing: the checker reports
GNINA at informational level and exits 0 with all four protocol groups ready.

What does not depend on GNINA was verified on **real campaign data**, read-only:
5,451 Vina and 5,075 DOCK6 evaluations over three targets, producing 1,729
consensus rows. With two ascending sources and the published pose order, the
general `ranked_consensus` produces **rows identical** to `consensus_rows`,
column order included; `any-two` equals `all` for two sources; and a descending
source fed the negated scores reproduces the ascending factors to 12 decimals.
Declaring no pose order moves the footprint on all 1,729 rows, which is the
documented precedence doing something visible. A correlated third source
(DOCK6's record of the Vina score of its input pose) shifts the top ten by three
compounds — the mechanical demonstration of why one engine may not vote twice.
None of this supports any claim about predictive performance.
