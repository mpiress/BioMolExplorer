# Comparação com o SwissADME: o descritor é toda a distância (#111, escopo 5)

Submissão manual de 15 moléculas ao [SwissADME](https://swissadme.ch), feita
pelo dono do repositório em 21/12/2026, e a comparação que ela permitiu. A
coleta é manual por exigência dos
[termos de uso](https://swissadme.ch/termsofuse.php): nada aqui automatiza
acesso ao serviço, e nenhum conteúdo ou código dele foi copiado para o projeto.

O resultado principal, em uma frase: **alimentada com os descritores do próprio
serviço, a nossa geometria reproduz a classificação do serviço em 29 das 30
chamadas; com os nossos descritores, em 22.** A distância entre este projeto e o
SwissADME é o descritor, não o contorno — agora demonstrado, e não inferido.

- **Issue:** #111, escopo 5, a última parte em aberto.
- **Entrada:** `swissadme_input.smi` (15 SMILES, a submissão exata).
- **Retorno:** `swissadme_export.csv`, como o serviço exportou, sem edição
  (`md5 3da0f9362908401f0ab9dd03ff9328ea`).
- **Chave:** `submission_key.csv`, número → nome, com os descritores deste
  projeto e os do artigo ao lado.
- **Quem conferiu:** Claude Opus 5, em 21/12/2026.
- **Como refazer:** os três scripts desta pasta, com o `python` do ambiente do
  projeto e a raiz do repositório como argumento. `compare.py` confere a
  identidade das linhas e põe os três jogos de descritores lado a lado;
  `integrity.py` testa o conjunto de referência (contagens publicadas, TPSA
  contra o RDKit nos 920, e a necessidade do valor da gabapentina);
  `final.py` produz as contagens de §2, §3 e §6.

## 1. As linhas são as nossas moléculas

O serviço recanoniza os SMILES e devolve `Molecule 1..15`, sem nomes. As 15
linhas foram conferidas por SMILES canônico **e** por fórmula molecular contra a
chave de submissão: as 15 conferem, na ordem. Nenhuma linha trocada.

## 2. O achado central: a geometria está certa, o descritor é que falta

Classificando com a nossa implementação dos contornos publicados, mudando só de
onde vêm a TPSA e o WLOGP:

| descritores usados | acerta a saída do serviço |
|---|---|
| os do próprio serviço | **29 de 30** |
| os deste projeto (RDKit) | **22 de 30** |

As 30 chamadas são 15 moléculas × 2 barreiras. Isso separa as duas causas que o
escopo 5 pedia para separar: com o descritor dos autores, o nosso contorno
responde o que o serviço deles responde. Trocar o descritor é o que move oito
classificações.

A única divergência com os descritores do serviço é o **maropitanto no BBB**, e
ela é informativa — §4.

## 3. O WLOGP, medido contra o serviço dos autores

| comparação | mediana | observação |
|---|---|---|
| nosso `MolLogP` − WLOGP do serviço (15) | **+0,385** | máximo \|0,867\| |
| WLOGP do serviço − WLOGP de 2016 (12 com gabarito) | **+0,000** | **6 exatos a três casas**, 6 com \|Δ\| > 1 |

O desvio do nosso descritor contra o serviço (+0,385) é da ordem do que o escopo
2 já tinha medido contra a tabela de 2016 (0,38 em BBB, 0,81 em HIA). Isso
confirma a medição anterior por uma via independente.

A segunda linha é a que não se esperava. O serviço reproduz a tabela de 2016
**exatamente**, a três casas decimais, em seis moléculas — donepezila 3,830;
maropitanto 5,840; terbinafina 4,810; alniditan 0,540; carteolol 1,130;
Pfizer14 2,830 — e diverge em mais de uma unidade log nas outras seis
(gabapentina, tacrina, apricitabina, raloxifeno, itraconazol, conivaptana).
Seis zeros exatos não são acaso: o serviço de hoje **é** o de 2016 para metade
destas moléculas, e não é para a outra metade.

## 4. O serviço de hoje não reproduz inteiramente o artigo de 2016

Esta era a pergunta que a #111 mandava responder antes de qualquer comparação:
*se houver divergência, ela é nossa ou do serviço?*

Comparando a saída do próprio serviço (`GI absorption`, `BBB permeant`) com a
classe publicada, nas moléculas que têm gabarito:

**11 concordâncias, 2 divergências.** As duas:

| molécula | 2016 | serviço hoje | o que mudou |
|---|---|---|---|
| Gabapentina | BBB− | BBB **+** | o WLOGP: −1,370 em 2016, **+1,37** hoje |
| Maropitanto | BBB+ | BBB **−** | nada no descritor: TPSA 24,50 e WLOGP 5,840 nos dois |

Em ambos os casos **a nossa implementação fica com o artigo**, não com o serviço
de hoje:

- A gabapentina: com o WLOGP de 2016, a nossa geometria dá BBB−, como o artigo.
  E o valor de 2016 é **necessário** para reproduzir a matriz publicada —
  trocá-lo pelo do serviço muda o BBB de TN=82/FP=22 para TN=81/FP=23, e a
  matriz publicada é 151/82/22/5. Ou seja: os autores usaram −1,370, e o serviço
  deles hoje devolve +1,37.
- O maropitanto: com os descritores idênticos dos dois lados, a nossa geometria
  dá margem **−0,0023**, que é exatamente a margem que o artigo publica, e
  classifica BBB+, como o artigo. O serviço de hoje diz não. É uma molécula
  praticamente sobre a linha — dois milésimos de unidade normalizada para
  dentro — e um ajuste mínimo do contorno a atravessa.

**A divergência, nos dois casos, é do serviço.** Isso precisa ser dito antes de
qualquer comparação, e muda o estatuto do gabarito: ele vale para o artigo, não
para a versão de hoje do serviço.

Vale notar o limite: duas moléculas sobre treze não medem o serviço inteiro.
O que fica estabelecido é que **existe** divergência entre o serviço de hoje e a
publicação de 2016, não o seu tamanho.

## 5. A margem da nossa geometria reproduz a do artigo

Nas seis moléculas em que o descritor do serviço coincide com o de 2016, a nossa
geometria alimentada com ele devolve a margem publicada:

| molécula | margem do artigo | nossa, com o descritor do serviço |
|---|---|---|
| Maropitanto (BBB) | −0,0023 | **−0,0023** |
| Alniditan (BBB) | +0,1386 | **+0,1386** |
| Carteolol (BBB) | +0,1328 | **+0,1328** |
| Pfizer14 (BBB) | +0,0035 | **+0,0035** |
| Terbinafina (HIA) | −0,0019 | **−0,0019** |

Essas quatro últimas têm margem na casa dos milésimos: são as que testam o
traçado, não o descritor. A reconstrução da elipse — centro, semieixos e rotação
recuperados por ajuste, com as constantes de normalização que os autores não
publicam — está portanto validada por uma via nova, independente das contagens
que o PR #118 já reproduzia.

## 6. A quinacrina: a pergunta que motivou o grupo A

O relatório de 18/12 apresentou a quinacrina como a divergência que *acerta* (o
contorno publicado a dá como HIA+, coerente com um fármaco oral; a heurística
local, não) e advertiu que o **BBB− dela não era robusto**, com margem de doze
milésimos. A submissão responde as duas coisas:

| | TPSA | WLOGP | HIA | BBB |
|---|---:|---:|---|---|
| nossos descritores | 37,39 | 5,972 | + (−0,4137) | **− (+0,0120)** |
| descritores do serviço | 37,39 | 5,780 | + (−0,4355) | **+ (−0,2243)** |
| o próprio serviço | — | — | `GI: High` | `BBB permeant: Yes` |

- **O HIA+ está confirmado.** Não foi sorte: o serviço concorda, e com margem
  folgada (−0,4355). A preocupação de que a concordância estivesse na largura do
  erro do nosso descritor — ΔWLOGP de +0,78 para virar, contra mediana de +0,81
  — não se materializou, porque o nosso WLOGP para esta molécula erra só 0,192
  para cima, bem abaixo da mediana.
- **O BBB− estava do lado errado.** Com o descritor dos autores, a quinacrina é
  BBB+, e o serviço diz o mesmo. A advertência de 18/12 estava certa ao dizer
  que o lado era consequência do descritor; o que agora se sabe é qual é o lado.

## 7. O que isto não estabelece

- **Não é demonstração de equivalência**, e "equivalente ao SwissADME" segue sem
  poder ser alegado. A comparação mede distância sobre 15 moléculas escolhidas
  por serem decisivas — o que é o contrário de uma amostra representativa.
- **Não torna o WLOGP reproduzível.** Nenhuma implementação disponível reproduz
  o dos autores, e o OpenBabel 3.1.0 foi reconferido aqui nas 15: continua
  distante (gabapentina 2,07 contra −1,370 da tabela; apricitabina −0,01 contra
  5,340). É o que `docs/admet_research.md` já registra — a mesma ferramenta que
  os autores usaram, mas não o mesmo código. O que a submissão acrescenta é que
  nem o **serviço dos próprios autores** reproduz a tabela deles em metade
  destas moléculas, o que empurra a explicação para a versão e não para a
  ferramenta. Decidir entre as duas exigiria o suplementar, que não está no
  repositório.
- **A TPSA tem uma cauda que a mediana esconde.** `docs/admet_research.md` diz o
  número certo — 0,03 Å² de diferença na mediana em HIA, 0,00 em BBB — e a
  conclusão certa, que substituir só a TPSA não muda contagem publicada nenhuma;
  as duas coisas foram reconferidas aqui. O que o resumo "concorda em
  praticamente todas", do comentário do escopo 2, deixa de fora é a cauda:
  **93 de 660 em HIA e 9 de 260 em BBB** diferem em mais de 0,5 Å² — 14% e 3,5%.
  São diferenças de implementação, não de extração (a azitromicina vai de 164,63
  para 180,08; a zidovudina, de 120,53 para 134,63). Não muda a conclusão, mas
  muda quanto se pode confiar na TPSA de uma molécula específica.
- **O conjunto de referência não está corrompido.** Foi a primeira hipótese para
  os seis WLOGP discordantes, e ela não se sustenta: as contagens publicadas
  saem exatas do `reference.json` (HIA 547/67/26/20, BBB 151/82/22/5), e a
  verificação da gabapentina mostra que o valor dele é o necessário para isso.
  Os valores são os dos autores.

## 8. O que muda no projeto

Nada no código. O rótulo em vigor — contornos de Daina–Zoete avaliados com
descritores RDKit, com a degradação medida ao lado — continua sendo a descrição
correta, e esta submissão reforça por que ele é assim: a geometria responde pelo
serviço quando recebe o descritor dele, e o descritor é o que não temos.

O que muda é o que se pode afirmar:

1. A reconstrução do contorno está validada por uma segunda via, independente
   das contagens.
2. O custo da substituição de descritores tem agora uma medida contra o serviço
   de referência, e não só contra a tabela: 8 de 30 classificações.
3. O gabarito de 2016 e o serviço de hoje **não são a mesma coisa**, e quem
   comparar com o SwissADME daqui em diante precisa dizer com qual dos dois.
