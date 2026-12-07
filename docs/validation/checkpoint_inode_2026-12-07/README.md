# A correção nº 2 da #40, no momento certo — 07/12/2026

A segunda correção do [inventário de raízes de cache](../cache_roots_inventory_2026-12-05/README.md)
— "o store de checkpoints publica por link rígido quando a origem está no mesmo
sistema de arquivos" — foi implementada, medida e **revertida** em 06/12/2026. A
emenda daquele documento registra por quê e o que uma versão funcional custaria.
Esta é a versão funcional, e ela custa menos do que aquela estimativa dizia,
porque liga em outro ponto.

## Medida principal

| Medida | Valor |
| --- | ---: |
| Conteúdos do store de checkpoints também na árvore exportada, em dois inodes | **22 de 22** |
| Bytes duplicados | **33.826.911 B**, 28.572.688 deles numa única grade |
| Bytes que o empréstimo recupera | **33.826.911 B**, ao byte |
| Inodes que deixam de existir | **22** |
| Custo em tempo, adotando 152 arquivos | 1,36 s → **1,58 s** |
| Chaves de checkpoint invalidadas | **0** |

## O que a tentativa revertida ensinou

A primeira tentativa ligava no **restore**: `CalculationCache.restore` ganhou um
modo compartilhado e `Dock6Checkpoints.restore_site` o pediu. Medido, não ligou
nenhum arquivo e devolveu 36 bytes em 107 MB. A causa: o DOCK6 trabalha num
diretório de runtime (`tempfile.mkdtemp` em `/tmp`) e exporta com `copytree`
antes de apagá-lo, então o link nasce no runtime e morre com ele. O único efeito
duradouro foi a grade exportada sair `-r--r--r--` — um resultado publicado que
ninguém pediu para congelar.

A conclusão daquela emenda era que a duplicação que persiste é entre o objeto do
store e a **cópia exportada**, e que ligar no lado da exportação exigiria editar
`caad/docking.py`, hasheado direto nas chaves do DOCK6 sem alias possível: a
troca seria 28,57 MB por execução contra recalcular todos os checkpoints DOCK6
do workspace.

**Ligar na exportação também é cedo.** A exportação copia a árvore inteira do
runtime: nesta validação, 152 arquivos e 95 conteúdos, dos quais só 22 estão no
store. Ligar ali congelaria arquivos que ninguém decidiu que são resultado —
exatamente o defeito que a primeira tentativa produziu, em escala maior.

## Onde ligar, então

Na **publicação**. É o momento em que o arquivo passa a ser um resultado, e em
que a [ADR-013](../../adr/0013-published-result-management.md) já o torna
somente-leitura. `ContentStore.adopt` passou a aceitar *stores doadores*: quando
nada no store do projeto guarda aquele conteúdo e um doador guarda, a adoção
**empresta o inode** do doador em vez de criar uma segunda cópia dele. O
resultado publicado, o objeto do cache e o objeto do projeto ficam sendo um
inode com três nomes.

- `ArtifactManager` carrega os doadores e os repassa à adoção.
- `artifact_manager.checkpoint_stores` resolve as raízes **do mesmo jeito que
  `jobs.py` as entrega ao job**: o cache de cálculo ao lado da preparação de
  ligante e o store de receptor do diretório de cache. Uma raiz que não existe
  simplesmente não é oferecida.
- `pipeline._adopt_published` as resolve a partir do mesmo `cache_dir` com que
  monta o `AppConfig` do run.

Recusar é sempre seguro: doador ausente, não verificável ou em outro dispositivo
é ignorado e o store cria o seu próprio objeto. A única coisa que **não** é
recusada em silêncio é uma divergência de conteúdo, porque o arquivo do chamador
está a ponto de ser substituído — os dois lados são conferidos antes.

E o empréstimo acontece **depois** do contrato de conteúdo e antes de o objeto
existir, para que um resultado recusado nunca seja reescrito.

## O custo que desapareceu

Nenhum arquivo de chave crua foi tocado. Das identidades de processamento,
**15 se moveram e todas as 15 carregam alias auditado**
(`audit_2026_12_07_issue_40_checkpoint_inode`): o digest de implementação e 14
operações. O `raw_keyed` do `tests/fixtures/processing_identity.json` não mudou
em nenhuma entrada.

Ou seja: a troca que a emenda de 06/12 descrevia — 28,57 MB por execução contra
recalcular todos os checkpoints DOCK6 — **não é a troca**. Ligando na
publicação, os 33,83 MB vêm sem invalidar um checkpoint só.

## A medida, em duas pontas

### A duplicação continua inteira sem a mudança

Validação DOCK6 `denovo` real, com Chimera, obabel e os binários do DOCK6,
inteiramente no diretório temporário:

| Medida | Valor |
| --- | ---: |
| Store de checkpoints | 22 objetos, 33.826.911 B |
| Árvore exportada | 152 arquivos, 95 conteúdos, 74.161.109 B |
| Conteúdos nos dois, **mesmo inode** | 0 |
| Conteúdos nos dois, **dois inodes** | **22, 33.826.911 B** |
| Mesmo sistema de arquivos | sim |
| Modos na exportação | 52× `0600`, 97× `0664`, 3× `0644` |

### O que o empréstimo recupera

Dois braços sobre **cópias independentes** da mesma execução real, com a
publicação adotando a árvore exportada — sem doadores e com o store de
checkpoints oferecido como um:

| | Sem doadores | Com doadores |
| --- | ---: | ---: |
| Antes | 108.110.335 B, 212 inodes | 108.110.335 B, 212 inodes |
| Depois | 69.333.954 B, 155 inodes | **35.507.043 B, 133 inodes** |
| Bytes liberados | 38.776.381 B | **72.603.292 B** |
| Arquivos adotados / recusados | 152 / 0 | 152 / 0 |
| Tempo | 1,36 s | 1,58 s |

A diferença entre os braços é **33.826.911 B e 22 inodes** — igual, ao byte, à
duplicação medida acima. A deduplicação da adoção sozinha já devolvia
38.776.381 B (os repetidos dentro da própria exportação); o empréstimo devolve
os 33.826.911 B restantes, e o total cai de 108,1 MB para 35,5 MB, 67,2% menos.

## Os motores, e um escore que oscila

Três validações completas, com os mesmos pares: a primeira antes da mudança, a
segunda e a terceira depois e **idênticas em código**.

| Conjunto | Execução 1 (antes) | Execução 2 | Execução 3 |
| --- | --- | --- | --- |
| `dock6_independent` REF | −39,239212 | −39,239243 | −39,239243 |
| `dock6_to_vina` ETHANOL | −2,666 | **−2,683** | **−2,666** |
| `vina_independent` | −2,682 / −6,388 | idem | idem |
| `vina_to_dock6` | −12,665702 / −33,669125 | idem | idem |

A execução 3 tem o mesmo código da 2 e devolveu `−2,666`, como a 1. O valor
oscila entre execuções do **mesmo** código, nas últimas decimais, e não
acompanha a mudança. Isso é consistente com o que a #59 mediu: a preparação não
é reproduzível byte a byte, e os arquivos que alimentam esses escores vêm dela.

Além disso, o empréstimo **não é alcançável** nesse arranjo: `validate_docking.py`
não publica nada, e nem ele nem os wrappers constroem um `ArtifactManager`. O
caminho novo não foi executado em nenhuma das três — o censo de modos
(52/97/3) e a contagem de objetos, arquivos e conteúdos são idênticos antes e
depois, como se espera.

Evidência: [dock6_measurement.json](dock6_measurement.json).

## Um teste que a mudança obrigou a corrigir

`test_equivalent_blocks_reference_prior_files_and_tamper_invalidates` escrevia
direto sobre um resultado publicado para simular uma alteração externa. Como a
adoção roda depois de o estado do run ficar visível, se aquela escrita cai antes
ou depois do `chmod` é uma corrida — ele a vinha ganhando. Passou a destravar o
arquivo primeiro, que é o que um ator externo faz, como os outros quatro testes
de adulteração já fazem desde a #59.

## O que isso fecha da #40, e o que não fecha

Fecha a segunda das três correções, a única que estava em aberto. As outras duas
estão implementadas e medidas (`input_views` em 06/12, a entrada de receptor em
05/12).

**Não** fecha a issue. O critério de aceite nº 3 pede uma remoção de raiz em dois
passos, e nenhuma raiz foi removida — o que o inventário justifica: a redundância
medida é estrutural, não passivo de bytes no workspace do usuário, e remover
qualquer raiz custaria recomputação sem devolver espaço. Continuam em aberto as
duas decisões que o inventário separou porque mudam **onde a chave procura**, não
só onde os bytes ficam: os dois fallbacks por saída e absorver o
`molecular_cache` pelo `calculation_cache`.
