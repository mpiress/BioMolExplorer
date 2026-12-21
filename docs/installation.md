# Instalação e configuração do BioMolExplorer

> Sincronização com o código: 15/12/2026. Consulte a [referência do código atual](current_reference.md) para parâmetros registrados, padrões, compatibilidade e comportamentos não oferecidos. O texto descreve o checkout, não comprova instalação ou aceitação global da release.


[Documentação](README.md) · Português · [English](en/installation.md)

Siga esta ordem: baixar o projeto → instalar as ferramentas externas → preparar o ambiente Conda → configurar e verificar os executáveis → iniciar o BioMolExplorer. Os exemplos de terminal deste guia usam Linux e Bash, ambiente de execução do backend atual. Instale previamente Git e Anaconda ou Miniconda.

**Antes de iniciar a aplicação, instale e configure UCSF Chimera 1.17 e DOCK6 6.11 no computador que executará os cálculos.** Instalar o pacote Python ou a interface não instala essas duas ferramentas. A interface pode abrir mesmo sem elas, mas etapas de preparação, redocking e docking que dependem delas falharão durante a execução.

### Instalação rápida

Para quem já tem Conda, Chimera 1.17 e DOCK6 6.11 instalados. Cada etapa está detalhada nas seções seguintes.

```bash
git clone https://github.com/mpiress/BioMolExplorer.git
cd BioMolExplorer
conda env create -f requirements.yml
conda activate BioMolExplorer
python -m pip install -e '.[ui]'
biomolexplorer-check
biomolexplorer-ui --web --language pt
```

`biomolexplorer-check` confere o ambiente e as ferramentas externas e diz, item por item, o que falta e como corrigir. Só inicie a interface quando o resumo mostrar **pronto** para os protocolos que você vai usar.

## 1. Baixar o projeto do GitHub

Abra o [repositório oficial do BioMolExplorer](https://github.com/mpiress/BioMolExplorer). Com Git instalado, escolha a pasta onde deseja manter o código e execute:

```bash
git clone https://github.com/mpiress/BioMolExplorer.git
cd BioMolExplorer
```

Se preferir baixar sem Git, no repositório clique em **Code → Download ZIP**, extraia o arquivo e abra um terminal dentro da pasta extraída, normalmente `BioMolExplorer-master`. Execute os próximos comandos nessa pasta, que deve conter `requirements.yml` e `pyproject.toml`; não use a pasta `src` nem execute comandos dentro do ZIP.

A pasta do código é diferente da pasta de cada projeto de pesquisa. Você escolherá a pasta que recebe entradas e resultados ao criar um projeto na interface.

## 2. Instalar as ferramentas externas obrigatórias

| Ferramenta | Versão exigida neste guia | Uso no BioMolExplorer | Obtenção e instalação |
| --- | --- | --- | --- |
| UCSF Chimera | 1.17 | Preparação ativa de receptores e ligantes | [Downloads de versões anteriores da UCSF](https://www.cgl.ucsf.edu/chimera/olddownload.html) e [instruções de instalação](https://www.cgl.ucsf.edu/chimera/download.html) |
| DOCK6 | 6.11 | Docking, refinamento e cálculo de scores, com seus programas auxiliares | [Página oficial DOCK 6](https://dock.compbio.ucsf.edu/DOCK_6/index.htm), [notas da versão 6.11](https://dock.compbio.ucsf.edu/DOCK_6/new_in_6.11.txt) e manual incluído na distribuição |

Somente estas duas ferramentas são instaladas fora do Conda. Open Babel, AutoDock Vina e Poppler já fazem parte do ambiente criado na etapa 3. Não é necessário ambiente AmberTools separado. Use o Chimera clássico: o ChimeraX não interpreta os scripts Chimera.

Instale o Chimera com o instalador adequado ao sistema; os utilitários de carga que acompanham o Chimera (`antechamber`, `parmchk2`) também são usados. O DOCK6 é distribuído mediante licença e compilado a partir do código-fonte: siga as instruções da distribuição 6.11 (`cd install`, `./configure gnu`, `make install`) e mantenha a instalação completa, incluindo `bin/` e `parameters/`. Para o **Amber Score**, compile também os programas AMBER da distribuição (`prepare_amber.pl`, `amberize_*`, `tleap`, `antechamber`, `parmchk`); o Perl do sistema executa `prepare_amber.pl`. Execute os testes fornecidos pelo DOCK6 conforme seu manual.

A superfície molecular é calculada nativamente em Python com NumPy e SciPy. Não é necessário instalar DMS; consulte o [porte e sua validação](dms_migration.md).

As ferramentas exigidas pelo protocolo devem estar disponíveis no computador dos workers, inclusive em implantação web. Chimera é exigido pelos protocolos ativos de preparação; recuperação, descritores e grafos não o exigem.

## 3. Criar o ambiente científico e instalar a interface

Na raiz do código baixado:

```bash
conda env create -f requirements.yml
conda activate BioMolExplorer
python -m pip install -e '.[ui]'
```

Execute uma linha por vez e aguarde terminar sem erro antes de continuar. A criação do ambiente baixa cerca de 3,5 GB e leva alguns minutos. O comando `pip install` é obrigatório: instalar as bibliotecas pelo Conda não registra os comandos `biomolexplorer-ui` e `biomolexplorer-check`. A opção `-e` mantém a instalação ligada à pasta do código; não a remova nem a mova depois. `.[ui]` inclui a interface web e desktop.

Se o ambiente já existe, atualize-o com `conda env update -f requirements.yml --prune` e depois ative-o. Repita `python -m pip install -e '.[ui]'`. O ambiente inclui Open Babel, Vina e a interface; ele não substitui Chimera e DOCK6, que continuam instalações externas. O `requirements.yml` fixa versões exatas (por exemplo, NumPy 1.26.4 e pandas 2.1.4) para impedir que extras de aprendizado de máquina alterem silenciosamente o worker científico; somente `meeko` e `gemmi` aceitam uma faixa. O pacote requer Python 3.12.

### Instalação reproduzível com lock (opcional)

O `requirements.yml` fixa as versões principais, mas o Conda ainda escolhe as dependências indiretas no momento da instalação. Para reproduzir exatamente o ambiente validado, com os mesmos 269 pacotes, use os arquivos de `locks/`, gerados para Linux x86-64:

```bash
conda create -n BioMolExplorer --file locks/linux-64.conda.lock
conda activate BioMolExplorer
python -m pip install --no-deps -r locks/linux-64.pip.lock
python -m pip install -e '.[ui]'
```

Use esse caminho no lugar do `conda env create`, não depois dele. O lock do Conda lista cada pacote com URL e SHA256 e é instalado sem resolver dependências; o lock do pip fixa as versões exatas dos pacotes PyPI. Ele serve para outro computador Linux x86-64 e para reproduzir um estudo; em outra plataforma, use o `requirements.yml`.

Mantenedores: depois de alterar o `requirements.yml`, regenere o lock a partir de um ambiente limpo, sem o BioMolExplorer instalado, e faça o commit junto. O teste `tests/test_environment_lock.py` falha enquanto o lock não corresponder ao `requirements.yml`.

```bash
conda env create -p /tmp/biomol-lock -f requirements.yml
python scripts/lock_environment.py /tmp/biomol-lock
```

## 4. Configurar caminhos e conferir a instalação

Com o ambiente Conda ativo, rode o verificador:

```bash
biomolexplorer-check
```

Ele confere o Python, os pacotes do `requirements.yml` e as ferramentas externas, e termina com um resumo de quais protocolos estão prontos. Cada item marcado como **FALTA** ou **AVISO** vem com a correção sugerida. O código de saída é `0` quando tudo está pronto, `1` quando o próprio ambiente Python precisa de correção e `2` quando o ambiente funciona, mas algum protocolo estrutural (Chimera, DOCK6 ou Amber Score) ainda não pode rodar. Recuperação, descritores, fingerprints, similaridade, grafos e ADMET local não dependem de Chimera nem de DOCK6.

**Chimera** precisa estar no `PATH`. O instalador costuma oferecer um atalho em `/usr/local/bin`, que basta. Se não o criou, acrescente a pasta `bin/` do Chimera **ao fim** do `PATH`:

```bash
export PATH="$PATH:/caminho/para/chimera-1.17/bin"
```

A ordem importa: essa pasta contém `python` e `pip` do Python 2.7 embutido no Chimera. Se ela vier antes do ambiente Conda, `python -m pip ...` e `python -m biomolexplorer ...` passam a usar o Python do Chimera. O `biomolexplorer-check` avisa quando isso acontece.

**DOCK6** é localizado automaticamente, nesta ordem: opção `--dock6-path`, variável `BIOMOL_DOCK6_ROOT`, executável `dock6` no `PATH` e as pastas `~/progs/dock6`, `~/dock6`, `/opt/dock6` e `/usr/local/dock6`. Se o DOCK6 estiver em outro lugar, defina a raiz da instalação, a pasta que contém `bin/` e `parameters/`, e não apenas o executável ou a pasta `bin/`:

```bash
export BIOMOL_DOCK6_ROOT="/caminho/para/dock6-6.11"
```

O mesmo terminal deve iniciar a aplicação para que os workers herdem essas variáveis. Para mantê-las entre sessões, inclua os exports com os caminhos reais no `~/.bashrc` e abra um novo terminal. Rode `biomolexplorer-check` de novo depois de cada ajuste.

**Não execute um protocolo enquanto o resumo o mostrar como indisponível.** O verificador confere a presença das ferramentas, a versão do Chimera (1.17) e a do DOCK6 (6.11), mas não valida o funcionamento científico do protocolo. Faça uma execução com um caso de referência antes de iniciar seu estudo.

## 5. Iniciar a aplicação configurada

Ainda no mesmo terminal, com o ambiente ativo e as verificações concluídas:

```bash
biomolexplorer-ui --web --language pt
```

Abra `http://127.0.0.1:8550`. Acrescente `--dock6-path /caminho/para/dock6-6.11` somente se o verificador não tiver encontrado o DOCK6 sozinho. Para desktop, omita `--web`. Para servir sem abrir um navegador automaticamente, use `--web --no-browser`. Se selecionar outro interpretador com `--worker-python`, prepare também esse ambiente científico e garanta que os workers tenham acesso às ferramentas externas.

Para acessar de outro dispositivo na mesma rede, use `biomolexplorer-ui --web-server --no-browser --port 8550` e abra `http://IP_DA_MAQUINA:8550`. Talvez seja necessário liberar a porta TCP 8550 no firewall. Esse servidor usa HTTP sem criptografia; utilize uma rede confiável e não o publique diretamente na internet.

### Opções de inicialização

| Opção | Efeito |
| --- | --- |
| `--data-dir CAMINHO` | Workspace (banco, contas e pastas padrão dos projetos); padrão `~/.local/share/biomolexplorer` |
| `--web` | Serve a interface no navegador apenas nesta máquina (`127.0.0.1`) |
| `--web-server` | Serve a interface para a rede local (`0.0.0.0`) |
| `--no-browser` | Não abre o navegador automaticamente no modo web |
| `--host ENDEREÇO` | Endereço de escuta explícito; substitui o padrão de `--web` ou `--web-server` |
| `--port N` | Porta HTTP; padrão `8550` |
| `--language pt` ou `en` | Idioma inicial; pode ser trocado na tela de entrada |
| `--worker-python CAMINHO` | Interpretador usado pelos workers científicos |
| `--dock6-path CAMINHO` | Raiz da instalação DOCK6 6.11; opcional quando o DOCK6 é localizado automaticamente (etapa 4) |
| `--gnina-path CAMINHO` | Executável do GNINA, ou a pasta que o contém; motor opcional, veja a seção abaixo |
| `--log-dir CAMINHO` | Diretório central dos logs da interface e dos workers |

## Recuperação de senha por e-mail

A opção **Esqueceu a senha?** envia um código de 8 dígitos por SMTP. Defina a conta de envio no ambiente do processo antes de iniciar a interface; as credenciais nunca são gravadas no banco do workspace nem no repositório:

```bash
export BIOMOL_SMTP_HOST="smtp.exemplo.org"
export BIOMOL_SMTP_PORT="587"
export BIOMOL_SMTP_SECURITY="starttls"   # starttls, ssl ou plain
export BIOMOL_SMTP_USERNAME="remetente@exemplo.org"
export BIOMOL_SMTP_PASSWORD="use-um-segredo-ou-senha-de-aplicativo"
export BIOMOL_SMTP_FROM="BioMolExplorer <remetente@exemplo.org>"
biomolexplorer-ui --web --language pt
```

| Variável | Obrigatória | Observação |
| --- | --- | --- |
| `BIOMOL_SMTP_HOST` | sim | Servidor SMTP |
| `BIOMOL_SMTP_FROM` | sim, salvo se houver usuário | Remetente; usa `BIOMOL_SMTP_USERNAME` quando omitido |
| `BIOMOL_SMTP_SECURITY` | não | `starttls` (padrão), `ssl` ou `plain` |
| `BIOMOL_SMTP_PORT` | não | `465` com `ssl`, `587` nos demais casos |
| `BIOMOL_SMTP_USERNAME` e `BIOMOL_SMTP_PASSWORD` | em conjunto | Omita os dois para um relay sem autenticação |
| `BIOMOL_PASSWORD_RESET_DELIVERY` | não | `smtp` (padrão) ou `log`, modo apenas de desenvolvimento que escreve o código no log e o mostra na tela em vez de enviá-lo |

Sem configuração válida, o cartão de recuperação permanece na etapa do e-mail e informa a falha. O fluxo do usuário está no [manual](user_manual.md#recuperar-a-senha).

Continue no [manual do usuário](user_manual.md) para criar uma conta, selecionar a pasta de um projeto e configurar o pipeline. Para execução por CLI e parâmetros técnicos, consulte [uso do backend](backend_usage.md).

## Verificações antes da execução

O redocking com preparação verifica Chimera, Open Babel e Vina. Com entradas já preparadas, somente Vina é exigido. Configurações antigas automáticas/Python passam a utilizar Chimera.

**Preparar para docking** usa Chimera para receptores, ligantes, cargas `gas`/`am1` e minimização. Open Babel converte os formatos de Vina e DOCK6. Não é necessário configurar um ambiente AmberTools nesses blocos. Consulte [preparação molecular](molecular_preparation.md).

**Amber Score · DOCK6** requer instalação completa do DOCK6 **6.11**, incluindo seus helpers AMBER e biblioteca de parâmetros. Não usa ambiente AmberTools separado, sander ou cpptraj. Consulte a seção Amber Score nativo no [manual](user_manual.md).

Consulte [Configuração do redocking](redocking_configuration.md) para seleção de pares, cofatores, entradas preparadas, diagnóstico e resultados.

## Motor GNINA opcional

O GNINA é o terceiro motor de docking e é **opcional em toda a plataforma**: uma máquina sem ele executa todos os protocolos existentes, e o verificador o reporta como ausente sem bloquear nada. Instale-o apenas se a campanha for usar os blocos *Docking com GNINA* ou *Reavaliar poses com GNINA*.

A instalação não é feita por pip nem pelo `requirements.yml`, porque o motor depende de bibliotecas que a plataforma não gerencia. Há um instalador que cuida disso:

```bash
# 1. Esta máquina aguenta o binário publicado?
python scripts/setup_gnina.py --check

# 2. Se aguentar, instalar
python scripts/setup_gnina.py
```

O `--check` responde sim ou não **com o motivo**, e sai com status 1 quando a resposta é não. Os requisitos vêm do único binário que o projeto publica, `gnina.cuda12.8.static`: Linux em x86_64, driver NVIDIA que fale CUDA 12.8 ou mais novo, e cerca de 8 GB livres. **Não existe binário publicado para CPU**, então uma máquina sem GPU NVIDIA é incompatível com este caminho — o que não a impede de rodar todo o resto da plataforma.

O instalador baixa o binário do release, **confere o `sha256` contra o que o projeto publica** e recusa o arquivo se não bater, instala as bibliotecas de CUDA e cuDNN num ambiente conda próprio — nunca no ambiente científico, onde uma troca dessas mudaria a assinatura de runtime de todas as operações — e grava o caminho dessas bibliotecas dentro do executável, para que ele rode sem `LD_LIBRARY_PATH`. Essa última etapa altera os bytes do arquivo, então o digest do binário instalado nunca é igual ao publicado; o manifesto `~/progs/gnina/build/bin/.gnina-install.json` guarda os dois, a versão e a data.

Um detalhe que o instalador declara na saída e vale repetir: **`--version` responder não prova que a rede neural funciona.** O cuDNN carrega suas partes sob demanda, então só um escore real as exercita. Depois de instalar, rode `biomolexplorer-check` e pontue uma pose antes de confiar uma campanha ao motor.

Quem prefere compilar o GNINA por conta própria, seguindo [github.com/gnina/gnina](https://github.com/gnina/gnina), continua atendido: a plataforma não exige que o motor tenha vindo do instalador. Em qualquer dos casos, aponte o executável de uma destas formas, nesta ordem de precedência:

```bash
# 1. Na inicialização, valendo para todos os projetos deste servidor
biomolexplorer-ui --web --gnina-path ~/progs/gnina/build/bin/gnina

# 2. Por variável de ambiente
export BIOMOL_GNINA_PATH=~/progs/gnina/build/bin/gnina

# 3. Conferir o que esta máquina encontraria, antes de subir a interface
biomolexplorer-check --gnina-path ~/progs/gnina/build/bin/gnina
```

Sem nenhuma das três, a plataforma procura `gnina` no `PATH` do worker e nas pastas de compilação usuais (`~/progs/gnina/build/bin`, `~/progs/gnina`, `~/gnina`). As duas primeiras formas aceitam o executável ou a pasta que o contém. Um caminho configurado e ausente não é trocado em silêncio por outro: o verificador avisa, em vez de rodar um binário diferente do que foi pedido.

**Sem motor instalado, os dois blocos do GNINA ficam fechados na interface.** Eles continuam visíveis na biblioteca, com cadeado, e explicam no tooltip por que estão assim e como instalar — um bloco que simplesmente sumisse não ensinaria a ninguém que o motor existe. Não é possível arrastá-los nem adicioná-los, e o modelo *Três motores → consenso* deixa de ser oferecido, inteiro: um consenso de três motores com dois motores é outro experimento, e renomeá-lo sozinho seria decidir pelo leitor. Um pipeline **já salvo** com blocos do GNINA continua abrindo normalmente — o porteiro impede incluir, nunca reescreve o que já existe.

O caminho do GNINA é **configuração do administrador**: no formulário dos blocos ele aparece somente leitura, com a versão detectada ao lado, e um projeto não pode nomear o executável que o servidor vai rodar. A GPU é opcional nos dois sentidos — sem GPU, ou com a opção desmarcada, os blocos rodam em CPU e o resultado registra isso. Consulte os [motores de docking](docking_engines.md) para modos de execução, métricas, consenso híbrido e limites de interpretação.

## Preditor ADMET-AI opcional

O backend **RDKit local** funciona com o ambiente científico principal. Para escolher **ADMET-AI**, instale também o preditor no computador do worker. Ele permanece deliberadamente em um ambiente isolado para não substituir pandas, RDKit, NumPy ou outras dependências do docking.

Na raiz do repositório, usando Python 3.12 compatível:

```bash
python scripts/setup_admet_ai.py
```

O script cria `.admet-env`, instala PyTorch CPU e `admet-ai==2.0.1`, realiza uma inferência e grava `.ready` após sucesso. A instalação requer acesso às distribuições e modelos. O worker descobre esse ambiente local automaticamente. Para instalar em outra pasta:

```bash
python scripts/setup_admet_ai.py --directory /caminho/para/admet-env
export BIOMOL_ADMET_PYTHON="/caminho/para/admet-env/bin/python"
```

Inicie a aplicação no terminal que contém esse export, para o worker herdar a configuração. A variável identifica o Python do preditor, independentemente de `--worker-python`. Na migração para outro computador, recrie o ambiente e atualize caminhos; exportar um projeto não instala bibliotecas científicas.

Se aparecer **ADMET-AI is not installed in the worker environment**, confira o estado mostrado na configuração ADMET, o caminho, a instalação e o acesso do worker aos modelos. Reinicie a aplicação após configurar o ambiente. Como alternativa, selecione explicitamente **RDKit local**; isso fornece descritores, estimativas e regras locais, sem os endpoints `ML_`. Não há substituição silenciosa de modelos. Use o ambiente isolado descrito acima.

Consulte [ADMET por hipótese](admet_research.md) para unidades, perfis, alertas, arquivos e limites dos modelos.


## Reabrir a aplicação e resolver erros comuns

Em um novo terminal, execute `conda activate BioMolExplorer`, reaplique os exports da etapa 4 se não os salvou no `~/.bashrc` e execute o comando da etapa 5. Não é necessário reinstalar a cada abertura. Se algo deixar de funcionar, rode `biomolexplorer-check` antes de investigar.

| Mensagem ou situação | Como resolver |
| --- | --- |
| `conda: command not found` | Instale Miniconda/Anaconda e abra um novo terminal Bash. Se necessário, inicialize Bash conforme as instruções do instalador. |
| `CondaError: Run conda init before conda activate` | Execute `conda init bash`, feche o terminal e abra outro. |
| `biomolexplorer-ui: command not found` ou `biomolexplorer-check: command not found` | Ative `BioMolExplorer`, volte à pasta com `pyproject.toml` e repita `python -m pip install -e '.[ui]'`. Confira `python -m pip --version` e `command -v biomolexplorer-ui`: ambos devem apontar para o ambiente ativo. |
| `biomolexplorer-check` mostra **FALTA** em Chimera ou DOCK6 | Siga a correção impressa abaixo do item. Em geral, falta pôr a pasta `bin/` do Chimera no `PATH` ou definir `BIOMOL_DOCK6_ROOT` (etapa 4). |
| `biomolexplorer-check` mostra **AVISO** de versão de pacote | O ambiente foi criado com outro `requirements.yml`. Rode `conda env update -f requirements.yml --prune`. |
| `pyproject.toml` não encontrado | Entre na pasta extraída/clonada do código, não em `src`. |
| Erro na instalação ou em `pip check` | Pare e registre a mensagem completa. Não use `sudo pip` nem instale no Python do sistema. Em ambientes antigos, prefira criar um novo com `conda env create -n BioMolExplorer-clean -f requirements.yml` e ativá-lo antes da instalação editável. |
| Interface desktop não abre | Tente o modo `--web --no-browser` e abra o endereço mostrado no terminal. |

## Escopo e ambiente científico

O caminho recomendado usa `requirements.yml` para as dependências científicas e `python -m pip install -e '.[ui]'` para registrar o aplicativo. Chimera, DOCK6 e Conda são ferramentas externas, não dependências pip. O extra `ui` sozinho não instala o ambiente científico completo. ADMET-AI permanece opcional e isolado; não instale `.[admet-ml]` no ambiente de docking.

Este guia usa Linux/Bash e Python 3.12. O lock em `locks/` reproduz o ambiente validado em Linux x86-64. Uma instalação limpa, com ou sem lock, requer rede e disponibilidade dos pacotes declarados. `pip check` verifica metadados Python, não executa os protocolos científicos. Valide as ferramentas externas e um caso de referência antes de usar os resultados em pesquisa.

## Suporte estrutural AMBER nativo

O Amber Score inclui saneamento independente do alvo, 32 modelos ff03/PTM, parâmetros baseados no CCD para componentes orgânicos isolados e compatibilidade de torções DOCK6 em cópia local quando necessária. A instalação original DOCK6 é preservada. `residue_parameter_policy` usa `auto_curated` por padrão; `native_ff94` e `ff03_ffptm` são alternativas. Compiladores/make/flex/zlib e a licença não comercial **CC BY-NC 4.0** dos dados PTM são distintos da licença MIT do código. PTMs covalentes desconhecidos e metais não suportados exigem parâmetros validados. Consulte o [suporte estrutural](amber_score_structural_support.md) para estados químicos, cache, limites e reprodução.
