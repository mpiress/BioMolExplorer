# Installing and configuring BioMolExplorer

> Source synchronization: 2026-12-15. See [current source reference](current_reference.md) for exact registered parameters, defaults, compatibility and unsupported behaviors. This describes the checkout, not an installation or global release acceptance.


[Documentation](../README.md) · English · [Português](../installation.md)

Follow this order: download the project → install the external tools → prepare the Conda environment → configure and check the executables → start BioMolExplorer. Terminal examples use Linux and Bash, the current backend execution environment. Install Git and Anaconda or Miniconda beforehand.

**Before starting the application, install and configure UCSF Chimera 1.17 and DOCK6 6.11 on the computer that will run the calculations.** Installing the Python package or interface does not install these two tools. The interface may open without them, but preparation, redocking and docking stages that depend on them will fail during execution.

### Quick installation

For users who already have Conda, Chimera 1.17 and DOCK6 6.11 installed. Each step is detailed in the sections below.

```bash
git clone https://github.com/mpiress/BioMolExplorer.git
cd BioMolExplorer
conda env create -f requirements.yml
conda activate BioMolExplorer
python -m pip install -e '.[ui]'
biomolexplorer-check
biomolexplorer-ui --web --language en
```

`biomolexplorer-check` inspects the environment and the external tools and reports, item by item, what is missing and how to fix it. Start the application only when its summary shows **ready** for the protocols you intend to use.

## 1. Download the project from GitHub

Open the [official BioMolExplorer repository](https://github.com/mpiress/BioMolExplorer). With Git installed, choose where to keep the source code and run:

```bash
git clone https://github.com/mpiress/BioMolExplorer.git
cd BioMolExplorer
```

To download without Git, click **Code → Download ZIP** in the repository, extract the archive and open a terminal inside the extracted folder, usually `BioMolExplorer-master`. Run subsequent commands there, where `requirements.yml` and `pyproject.toml` should be present; do not use the `src` folder or run commands inside the ZIP.

The source code folder is separate from each research project's folder. You will select where inputs and results are stored when creating a project in the interface.

## 2. Install the required external tools

| Tool | Version required by this guide | Use in BioMolExplorer | Download and installation |
| --- | --- | --- | --- |
| UCSF Chimera | 1.17 | Active receptor and ligand preparation | [Previous releases from UCSF](https://www.cgl.ucsf.edu/chimera/olddownload.html) and [installation instructions](https://www.cgl.ucsf.edu/chimera/download.html) |
| DOCK6 | 6.11 | Docking, refinement and scoring, with its accessory programs | [Official DOCK 6 page](https://dock.compbio.ucsf.edu/DOCK_6/index.htm), [6.11 release notes](https://dock.compbio.ucsf.edu/DOCK_6/new_in_6.11.txt) and the manual included in the distribution |

Only these two tools are installed outside Conda. Open Babel, AutoDock Vina and Poppler are already part of the environment created in step 3. No standalone AmberTools environment is required. Use classic Chimera: ChimeraX does not interpret Chimera scripts.

Install Chimera using the installer for your system; the charge utilities bundled with Chimera (`antechamber`, `parmchk2`) are used as well. DOCK6 is distributed under a license and built from source: follow the 6.11 distribution instructions (`cd install`, `./configure gnu`, `make install`) and retain the complete installation, including `bin/` and `parameters/`. For **Amber Score**, also build the distribution's AMBER programs (`prepare_amber.pl`, `amberize_*`, `tleap`, `antechamber`, `parmchk`); the system Perl runs `prepare_amber.pl`. Run the tests supplied by DOCK6 as described in its manual.

The molecular surface is computed natively in Python using NumPy and SciPy. No DMS installation is needed; see the [port and validation report](dms_migration.md).

Install the tools required by the selected protocol on the worker computer, including in web deployments. Chimera is required for preparation; other analysis branches do not require it.

## 3. Create the scientific environment and install the interface

From the downloaded source code root:

```bash
conda env create -f requirements.yml
conda activate BioMolExplorer
python -m pip install -e '.[ui]'
```

Run one line at a time and wait for it to finish without errors. Creating the environment downloads about 3.5 GB and takes a few minutes. The `pip install` command is required: installing libraries through Conda does not register the `biomolexplorer-ui` and `biomolexplorer-check` commands. The `-e` option links the installation to the source folder; do not move or delete it afterwards. `.[ui]` includes the web and desktop interface.

If the environment already exists, update it with `conda env update -f requirements.yml --prune`, then activate it. Repeat `python -m pip install -e '.[ui]'`. The environment includes Open Babel, Vina and the UI. It does not replace Chimera and DOCK6, which remain external installations. `requirements.yml` pins exact versions (for example NumPy 1.26.4 and pandas 2.1.4) so that machine-learning extras cannot silently replace the scientific worker stack; only `meeko` and `gemmi` accept a range. The package requires Python 3.12.

### Reproducible installation from the lock (optional)

`requirements.yml` pins the main versions, but Conda still picks the indirect dependencies at install time. To reproduce the validated environment exactly, with the same 269 packages, use the files in `locks/`, generated for Linux x86-64:

```bash
conda create -n BioMolExplorer --file locks/linux-64.conda.lock
conda activate BioMolExplorer
python -m pip install --no-deps -r locks/linux-64.pip.lock
python -m pip install -e '.[ui]'
```

Use this path instead of `conda env create`, not after it. The Conda lock lists every package with its URL and SHA256 and installs without a dependency solve; the pip lock pins the exact PyPI versions. It targets another Linux x86-64 computer and the reproduction of a study; on other platforms, use `requirements.yml`.

Maintainers: after changing `requirements.yml`, regenerate the lock from a clean environment, without BioMolExplorer installed, and commit both together. `tests/test_environment_lock.py` fails while the lock does not match `requirements.yml`.

```bash
conda env create -p /tmp/biomol-lock -f requirements.yml
python scripts/lock_environment.py /tmp/biomol-lock
```

## 4. Configure paths and check the installation

With the Conda environment active, run the checker:

```bash
biomolexplorer-check
```

It checks Python, the `requirements.yml` packages and the external tools, and ends with a summary of which protocols are ready. Every item marked **MISSING** or **WARNING** comes with the suggested fix. The exit status is `0` when everything is ready, `1` when the Python environment itself needs fixing and `2` when the environment works but a structural protocol (Chimera, DOCK6 or Amber Score) cannot run yet. Retrieval, descriptors, fingerprints, similarity, graphs and local ADMET do not depend on Chimera or DOCK6.

**Chimera** must be on `PATH`. The installer usually offers a link in `/usr/local/bin`, which is enough. If you did not create it, append Chimera's `bin/` folder **to the end** of `PATH`:

```bash
export PATH="$PATH:/path/to/chimera-1.17/bin"
```

Order matters: that folder holds `python` and `pip` from the Python 2.7 bundled with Chimera. If it comes before the Conda environment, `python -m pip ...` and `python -m biomolexplorer ...` run Chimera's Python instead. `biomolexplorer-check` warns when this happens.

**DOCK6** is located automatically, in this order: the `--dock6-path` option, the `BIOMOL_DOCK6_ROOT` variable, a `dock6` executable on `PATH`, and the folders `~/progs/dock6`, `~/dock6`, `/opt/dock6` and `/usr/local/dock6`. If DOCK6 lives elsewhere, set the installation root, the folder containing `bin/` and `parameters/`, rather than only the executable or `bin/` folder:

```bash
export BIOMOL_DOCK6_ROOT="/path/to/dock6-6.11"
```

Start the application from the same terminal so workers inherit these variables. To keep them between sessions, add the exports with actual paths to `~/.bashrc` and open a new terminal. Run `biomolexplorer-check` again after each change.

**Do not execute a protocol while the summary shows it as unavailable.** The checker confirms the tools are present and checks the Chimera (1.17) and DOCK6 (6.11) versions, but it does not validate the protocol's scientific behavior. Run a reference case before starting your study.

## 5. Start the configured application

In the same terminal, with the environment active and checks completed:

```bash
biomolexplorer-ui --web --language en
```

Open `http://127.0.0.1:8550`. Add `--dock6-path /path/to/dock6-6.11` only if the checker did not find DOCK6 by itself. For desktop mode, omit `--web`. To serve without automatically opening a browser, use `--web --no-browser`. If you select another interpreter through `--worker-python`, prepare that scientific environment too and ensure workers can access the external tools.

For access from another device on the same network, use `biomolexplorer-ui --web-server --no-browser --port 8550` and open `http://MACHINE_IP:8550`. You may need to allow TCP port 8550 through the firewall. This server uses unencrypted HTTP; use it on a trusted network and do not publish it directly to the internet.

### Startup options

| Option | Effect |
| --- | --- |
| `--data-dir PATH` | Workspace (database, accounts and default project folders); default `~/.local/share/biomolexplorer` |
| `--web` | Serves the interface in the browser on this machine only (`127.0.0.1`) |
| `--web-server` | Serves the interface to the local network (`0.0.0.0`) |
| `--no-browser` | Does not open a browser automatically in web mode |
| `--host ADDRESS` | Explicit listening address; overrides the `--web` or `--web-server` default |
| `--port N` | HTTP port; default `8550` |
| `--language pt` or `en` | Initial language; it can be changed on the sign-in screen |
| `--worker-python PATH` | Interpreter used by the scientific workers |
| `--dock6-path PATH` | DOCK6 6.11 installation root; optional when DOCK6 is located automatically (step 4) |
| `--gnina-path PATH` | GNINA executable, or the folder holding it; optional engine, see the section below |
| `--log-dir PATH` | Central directory for interface and worker logs |

## Password-recovery email

**Forgot password?** sends an 8-digit code through SMTP. Configure the sending account in the process environment before starting the interface; credentials are never stored in the workspace database or in the repository:

```bash
export BIOMOL_SMTP_HOST="smtp.example.org"
export BIOMOL_SMTP_PORT="587"
export BIOMOL_SMTP_SECURITY="starttls"   # starttls, ssl or plain
export BIOMOL_SMTP_USERNAME="sender@example.org"
export BIOMOL_SMTP_PASSWORD="use-a-secret-or-app-password"
export BIOMOL_SMTP_FROM="BioMolExplorer <sender@example.org>"
biomolexplorer-ui --web --language en
```

| Variable | Required | Note |
| --- | --- | --- |
| `BIOMOL_SMTP_HOST` | yes | SMTP server |
| `BIOMOL_SMTP_FROM` | yes, unless a username is set | Sender; falls back to `BIOMOL_SMTP_USERNAME` |
| `BIOMOL_SMTP_SECURITY` | no | `starttls` (default), `ssl` or `plain` |
| `BIOMOL_SMTP_PORT` | no | `465` with `ssl`, `587` otherwise |
| `BIOMOL_SMTP_USERNAME` and `BIOMOL_SMTP_PASSWORD` | together | Omit both for an unauthenticated relay |
| `BIOMOL_PASSWORD_RESET_DELIVERY` | no | `smtp` (default) or `log`, a development-only mode that writes the code to the log and shows it on screen instead of sending it |

Without a valid configuration the recovery card stays at the email step and reports the failure. The user flow is in the [manual](user_manual.md#recover-your-password).

Continue with the [user manual](user_manual.md) to create an account, select a project folder and configure the pipeline. For CLI execution and technical parameters, see [backend usage](backend_usage.md).

## Checks before execution

Redocking with preparation checks Chimera, Open Babel and Vina. Prepared inputs require only Vina. Historical automatic/Python settings now use Chimera.

**Prepare for docking** uses Chimera for receptors, ligands, `gas`/`am1` charges and minimization. Open Babel converts Vina/DOCK6 formats. These blocks do not require an AmberTools environment. See [molecular preparation](molecular_preparation.md).

**Amber Score · DOCK6** requires a complete DOCK6 **6.11** installation, including its bundled AMBER helpers and parameter library. No standalone AmberTools environment, sander or cpptraj is used. Follow the native Amber Score section in the [manual](user_manual.md).

See [Redocking configuration](redocking_configuration.md) for pair selection, cofactors, prepared inputs, diagnosis and results.

## Optional GNINA engine

GNINA is the third docking engine and is **optional throughout the platform**: a machine without it runs every existing protocol, and the checker reports it as absent without blocking anything. Install it only if the campaign will use the *Dock with GNINA* or *Rescore poses with GNINA* blocks.

Installation is not handled by pip or by `requirements.yml`, because the engine depends on libraries this platform does not manage. An installer takes care of that:

```bash
# 1. Can this machine run the published build?
python scripts/setup_gnina.py --check

# 2. If it can, install it
python scripts/setup_gnina.py
```

`--check` answers yes or no **with the reason**, and exits with status 1 when the answer is no. The requirements come from the only binary the project publishes, `gnina.cuda12.8.static`: Linux on x86_64, an NVIDIA driver that speaks CUDA 12.8 or newer, and about 8 GB free. **There is no published CPU build**, so a machine without an NVIDIA GPU is incompatible with this route — which does not stop it from running everything else on the platform.

The installer downloads the release binary, **verifies its `sha256` against the one the project publishes** and refuses the file when it does not match, installs the CUDA and cuDNN libraries into a conda environment of their own — never into the scientific environment, where such a swap would change the runtime signature of every operation — and writes the path of those libraries into the executable, so it runs with no `LD_LIBRARY_PATH`. That last step changes the file's bytes, so the installed binary's digest is never equal to the published one; the manifest `~/progs/gnina/build/bin/.gnina-install.json` keeps both, the release and the date.

One detail the installer states in its output and that bears repeating: **`--version` answering does not prove the neural network works.** cuDNN loads its parts on demand, so only a real score exercises them. After installing, run `biomolexplorer-check` and score one pose before trusting a campaign to the engine.

If you would rather build GNINA yourself, following [github.com/gnina/gnina](https://github.com/gnina/gnina), that is still supported: the platform does not require the engine to have come from the installer. Either way, point the application at the executable in one of these ways, in this order of precedence:

```bash
# 1. At startup, for every project on this server
biomolexplorer-ui --web --gnina-path ~/progs/gnina/build/bin/gnina

# 2. Through an environment variable
export BIOMOL_GNINA_PATH=~/progs/gnina/build/bin/gnina

# 3. Check what this machine would find, before starting the interface
biomolexplorer-check --gnina-path ~/progs/gnina/build/bin/gnina
```

With none of the three, the platform looks for `gnina` on the worker's `PATH` and in the usual build folders (`~/progs/gnina/build/bin`, `~/progs/gnina`, `~/gnina`). The first two accept the executable or the folder holding it. A configured path that is absent is not silently swapped for another: the checker warns instead of running a different binary than the one requested.

**With no engine installed, the two GNINA blocks stay closed in the interface.** They remain visible in the library, with a padlock, and explain in the tooltip why they are closed and how to install — a block that simply vanished would teach nobody that the engine exists. They cannot be dragged or added, and the *Three engines → consensus* model is no longer offered, as a whole: a three-engine consensus with two engines is a different experiment, and renaming it unasked would be deciding for the reader. A pipeline **already saved** with GNINA blocks still opens normally — the gate stops inclusion, it never rewrites what is already there.

The GNINA path is an **administrator setting**: in the blocks' form it appears read-only, with the detected version beside it, and a project may not name the executable the server will run. The GPU is optional in both directions — without a GPU, or with the option unchecked, the blocks run on CPU and the result records that. See [docking engines](docking_engines.md) for execution modes, metrics, hybrid consensus and interpretation limits.

## Optional ADMET-AI predictor

The **Local RDKit** backend uses the main scientific environment. Selecting **ADMET-AI** also requires its predictor on the worker computer. It intentionally stays in an isolated environment so it cannot replace pandas, RDKit, NumPy or docking-worker dependencies.

From the repository root, with compatible Python 3.12:

```bash
python scripts/setup_admet_ai.py
```

The script creates `.admet-env`, installs CPU PyTorch and `admet-ai==2.0.1`, runs an inference and writes `.ready` only after success. Installation needs access to package distributions and models. Workers discover the repository-local environment automatically. To use another directory:

```bash
python scripts/setup_admet_ai.py --directory /path/to/admet-env
export BIOMOL_ADMET_PYTHON="/path/to/admet-env/bin/python"
```

Start the application from that terminal so workers inherit the setting. This variable selects the predictor Python independently of `--worker-python`. When moving computers, recreate the environment and update paths; exporting a project does not install scientific libraries.

For **ADMET-AI is not installed in the worker environment**, check the availability shown in ADMET settings, the interpreter path, installation and worker access to models. Restart after configuring the environment. Alternatively select **Local RDKit** explicitly: it provides local descriptors, estimates and rules without `ML_` endpoints. There is no silent model substitution. Use the isolated environment described above.

See [hypothesis-driven ADMET](admet_research.md) for units, profiles, alerts, outputs and model limits.


## Reopen the application and troubleshoot

In a new terminal, run `conda activate BioMolExplorer`, repeat the exports from step 4 if you did not save them in `~/.bashrc`, then run the command from step 5. Reinstallation is not needed each time. If something stops working, run `biomolexplorer-check` before investigating.

| Message or situation | Solution |
| --- | --- |
| `conda: command not found` | Install Miniconda/Anaconda and open a new Bash terminal. Initialize Bash following the installer instructions if needed. |
| `CondaError: Run conda init before conda activate` | Run `conda init bash`, close the terminal and open another one. |
| `biomolexplorer-ui: command not found` or `biomolexplorer-check: command not found` | Activate `BioMolExplorer`, return to the folder containing `pyproject.toml` and repeat `python -m pip install -e '.[ui]'`. Check `python -m pip --version` and `command -v biomolexplorer-ui`: both should point into the active environment. |
| `biomolexplorer-check` shows **MISSING** for Chimera or DOCK6 | Follow the fix printed below the item. Usually Chimera's `bin/` folder is not on `PATH` or `BIOMOL_DOCK6_ROOT` is not set (step 4). |
| `biomolexplorer-check` shows a package version **WARNING** | The environment was created from another `requirements.yml`. Run `conda env update -f requirements.yml --prune`. |
| Missing `pyproject.toml` | Enter the extracted/cloned source folder, rather than `src`. |
| Installation or `pip check` failure | Stop and record the full message. Do not use `sudo pip` or the system Python. For old environments, prefer a fresh one using `conda env create -n BioMolExplorer-clean -f requirements.yml`, then activate it before editable installation. |
| Desktop interface does not open | Try `--web --no-browser` and open the address shown in the terminal. |

## Scope and scientific environment

The recommended route uses `requirements.yml` for scientific dependencies and `python -m pip install -e '.[ui]'` to register the application. Chimera, DOCK6 and Conda are external tools, not pip dependencies. The `ui` extra alone does not install the full scientific environment. ADMET-AI remains optional and isolated; do not install `.[admet-ml]` in the docking environment.

This guide uses Linux/Bash and Python 3.12. The lock in `locks/` reproduces the validated environment on Linux x86-64. A clean installation, with or without the lock, requires network access and availability of the declared packages. `pip check` checks Python metadata, not scientific protocols. Validate external tools and a reference case before using results in research.

## Native AMBER structural support

Native Amber Score includes target-independent sanitation, 32 ff03/PTM models, CCD-backed isolated-organic-component parameters and execution-local DOCK6 torsion compatibility when required. It preserves the original DOCK6 installation. The default `residue_parameter_policy` is `auto_curated`; `native_ff94` and `ff03_ffptm` are alternatives. Compiler/make/flex/zlib requirements and the noncommercial **CC BY-NC 4.0** license of bundled PTM data are separate from the MIT code license. Unknown covalent PTMs and unsupported metals require validated parameters. See [structural support](amber_score_structural_support.md) for supported states, caches, limits and reproduction.
