"""Check that this Python environment and the external tools can run BioMolExplorer.

Run it with the environment's own Python, after ``pip install -e '.[ui]'``:
    biomolexplorer-check [--dock6-path PATH] [--language pt|en]

Exit status: 0 when everything is ready, 1 when the Python environment itself is
broken, 2 when the environment works but some structural protocols cannot run.
"""
import argparse
from dataclasses import dataclass
import importlib.metadata as metadata
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

from .docking_tools import AMBER_SCORE_TOOLS, DOCK6_DOCKING_TOOLS, DOCK6_PARAMETER_FILE, dock6_root
from .paths import SOURCE_ROOT

OK, ERROR, WARN, INFO = 'ok', 'error', 'warn', 'info'
GROUPS = ('core', 'prep', 'dock6', 'amber', 'optional')
# Conda packages that are not Python distributions; they are checked as executables instead.
NON_PYTHON = {'python', 'c-compiler', 'cxx-compiler', 'make', 'flex', 'zlib', 'openbabel', 'poppler'}
DIST_ALIASES = {'pymol-open-source': 'pymol'}
CHIMERA_CHARGE_TOOLS = ('antechamber', 'parmchk2')

TEXT = {
    'title': ('BioMolExplorer · verificação do ambiente', 'BioMolExplorer · environment check'),
    'core': ('Ambiente Python', 'Python environment'),
    'prep': ('Preparação (Chimera) e Vina', 'Preparation (Chimera) and Vina'),
    'dock6': ('Docking DOCK6', 'DOCK6 docking'),
    'amber': ('Amber Score (DOCK6)', 'Amber Score (DOCK6)'),
    'optional': ('Opcionais', 'Optional'),
    'summary': ('Resumo', 'Summary'),
    'summary.core': ('Recuperação, descritores, ADMET local, fingerprints, similaridade e grafos',
                     'Retrieval, descriptors, local ADMET, fingerprints, similarity and graphs'),
    'ready': ('pronto', 'ready'),
    'blocked': ('indisponível', 'unavailable'),
    'python': ('Python {0}', 'Python {0}'),
    'python.old': ('Python {0}: o BioMolExplorer requer 3.12', 'Python {0}: BioMolExplorer requires 3.12'),
    'python.pin': ('Python {0}; requirements.yml fixa {1}', 'Python {0}; requirements.yml pins {1}'),
    'hint.env': ('Ative o ambiente com "conda activate BioMolExplorer" e rode a verificação de novo.',
                 'Activate the environment with "conda activate BioMolExplorer" and run the check again.'),
    'package': ('pacote biomolexplorer {0}', 'biomolexplorer package {0}'),
    'package.missing': ('pacote biomolexplorer não instalado neste Python', 'biomolexplorer package not installed in this Python'),
    'hint.install': ("Na pasta do código, rode: python -m pip install -e '.[ui]'",
                     "From the source folder, run: python -m pip install -e '.[ui]'"),
    'launcher': ('comando biomolexplorer-ui em {0}', 'biomolexplorer-ui command at {0}'),
    'launcher.missing': ('comando biomolexplorer-ui ausente em {0}', 'biomolexplorer-ui command missing from {0}'),
    'pins': ('{0} pacotes conferidos com requirements.yml', '{0} packages match requirements.yml'),
    'pins.skipped': ('requirements.yml não encontrado; versões não conferidas', 'requirements.yml not found; versions not compared'),
    'dist.missing': ('{0} ausente (requirements.yml: {1})', '{0} missing (requirements.yml: {1})'),
    'dist.version': ('{0} {1} instalado; requirements.yml pede {2}', '{0} {1} installed; requirements.yml asks for {2}'),
    'hint.update': ('Atualize o ambiente: conda env update -f requirements.yml --prune',
                    'Update the environment: conda env update -f requirements.yml --prune'),
    'pipcheck': ('pip check sem conflitos', 'pip check reports no conflicts'),
    'pipcheck.fail': ('pip check encontrou conflitos: {0}', 'pip check found conflicts: {0}'),
    'exe': ('{0} em {1}', '{0} at {1}'),
    'exe.version': ('{0} {1} em {2}', '{0} {1} at {2}'),
    'exe.missing': ('{0} não encontrado', '{0} not found'),
    'hint.envexe': ('Faz parte do ambiente Conda; atualize-o com conda env update -f requirements.yml --prune.',
                    'It is part of the Conda environment; update it with conda env update -f requirements.yml --prune.'),
    'hint.chimera': ('Instale o UCSF Chimera 1.17 (não o ChimeraX) e coloque a pasta bin/ dele no PATH.',
                     'Install UCSF Chimera 1.17 (not ChimeraX) and put its bin/ folder on PATH.'),
    'chimera.version': ('Chimera {0} encontrado; os protocolos foram validados com 1.17', 'Chimera {0} found; protocols were validated with 1.17'),
    'chimera.unknown': ('versão do Chimera não identificada', 'Chimera version not identified'),
    'chimera.tool': ('utilitário de cargas do Chimera {0}', 'Chimera charge utility {0}'),
    'chimera.tool.missing': ('utilitário de cargas do Chimera ausente: {0}', 'Chimera charge utility missing: {0}'),
    'hint.chimera.tools': ('Reinstale o Chimera 1.17 completo; os utilitários ficam em bin/amber*/bin.',
                           'Reinstall the complete Chimera 1.17; the utilities live in bin/amber*/bin.'),
    'dock6.root': ('instalação DOCK6 em {0} ({1})', 'DOCK6 installation at {0} ({1})'),
    'dock6.missing': ('instalação DOCK6 não encontrada', 'DOCK6 installation not found'),
    'hint.dock6': ('Compile o DOCK6 6.11 e defina BIOMOL_DOCK6_ROOT com a pasta que contém bin/ e parameters/.',
                   'Build DOCK6 6.11 and set BIOMOL_DOCK6_ROOT to the folder that holds bin/ and parameters/.'),
    'dock6.tool.missing': ('programas do DOCK6 ausentes em bin/: {0}', 'DOCK6 programs missing from bin/: {0}'),
    'dock6.tools': ('programas de docking do DOCK6 presentes', 'DOCK6 docking programs present'),
    'hint.dock6.tools': ('Recompile a distribuição completa do DOCK6 (cd install; ./configure gnu; make install).',
                         'Rebuild the complete DOCK6 distribution (cd install; ./configure gnu; make install).'),
    'dock6.params': ('arquivo de parâmetros {0}', 'parameter file {0}'),
    'dock6.params.missing': ('arquivo de parâmetros ausente: {0}', 'parameter file missing: {0}'),
    'dock6.version': ('DOCK {0}', 'DOCK {0}'),
    'dock6.version.bad': ('o executável dock6 informa {0}; é necessário DOCK v6.11', 'the dock6 executable reports {0}; DOCK v6.11 is required'),
    'amber.tools': ('auxiliares do Amber Score presentes', 'Amber Score helpers present'),
    'amber.tool.missing': ('auxiliares do Amber Score ausentes em bin/: {0}', 'Amber Score helpers missing from bin/: {0}'),
    'hint.amber': ('Compile também os programas AMBER do DOCK6 6.11, conforme o manual da distribuição.',
                   'Also build the DOCK6 6.11 AMBER programs, as the distribution manual describes.'),
    'hint.perl': ('Instale o Perl pelo gerenciador de pacotes do sistema.', 'Install Perl with the system package manager.'),
    'pdftoppm.missing': ('pdftoppm ausente: a pré-visualização de PDFs fica indisponível', 'pdftoppm missing: PDF previews are unavailable'),
    'make.missing': ('make ausente: torções gerais do Amber Score não podem ser compiladas', 'make missing: general Amber Score torsions cannot be built'),
    'git.missing': ('git ausente: o botão de atualização não identifica a versão instalada', 'git missing: the update button cannot identify the installed version'),
    'admet.ready': ('ADMET-AI disponível', 'ADMET-AI available'),
    'admet.absent': ('ADMET-AI não instalado (opcional; o backend RDKit local funciona sem ele)',
                     'ADMET-AI not installed (optional; the local RDKit backend works without it)'),
    'source.configured': ('informada por --dock6-path', 'given by --dock6-path'),
    'source.environment': ('de BIOMOL_DOCK6_ROOT', 'from BIOMOL_DOCK6_ROOT'),
    'source.detected': ('detectada automaticamente', 'detected automatically'),
    'footer.dock6': ('A interface encontra este DOCK6 sozinha; --dock6-path não é necessário.',
                     'The application finds this DOCK6 by itself; --dock6-path is not needed.'),
    'footer.dock6.flag': ('Inicie a interface com --dock6-path "{0}".', 'Start the application with --dock6-path "{0}".'),
    'footer.start': ('Para abrir a interface: biomolexplorer-ui --web', 'To open the application: biomolexplorer-ui --web'),
    'footer.version': ('A presença das ferramentas não valida resultados científicos; rode um caso de referência antes do estudo.',
                       'Finding the tools does not validate scientific results; run a reference case before your study.'),
}
LABELS = {OK: ('OK', 'OK'), ERROR: ('FALTA', 'MISSING'), WARN: ('AVISO', 'WARNING'), INFO: ('INFO', 'INFO')}


@dataclass(frozen=True)
class Check:
    group: str
    status: str
    key: str
    args: tuple = ()
    hint: str = ''


def version_tuple(text):
    return tuple(int(part) for part in re.findall(r'\d+', str(text)))


def satisfies(installed, spec):
    """Compare an installed version with a conda (=, prefix) or pip (==, >=, <) spec."""
    found = version_tuple(installed)
    for clause in filter(None, (c.strip() for c in spec.split(','))):
        op, wanted = re.match(r'(==|>=|<=|!=|<|>|=)?\s*(.+)', clause).groups()
        want = version_tuple(wanted)
        ok = {None: found[:len(want)] == want, '=': found[:len(want)] == want, '==': found == want,
              '>=': found >= want, '<=': found <= want, '<': found < want, '>': found > want,
              '!=': found != want}[op]
        if not ok:
            return False
    return True


def requirement_pins(path):
    """Return {name: spec} for every pinned package in a Conda environment file."""
    pins = {}
    for line in Path(path).read_text(encoding='utf-8').splitlines():
        match = re.match(r'\s*-\s+([A-Za-z0-9_.\-]+)(\[[^\]]*\])?\s*([^#:]*)$', line)
        if match:
            pins[match[1]] = match[3].strip()
    return pins


def find_executable(name):
    search = str(Path(sys.executable).parent) + os.pathsep + os.environ.get('PATH', '')
    return shutil.which(name, path=search)


def tool_output(command, timeout=60):
    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=timeout, check=False)
    except (OSError, subprocess.SubprocessError):
        return ''
    return (result.stdout or '') + (result.stderr or '')


def check_core(requirements):
    checks = []
    shown = '.'.join(map(str, sys.version_info[:3]))
    if sys.version_info[:2] != (3, 12):
        checks.append(Check('core', ERROR, 'python.old', (shown,), 'hint.env'))
    else:
        checks.append(Check('core', OK, 'python', (shown,)))
    try:
        checks.append(Check('core', OK, 'package', (metadata.version('biomolexplorer'),)))
    except metadata.PackageNotFoundError:
        checks.append(Check('core', ERROR, 'package.missing', (), 'hint.install'))
    launcher = shutil.which('biomolexplorer-ui', path=str(Path(sys.executable).parent))
    if launcher:
        checks.append(Check('core', OK, 'launcher', (launcher,)))
    else:
        checks.append(Check('core', ERROR, 'launcher.missing', (Path(sys.executable).parent,), 'hint.install'))
    if not Path(requirements).is_file():
        checks.append(Check('core', WARN, 'pins.skipped'))
        return checks
    pins = requirement_pins(requirements)
    if 'python' in pins and sys.version_info[:2] == (3, 12) and not satisfies(shown, pins['python']):
        checks.append(Check('core', WARN, 'python.pin', (shown, pins['python'])))
    compared = 0
    for name, spec in pins.items():
        if name in NON_PYTHON or not spec:
            continue
        try:
            installed = metadata.version(DIST_ALIASES.get(name, name))
        except metadata.PackageNotFoundError:
            checks.append(Check('core', ERROR, 'dist.missing', (name, spec), 'hint.update'))
            continue
        compared += 1
        if not satisfies(installed, spec):
            checks.append(Check('core', WARN, 'dist.version', (name, installed, spec), 'hint.update'))
    checks.append(Check('core', OK, 'pins', (compared,)))
    output = tool_output([sys.executable, '-m', 'pip', 'check'], timeout=120)
    if 'No broken requirements' in output:
        checks.append(Check('core', OK, 'pipcheck'))
    else:
        checks.append(Check('core', ERROR, 'pipcheck.fail', ((output.strip().splitlines() or ['?'])[0],), 'hint.update'))
    return checks


def check_executable(group, name, hint, status_missing=ERROR, key_missing='exe.missing'):
    path = find_executable(name)
    if path:
        return Check(group, OK, 'exe', (name, path))
    return Check(group, status_missing, key_missing, (name,), hint)


def check_preparation():
    checks = []
    chimera = find_executable('chimera')
    if not chimera:
        checks.append(Check('prep', ERROR, 'exe.missing', ('chimera',), 'hint.chimera'))
    else:
        match = re.search(r'version (\d+\.\d+(?:\.\d+)?)', tool_output([chimera, '--nogui', '--version']))
        if not match:
            checks.append(Check('prep', WARN, 'chimera.unknown', (), 'hint.chimera'))
        elif version_tuple(match[1])[:2] != (1, 17):
            checks.append(Check('prep', WARN, 'chimera.version', (match[1],), 'hint.chimera'))
        else:
            checks.append(Check('prep', OK, 'exe.version', ('Chimera', match[1], chimera)))
        installation = Path(chimera).resolve().parent.parent
        for name in CHIMERA_CHARGE_TOOLS:
            found = sorted((installation / 'bin').glob('amber*/bin/' + name), reverse=True)
            if any(p.is_file() and os.access(p, os.X_OK) for p in found):
                checks.append(Check('prep', OK, 'chimera.tool', (name,)))
            else:
                checks.append(Check('prep', ERROR, 'chimera.tool.missing', (name,), 'hint.chimera.tools'))
    checks.append(check_executable('prep', 'obabel', 'hint.envexe'))
    checks.append(check_executable('prep', 'vina', 'hint.envexe'))
    return checks


def dock6_source(configured):
    if configured:
        return 'source.configured'
    if os.environ.get('BIOMOL_DOCK6_ROOT'):
        return 'source.environment'
    return 'source.detected'


def check_dock6(configured=None):
    """Check DOCK6 the same way the application resolves it (see docking_tools.dock6_root)."""
    root = dock6_root(configured)
    if root is None:
        return [Check('dock6', ERROR, 'dock6.missing', (), 'hint.dock6'),
                Check('amber', ERROR, 'dock6.missing', (), 'hint.dock6')], None
    checks = [Check('dock6', OK, 'dock6.root', (root, dock6_source(configured)))]

    def missing(names):
        return [n for n in names if not ((root / 'bin' / n).is_file()
                and (n.endswith('.pl') or os.access(root / 'bin' / n, os.X_OK)))]

    absent = missing(DOCK6_DOCKING_TOOLS)
    checks.append(Check('dock6', ERROR, 'dock6.tool.missing', (', '.join(absent),), 'hint.dock6.tools') if absent
                  else Check('dock6', OK, 'dock6.tools'))
    parameters = root / DOCK6_PARAMETER_FILE
    checks.append(Check('dock6', OK, 'dock6.params', (DOCK6_PARAMETER_FILE,)) if parameters.is_file()
                  else Check('dock6', ERROR, 'dock6.params.missing', (DOCK6_PARAMETER_FILE,), 'hint.dock6'))
    if 'dock6' not in absent:
        reported = re.search(r'DOCK v(\d+\.\d+)', tool_output([str(root / 'bin/dock6'), '-h'], timeout=10))
        if reported and reported[1] == '6.11':
            checks.append(Check('dock6', OK, 'dock6.version', ('v6.11',)))
        else:
            checks.append(Check('dock6', ERROR, 'dock6.version.bad', (reported[0] if reported else '?',), 'hint.dock6'))
    absent = missing([n for n in AMBER_SCORE_TOOLS if n != 'dock6'])
    checks.append(Check('amber', ERROR, 'amber.tool.missing', (', '.join(absent),), 'hint.amber') if absent
                  else Check('amber', OK, 'amber.tools'))
    checks.append(check_executable('amber', 'perl', 'hint.perl'))
    return checks, root


def check_optional():
    checks = [check_executable('optional', 'pdftoppm', 'hint.envexe', WARN, 'pdftoppm.missing'),
              check_executable('optional', 'make', 'hint.envexe', WARN, 'make.missing'),
              check_executable('optional', 'git', '', WARN, 'git.missing')]
    try:
        from .admet_predictors import predictor_available
        available = predictor_available()
    except Exception:
        available = False
    checks.append(Check('optional', OK if available else INFO, 'admet.ready' if available else 'admet.absent'))
    return checks


def readiness(checks):
    """Which protocol groups can run: a group needs its own checks and those it builds on."""
    blocked = {c.group for c in checks if c.status == ERROR}
    needs = {'core': ('core',), 'prep': ('core', 'prep'), 'dock6': ('core', 'dock6'),
             'amber': ('core', 'dock6', 'amber')}
    return {group: not blocked.intersection(required) for group, required in needs.items()}


def run(dock6_path=None, requirements=None):
    requirements = requirements or SOURCE_ROOT.parent / 'requirements.yml'
    dock6_checks, root = check_dock6(dock6_path)
    checks = check_core(requirements) + check_preparation() + dock6_checks + check_optional()
    return checks, root


def render(checks, root, configured, language='pt'):
    index = 0 if language == 'pt' else 1

    def text(key, *args):
        args = [TEXT[a][index] if isinstance(a, str) and a in TEXT else a for a in args]
        return TEXT[key][index].format(*args)

    lines = [text('title'), 'Python: ' + sys.executable]
    for group in GROUPS:
        lines += ['', text(group)]
        for check in (c for c in checks if c.group == group):
            label = '[' + LABELS[check.status][index] + ']'
            lines.append(f'  {label:<10}{text(check.key, *check.args)}')
            if check.hint and check.status in (ERROR, WARN):
                lines.append(' ' * 12 + '→ ' + text(check.hint))
    ready = readiness(checks)
    lines += ['', text('summary')]
    for group, label in (('core', 'summary.core'), ('prep', 'prep'), ('dock6', 'dock6'), ('amber', 'amber')):
        lines.append(f"  {text(label)}: {text('ready' if ready[group] else 'blocked')}")
    lines.append('')
    if root is not None:
        lines.append(text('footer.dock6.flag', root) if configured else text('footer.dock6'))
    if ready['core']:
        lines.append(text('footer.start'))
    lines.append(text('footer.version'))
    return '\n'.join(lines)


def exit_status(checks):
    ready = readiness(checks)
    if not ready['core']:
        return 1
    return 0 if all(ready.values()) else 2


def main(argv=None):
    default = 'pt' if os.environ.get('LANG', '').lower().startswith('pt') else 'en'
    parser = argparse.ArgumentParser(prog='biomolexplorer-check', description=__doc__.splitlines()[0])
    parser.add_argument('--dock6-path', type=Path, help='DOCK6 6.11 root (contains bin/ and parameters/)')
    parser.add_argument('--language', choices=('pt', 'en'), default=default)
    args = parser.parse_args(argv)
    checks, root = run(args.dock6_path)
    print(render(checks, root, args.dock6_path, args.language))
    return exit_status(checks)


if __name__ == '__main__':
    raise SystemExit(main())
