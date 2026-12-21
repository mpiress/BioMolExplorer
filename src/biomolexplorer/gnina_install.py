"""Whether this machine can run the published GNINA, and what it took to install it.

Separate from `gnina_tools` on purpose. That module is read by the two GNINA
operations, so its bytes are part of their cache identity: a line added here
would move `docking_gnina` and `gnina_rescoring` and cost an alias pass, for
knowledge that no result depends on. Nothing in this file is imported by an
operation; the installer, the environment report and the interface read it.

The engine is optional and stays optional. Everything here answers "could this
machine run it" and "what is installed", never "must it be installed".

What the installation on 2026-12-21 established, and why the checks are these:

- Upstream publishes one asset, `gnina.cuda12.8.static`, built for Linux on
  x86_64 against CUDA 12.8. There is no CPU-only build and no build for other
  architectures, so a machine without an NVIDIA GPU is not "install it anyway",
  it is a machine this asset does not serve.
- The asset is not self-contained despite its name. It needs the CUDA 12
  runtime and cuDNN 9, about 2.8 GB of libraries that do not ship with it.
- `ldd` understates that need: cuDNN 9 loads its engines through `dlopen`, so
  they never appear as link-time dependencies. A binary that answers
  `--version` has therefore proved nothing about the network; only a real
  score with `--cnn_scoring` exercises cuDNN.
- The install edits the binary's rpath so it finds those libraries without
  `LD_LIBRARY_PATH`. That edit changes its bytes, so the installed digest can
  never equal the one upstream publishes. `MANIFEST` records both, because
  `stage_cache.runtime_signature` digests the installed file and a result's
  provenance should still reach upstream.
"""
import json
import os
import platform
import shutil
import subprocess
from pathlib import Path

#: The release this installer places, pinned so an install is repeatable.
RELEASE = 'v1.3.3'
ASSET = 'gnina.cuda12.8.static'
ASSET_URL = 'https://github.com/gnina/gnina/releases/download/' + RELEASE + '/' + ASSET
#: Published by GitHub for this asset and verified byte for byte on download.
#: A mismatch is refused, never installed with a warning: the file is 2 GB of
#: code that will be executed over the user's own data.
ASSET_SHA256 = '3340c1f49cd3c7c84d8699182a1c6af13c7fa2a22448d1204640446106f72172'
ASSET_SIZE = 2056131000

#: Where the engine lands: the first directory `gnina_tools` looks in, so an
#: install needs no configuration afterwards.
INSTALL_DIRECTORY = Path('progs/gnina/build/bin')
#: The runtime libraries, in a conda environment of their own. Not the science
#: environment: a protobuf or torch moved there would change the runtime
#: signature of every scientific operation and strand finished campaigns.
RUNTIME_ENVIRONMENT = 'gnina-runtime'
RUNTIME_PACKAGES = ('cuda-runtime=12.6', 'cudnn', 'libstdcxx-ng', 'patchelf')
MANIFEST = '.gnina-install.json'

#: Download plus installed copy plus runtime libraries, with room to unpack.
REQUIRED_GIGABYTES = 8.0
#: The asset is built for this pair and no other.
SUPPORTED_SYSTEM = 'Linux'
SUPPORTED_MACHINES = ('x86_64', 'amd64')
#: The CUDA release the asset was built against; the driver must speak it.
REQUIRED_CUDA = (12, 8)


def install_root(home=None):
    return Path(home or Path.home())/INSTALL_DIRECTORY


def installed_executable(home=None):
    candidate = install_root(home)/'gnina'
    return candidate if candidate.is_file() and os.access(candidate, os.X_OK) else None


def manifest(home=None):
    """What the installer recorded, or None when this engine was not installed by it.

    A GNINA someone compiled by hand has no manifest and is not less valid for
    it: the report says the engine is there and where it came from, and only
    claims a release and an upstream digest when the installer wrote them.
    """
    path = install_root(home)/MANIFEST
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def driver_cuda_version(runner=None):
    """The CUDA release this NVIDIA driver supports, or None when there is no driver."""
    executable = shutil.which('nvidia-smi')
    if not executable:
        return None
    run = runner or (lambda command: subprocess.run(command, capture_output=True, text=True, timeout=30))
    try:
        answer = run([executable, '--query'])
    except (OSError, subprocess.SubprocessError):
        return None
    if getattr(answer, 'returncode', 1) != 0:
        return None
    for line in (answer.stdout or '').splitlines():
        if 'CUDA Version' in line:
            _, _, value = line.partition(':')
            parts = value.strip().split('.')
            try:
                return (int(parts[0]), int(parts[1])) if len(parts) > 1 else (int(parts[0]), 0)
            except ValueError:
                return None
    return None


def free_gigabytes(path=None):
    try:
        return shutil.disk_usage(str(path or Path.home())).free/1e9
    except OSError:
        return 0.0


#: Distinguishes "ask this machine" from "there is no driver". `cuda=None` has
#: to keep meaning a machine with no GPU, because that is the case the
#: interface exists for and a test must be able to state it.
PROBE = object()


def compatibility(home=None, runner=None, system=None, machine=None, free=None, cuda=PROBE):
    """Whether the published asset can run here, and the reason when it cannot.

    Every argument exists so a test can describe a machine this one is not.
    The answer is a dictionary and not a boolean because the interface has to
    tell somebody *why* a block is closed, and "incompatible" alone is the kind
    of message that sends a person to the logs.
    """
    system = system or platform.system()
    machine = (machine or platform.machine()).lower()
    free = free_gigabytes(home) if free is None else free
    cuda = driver_cuda_version(runner) if cuda is PROBE else cuda
    reasons = []
    if system != SUPPORTED_SYSTEM:
        reasons.append(('gnina.install.system', (system, SUPPORTED_SYSTEM)))
    if machine not in SUPPORTED_MACHINES:
        reasons.append(('gnina.install.machine', (machine, SUPPORTED_MACHINES[0])))
    if cuda is None:
        reasons.append(('gnina.install.driver', ()))
    elif cuda < REQUIRED_CUDA:
        reasons.append(('gnina.install.cuda', ('%d.%d' % cuda, '%d.%d' % REQUIRED_CUDA)))
    if free < REQUIRED_GIGABYTES:
        reasons.append(('gnina.install.space', ('%.1f' % free, '%.1f' % REQUIRED_GIGABYTES)))
    return {'supported': not reasons, 'reasons': reasons, 'release': RELEASE,
            'system': system, 'machine': machine, 'cuda': cuda, 'free_gigabytes': round(free, 1)}


def available(configured=None, home=None):
    """Whether an engine is there to run right now, by the same rule the blocks use.

    The interface asks this, so it must answer what the worker would find and
    not what this machine could install: a compatible machine with nothing
    installed has no engine, and offering the block there is the failure this
    is meant to prevent.
    """
    from .gnina_tools import gnina_executable
    return gnina_executable(configured) is not None or installed_executable(home) is not None
