"""Install the optional GNINA engine, when this machine can run the published build.

Mirrors `setup_admet_ai.py`: an optional component, installed outside the
scientific environment, which the platform then finds on its own. It never
touches the environment BioMolExplorer runs in -- a CUDA runtime or a protobuf
moved there would change the runtime signature of every scientific operation
and strand campaigns that are already finished.

Upstream publishes one asset, built for Linux on x86_64 against CUDA 12.8, and
it is not self-contained despite being called static: it needs the CUDA 12
runtime and cuDNN 9, which this script installs into a conda environment of
their own and then writes into the binary's rpath, so the engine runs with no
LD_LIBRARY_PATH and no shell wrapper. A wrapper would be the easy alternative
and the wrong one: `stage_cache.runtime_signature` digests the executable the
block resolves, so a three-line script would make two different GNINA builds
share one digest.

Run with --check to see the verdict without installing anything.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'))
from biomolexplorer import gnina_install as install  # noqa: E402

REASONS = {
    'gnina.install.system': 'this system is {0}; the published build is for {1}',
    'gnina.install.machine': 'this architecture is {0}; the published build is for {1}',
    'gnina.install.driver': 'no NVIDIA driver was found; the only published build is the CUDA one',
    'gnina.install.cuda': 'the driver supports CUDA {0}; this build needs {1} or newer',
    'gnina.install.space': 'only {0} GB free; the install needs about {1} GB',
}


def report(verdict):
    print('GNINA', verdict['release'], '-', verdict['system'], verdict['machine'],
          '- CUDA', '.'.join(str(part) for part in verdict['cuda']) if verdict['cuda'] else 'absent',
          '-', verdict['free_gigabytes'], 'GB free')
    if verdict['supported']:
        print('Compatible: this machine can run the published build.')
        return
    print('Not compatible with the published build:')
    for key, arguments in verdict['reasons']:
        print('  -', REASONS[key].format(*arguments))
    print('GNINA is optional; no protocol of this platform depends on it.')


def conda():
    found = shutil.which('conda') or shutil.which('mamba')
    if not found:
        raise SystemExit('conda was not found on the PATH; it is needed for the CUDA runtime libraries.')
    return found


def environment_prefix(name):
    """Where conda put this environment, asked of conda and parsed from JSON."""
    answer = subprocess.run([conda(), 'info', '--envs', '--json'], check=True,
                            capture_output=True, text=True)
    for prefix in json.loads(answer.stdout).get('envs', []):
        if Path(prefix).name == name:
            return Path(prefix)
    raise SystemExit('The %s environment was not created; nothing was installed.' % name)


def download(target, url, expected_digest, expected_size):
    """Fetch the asset and refuse it unless it is byte for byte the published one.

    A mismatch is not installed with a warning. This is two gigabytes of code
    that will run over the user's own structures, and the digest is the only
    thing standing between the published engine and whatever else answered.
    """
    print('Downloading', url)
    started = time.time()
    with urllib.request.urlopen(url) as answer, target.open('wb') as stream:  # noqa: S310 - fixed upstream URL
        digest = hashlib.sha256()
        size = 0
        while True:
            chunk = answer.read(1024*1024)
            if not chunk:
                break
            stream.write(chunk)
            digest.update(chunk)
            size += len(chunk)
    print('Downloaded %.2f GB in %d s' % (size/1e9, time.time()-started))
    if size != expected_size or digest.hexdigest() != expected_digest:
        target.unlink(missing_ok=True)
        raise SystemExit('The download does not match the published asset and was discarded.\n'
                         '  expected %s (%d bytes)\n  received %s (%d bytes)'
                         % (expected_digest, expected_size, digest.hexdigest(), size))
    print('Digest verified:', digest.hexdigest())
    return digest.hexdigest()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--check', action='store_true', help='report compatibility and exit')
    parser.add_argument('--home', type=Path, default=None, help='install under this home instead')
    parser.add_argument('--keep-download', action='store_true', help='keep the downloaded asset')
    parser.add_argument('--asset', type=Path, default=None,
                        help='use this already downloaded asset instead of fetching it; '
                             'its digest is checked exactly as a fresh download would be')
    arguments = parser.parse_args(argv)

    verdict = install.compatibility(home=arguments.home)
    report(verdict)
    if arguments.check:
        return 0 if verdict['supported'] else 1
    if not verdict['supported']:
        raise SystemExit('Refusing to install a build this machine cannot run.')

    root = install.install_root(arguments.home)
    root.mkdir(parents=True, exist_ok=True)
    staging = root.parent/'download'
    staging.mkdir(parents=True, exist_ok=True)

    print('Installing the CUDA runtime libraries into the', install.RUNTIME_ENVIRONMENT, 'environment.')
    # `conda create` fails on an environment that already exists, which is the
    # ordinary case of installing a second time or of repairing a half-finished
    # install. Reinstalling into it is idempotent and keeps the same prefix, so
    # the rpath written below stays valid.
    existing = subprocess.run([conda(), 'env', 'list'], check=True, capture_output=True, text=True).stdout
    present = any(line.split()[0] == install.RUNTIME_ENVIRONMENT
                  for line in existing.splitlines() if line.strip() and not line.startswith('#'))
    subprocess.run([conda(), 'install' if present else 'create', '-y', '-n', install.RUNTIME_ENVIRONMENT,
                    '-c', 'conda-forge', *install.RUNTIME_PACKAGES], check=True)
    # Asked conda itself, not a Python inside the environment: this environment
    # holds libraries and no interpreter, so `conda run ... python` silently
    # falls back to the base one and reports the wrong prefix -- which then
    # fails the cuDNN check below for a directory that was never meant to have
    # it. The first version of this script did exactly that.
    prefix = environment_prefix(install.RUNTIME_ENVIRONMENT)
    libraries = prefix/'lib'
    patchelf = prefix/'bin'/'patchelf'
    if not (libraries/'libcudnn.so.9').is_file():
        raise SystemExit('The runtime environment has no cuDNN 9; the engine would not score.')

    if arguments.asset:
        # Checked, never trusted for being local: a file on disk is the same
        # unknown as one off the network until its digest says otherwise.
        asset = arguments.asset
        print('Using', asset)
        digest = hashlib.sha256()
        with asset.open('rb') as stream:
            for chunk in iter(lambda: stream.read(1024*1024), b''):
                digest.update(chunk)
        upstream = digest.hexdigest()
        if upstream != install.ASSET_SHA256 or asset.stat().st_size != install.ASSET_SIZE:
            raise SystemExit('That file is not the published asset:\n  expected %s\n  received %s'
                             % (install.ASSET_SHA256, upstream))
        print('Digest verified:', upstream)
    else:
        asset = staging/install.ASSET
        upstream = download(asset, install.ASSET_URL, install.ASSET_SHA256, install.ASSET_SIZE)

    # Staged under another name and renamed at the end. Writing straight over
    # the engine fails with "Text file busy" the moment anything is running it
    # -- the environment report does, to read its version -- and a half-written
    # two-gigabyte binary in the place the platform looks is worse than no
    # engine at all. The rename is atomic, so the engine is the old one or the
    # new one and never a partial file.
    executable = root/'gnina'
    incoming = root/'gnina.incoming'
    try:
        shutil.copy2(asset, incoming)
        incoming.chmod(0o755)
        subprocess.run([str(patchelf), '--set-rpath', str(libraries), str(incoming)], check=True)
        installed = hashlib.sha256(incoming.read_bytes()).hexdigest()
        os.replace(incoming, executable)
    finally:
        # Two gigabytes of scratch, removed whether this worked or not. An
        # earlier run died here and left its copy behind; the next person to
        # look would have found a partial engine next to the real one.
        incoming.unlink(missing_ok=True)
        if not arguments.keep_download and not arguments.asset:
            asset.unlink(missing_ok=True)

    answer = subprocess.run([str(executable), '--version'], capture_output=True, text=True, timeout=300)
    if answer.returncode != 0:
        raise SystemExit('The installed engine does not run:\n' + (answer.stderr or answer.stdout))
    version = (answer.stdout or '').strip()
    print(version)

    (root/install.MANIFEST).write_text(json.dumps({
        'release': install.RELEASE, 'asset': install.ASSET,
        'upstream_sha256': upstream, 'installed_sha256': installed,
        'rpath': str(libraries), 'runtime_environment': install.RUNTIME_ENVIRONMENT,
        'version': version, 'installed_at': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
    }, indent=1)+'\n')

    if staging.is_dir():
        with os.scandir(staging) as entries:
            if not any(entries):
                staging.rmdir()

    print('Engine ready:', executable)
    print('The two digests differ because the rpath edit changes the file; both are in',
          root/install.MANIFEST, '- the installed one is what results record.')
    print('--version does not exercise cuDNN, which loads through dlopen. Run'
          ' "biomolexplorer-check" and score one pose before trusting a campaign to it.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
