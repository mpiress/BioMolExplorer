"""Verified, per-compound preparation checkpoints, scoped to one project."""
from contextlib import contextmanager
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import tempfile

from .stage_cache import file_digest
from .storage import write_json
from .storage import copy_out


def validate_prepared_ligand(path, format):
    """Reject non-finite or structurally empty native-engine inputs.

    Native Vina aborts the process, rather than raising a Python exception,
    for some malformed PDBQT geometries.  This validation therefore belongs
    at the preparation/cache boundary, before native code sees the file.
    """
    import math
    path=Path(path)
    if not path.is_file() or not path.stat().st_size:
        raise ValueError('Arquivo preparado ausente ou vazio: '+path.name)
    if format=='pdbqt':
        atoms=[]
        lines=path.read_text(errors='replace').splitlines()
        # Output poses may contain multiple MODEL blocks; each model must have
        # exactly one torsion tree. Open Babel exports salts as multiple trees.
        roots=0
        for line in lines:
            if line.startswith('MODEL '):roots=0
            if line.strip()=='ROOT':
                roots+=1
                if roots>1:
                    raise ValueError('PDBQT contém múltiplos fragmentos ROOT incompatíveis com Vina; revise os contraíons sem descartar componentes automaticamente: '+path.name)
            if not line.startswith(('ATOM  ','HETATM')):continue
            try:
                coordinates=[float(line[start:end]) for start,end in ((30,38),(38,46),(46,54))]
                fields=line.split();charge=float(fields[-2]);atom_type=fields[-1]
                if not all(math.isfinite(value) for value in coordinates+[charge]) or not atom_type:raise ValueError()
            except (ValueError,IndexError):
                raise ValueError('PDBQT do ligante contém coordenadas, cargas ou tipos atômicos inválidos: '+path.name) from None
            atoms.append(line)
        if not atoms:raise ValueError('PDBQT do ligante não contém átomos: '+path.name)
    elif format=='mol2':
        from .dock6_validation import validate_mol2
        validate_mol2(path)
    else:raise ValueError('Formato de ligante preparado não reconhecido: '+str(format))
    return path


ADAPTER_FILES=('ligand_cache.py', 'docking_preparation.py', 'docking_data.py',
               'visualizations.py', 'molecular_parsing.py', 'redocking_config.py', 'chimera_mol2.py', 'chimera_charge_repair.py')


def preparation_identity():
    """Fingerprint the adapter and the installed preparation tools once per batch."""
    return flatten_identity(preparation_groups())


def flatten_identity(groups):
    """The identity the preparation keys hash, from :func:`preparation_groups`.

    The groups only separate what the keys always hashed as one mapping, so
    every key computed before them is unchanged.
    """
    files={}
    for name in ('implementation','chimera','obabel'):files.update(groups[name])
    return dict(files=files,versions=groups['versions'])


def preparation_groups():
    """The adapter files and each tool's files, kept apart.

    A signature reads them as separate components, so a miss can say whether
    the adapter, Chimera (with its bundled Amber tools) or Open Babel changed.
    """
    from .stage_cache import compatible_processing_digest
    groups = dict(implementation={}, chimera={}, obabel={})
    root = Path(__file__).parent
    for name in ADAPTER_FILES:
        groups['implementation'][name] = compatible_processing_digest(file_digest(root / name))
    for name in ('chimera', 'obabel'):
        files = groups[name]
        executable = shutil.which(name)
        if not executable:
            files[name] = None
            continue
        executable = Path(executable).resolve()
        files[str(executable)] = file_digest(executable)
        if name == 'chimera':
            installation = executable.parent.parent
            # Chimera's launcher delegates the scientific work to these modules.
            for folder in ('share/DockPrep', 'share/Rotamers', 'share/AddCharge', 'share/AddH', 'share/MMMD',
                           'share/WriteMol2', 'share/ReadMol2', 'share/AmberInfo',
                           'share/chimera', 'lib'):
                for path in sorted((installation / folder).rglob('*')):
                    if path.is_file() and path.suffix in ('.py', '.so', '.dat'):
                        files[str(path)] = file_digest(path)
            for amber in sorted((installation / 'bin').glob('amber*')):
                for tool in ('antechamber', 'sqm', 'bondtype', 'atomtype', 'parmchk2'):
                    path = amber / 'bin' / tool
                    if path.is_file():
                        files[str(path)] = file_digest(path)
                for path in sorted((amber / 'dat').rglob('*')):
                    if path.is_file():
                        files[str(path)] = file_digest(path)
        else:
            for path in sorted((executable.parent.parent / 'lib').glob('libopenbabel*.so*')):
                if path.is_file():
                    files[str(path)] = file_digest(path)
            for path in sorted((executable.parent.parent / 'share' / 'openbabel').rglob('*')):
                if path.is_file():
                    files[str(path)] = file_digest(path)
    versions = {}
    for name in ('rdkit', 'openbabel', 'openbabel-wheel'):
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            pass
    groups['versions'] = versions
    return groups


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def software_components(groups):
    """``tools`` and ``implementation`` of a preparation signature.

    Each tool is one digest over its files (Chimera alone hashes hundreds),
    so a difference names the tool without listing every file.
    """
    tools = {name: _digest(groups[name]) for name in ('chimera', 'obabel')}
    tools.update({'package:' + name: version for name, version in groups['versions'].items()})
    return tools, dict(groups['implementation'])


class LigandCache:
    def __init__(self, destination,backend='legacy_chimera'):
        self.root = Path(os.environ.get('BIOMOL_PREPARATION_CACHE') or
                         Path(destination) / 'cache' / 'ligand-preparation')
        self.root.mkdir(parents=True, exist_ok=True)
        self.reuse = os.environ.get('BIOMOL_REUSE_PREPARATIONS', '1') != '0'
        self.identity=hashlib.sha256(json.dumps(preparation_identity(),sort_keys=True).encode()).hexdigest()
        # The groups hash the same files again (under half a second), so the
        # key keeps coming from ``preparation_identity`` alone.
        self.tools,self.implementation=software_components(preparation_groups())
        from .checkpoint_ledger import SubjectIndex
        self.index=SubjectIndex(self.root)

    @staticmethod
    def structure(row, dataset):
        pose = row.get('conformer_file') or row.get('pose_file')
        if not pose:
            return dict(smiles=row.get('canonical_smiles', ''))
        source = Path(pose)
        if not source.is_absolute():
            source = Path(dataset).parent / source
        return dict(pose_sha256=file_digest(source), format=source.suffix.lower(),
                    index=int(row.get('conformer_index') or 1))

    def key(self, row, dataset, options, ph, engines):
        request = dict(version=1, code=row['molecule_chembl_id'], structure=self.structure(row, dataset),
                       options=options, ph=float(ph), engines=engines, software=self.identity)
        return hashlib.sha256(json.dumps(request, sort_keys=True, allow_nan=False).encode()).hexdigest()

    def components(self, row, dataset, options, ph, engines='shared-mol2-v1'):
        """The ADR-004 reading of :meth:`key`: the same request, by component.

        The key is not rebuilt from these (ADR-004 maps existing signatures
        instead of rewriting them), so no prepared ligand is invalidated.
        """
        from .cache_signature import components
        return components(operation='ligand_preparation',
            parameters=dict(options=options, ph=float(ph), engines=engines),
            inputs=dict(code=row['molecule_chembl_id'], **self.structure(row, dataset)),
            tools=self.tools, implementation=self.implementation, schema_version=1)

    def explain(self, key, components, subject):
        """Why ``key`` missed: ``(reason, difference)``, as in ``checkpoint_ledger``."""
        if not self.reuse:
            return 'reuse_disabled', None
        return self.index.explain(components, subject, exists=(self.root / key / 'manifest.json').is_file())

    def shared_key(self,row,dataset,options,ph):
        # Preparation precedes receptor placement and engine-specific export.
        # Keep IDs, geometry, protonation, charge policy and software in the key.
        return self.key(row,dataset,options,ph,'shared-mol2-v1')

    def restore_compatible(self,key,row,destination,formats,legacy_keys=(),components=None):
        for candidate in dict.fromkeys((key,*legacy_keys)):
            if self.restore(candidate,row,destination,formats):
                if candidate!=key:self.save(key,row,formats,components=components)
                elif components is not None:self.index.remember(row['molecule_chembl_id'],components)
                return True
            # MOL2 retains bonds, atom types and charges. Only the missing
            # PDBQT serialization is generated; no charge/minimization repeats.
            if 'pdbqt' in formats and self.restore(candidate,row,destination,('mol2',)):
                from .docking_data import convert_structure
                output=Path(destination)/(row['molecule_chembl_id']+'.lig.pdbqt')
                convert_structure(row['prepared_mol2'],output)
                validate_prepared_ligand(output,'pdbqt')
                row['prepared_pdbqt']=str(output.resolve())
                self.save(key,row,('mol2','pdbqt'),components=components)
                return True
        return False

    @contextmanager
    def locked(self, key):
        # An OS lock is released even when the worker or its process group is cancelled.
        import fcntl
        with (self.root / (key + '.lock')).open('a') as stream:
            fcntl.flock(stream, fcntl.LOCK_EX)
            yield

    def restore(self, key, row, destination, formats):
        if not self.reuse:
            return False
        entry = self.root / key
        try:
            manifest = json.loads((entry / 'manifest.json').read_text())
            if manifest['key'] != key:
                return False
            sources = {fmt: entry / ('ligand.' + fmt) for fmt in formats}
            if not all(source.stat().st_size and file_digest(source) == manifest['files'][fmt]
                       for fmt, source in sources.items()):
                return False
            for fmt,source in sources.items():validate_prepared_ligand(source,fmt)
        except (OSError, ValueError, KeyError, TypeError):
            return False
        for fmt, source in sources.items():
            output = Path(destination) / (row['molecule_chembl_id'] + '.lig.' + fmt)
            copy_out(source, output)
            row['prepared_' + fmt] = str(output.resolve())
        if manifest.get('preparation_metadata'):row['preparation_metadata']=manifest['preparation_metadata']
        return True

    def save(self, key, row, formats,molecular_details=None,components=None):
        entry = self.root / key
        entry.mkdir(exist_ok=True)
        # Publish the manifest last; incomplete or corrupt entries are never reused.
        hashes = {}
        for fmt in formats:
            source = Path(row['prepared_' + fmt])
            validate_prepared_ligand(source,fmt)
            with tempfile.NamedTemporaryFile(dir=entry, delete=False) as stream:
                temporary = Path(stream.name)
            try:
                copy_out(source, temporary)
                hashes[fmt] = file_digest(temporary)
                temporary.replace(entry / ('ligand.' + fmt))
            finally:
                temporary.unlink(missing_ok=True)
        manifest=dict(version=1, key=key, software_sha256=self.identity, files=hashes,
            preparation_metadata=row.get('preparation_metadata'),molecular_details=molecular_details)
        if components is not None:manifest['components']=components
        write_json(manifest, entry / 'manifest.json')
        if components is not None:self.index.remember(row['molecule_chembl_id'],components)
