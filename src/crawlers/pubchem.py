"""PubChem FastSimilarity 2D search from molecular references."""
import ast
import hashlib
import json
import logging
import os
import time
from biomolexplorer.storage import write_dataframe, write_json
from biomolexplorer.rate_limit import wait_for_slot
from biomolexplorer.progress import report_progress
from pathlib import Path

import pandas as pd
import requests
from rdkit import Chem
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from biomolexplorer.compound_properties import COMMON_COLUMNS,compound_properties
from biomolexplorer.checkpoint_ledger import SubjectIndex,record

SERVICE = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug'
LEDGER = 'pubchem'
PROPERTY = 'cid/property/'


def request_components(endpoint, data, params=None):
    """The ADR-004 reading of one PubChem request, and the subject it is of.

    A cached response is the service's answer to a question, so the question
    identifies it: the endpoint, the parameters of the query and the identifier
    it asks about.  The code that reads the answer is not part of the answer,
    which is why ``tools`` names the service alone and ``implementation`` is
    empty; the cache key, which this maps and does not rewrite, does not carry
    them either.  A list of CIDs is kept by digest and by count, so a
    difference stays readable.

    The subject is one kind of question about one identifier, because the same
    molecule is asked two different things (its CIDs, then its similars); a
    changed threshold is then a changed signature of the similarity question,
    not of the molecule.
    """
    from biomolexplorer.cache_signature import components
    data = dict(data or {})
    parameters = dict(params or {})
    operation = endpoint[:-len('/JSON')] if endpoint.endswith('/JSON') else endpoint
    if operation.startswith(PROPERTY):
        parameters['properties'] = sorted(operation[len(PROPERTY):].split(','))
        operation = PROPERTY + '*'
    inputs = {}
    identifier = None
    if data.get('cid'):
        cids = [value for value in str(data.pop('cid')).split(',') if value]
        digest = hashlib.sha256(','.join(cids).encode()).hexdigest()
        inputs.update(cid_count=len(cids), cids='sha256:' + digest)
        identifier = 'cids:' + digest[:16]
    for name, value in sorted(data.items()):
        inputs[name] = value
        if identifier is None:
            identifier = name + ':' + str(value)
    return components(operation='pubchem:' + operation, parameters=parameters, inputs=inputs,
                      tools={'service': SERVICE}, schema_version=1), operation + ' ' + str(identifier)


class PubChemSimilarMols:
    BASE_URL = SERVICE
    COLUMNS = list(dict.fromkeys(['molecule_chembl_id', 'canonical_smiles', 'molecule_properties',
               'source', 'PubChem_CID', 'InChIKey', 'Molecular_Formula',
               'Molecular_Weight', 'PubChem_Threshold_Percent','InChI','Title','IUPACName','XLogP',
               'PubChem_TPSA','HBondDonorCount','HBondAcceptorCount','RotatableBondCount',
               'Charge','ExactMass','IsotopeAtomCount']+COMMON_COLUMNS))

    def __init__(self, output_path, threshold=75, max_records=1000):
        if type(threshold) is not int or not 1 <= threshold <= 100:
            raise ValueError('PubChem threshold must be an integer between 1 and 100')
        if type(max_records) is not int or max_records <= 0:
            raise ValueError('PubChem max_records must be a positive integer')
        self.output_path = Path(output_path)
        shared_cache = os.environ.get('BIOMOL_CACHE_DIR')
        self.cache_path = Path(shared_cache) / 'pubchem' if shared_cache else self.output_path / 'cache'
        self.output_path.mkdir(parents=True, exist_ok=True)
        self.cache_path.mkdir(parents=True, exist_ok=True)
        self.threshold, self.max_records = threshold, max_records
        # The response cache is a directory of files, so what each subject was
        # last asked is kept beside it, to explain the next miss (ADR-004).
        self.index = SubjectIndex(self.cache_path)
        self.logger = logging.getLogger(__name__)
        self.session = requests.Session()
        retry = Retry(total=2, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504],
                      allowed_methods=['GET', 'POST'], raise_on_status=False)
        self.session.mount('https://', HTTPAdapter(max_retries=retry))
        self.session.headers['User-Agent'] = 'BioMolExplorer PubChem retrieval'
        self.last_request = 0

    @staticmethod
    def _complete(endpoint, data, result):
        """A property response must carry every CID that was asked for."""
        if not endpoint.startswith(PROPERTY):
            return True
        expected = set(map(int, str(data['cid']).split(',')))
        returned = {p.get('CID') for p in result.get('PropertyTable', {}).get('Properties', [])}
        return expected == returned

    def _cached(self, endpoint, data, path):
        """A cached response, when there is one and it is readable and complete.

        An unreadable or incomplete file is a miss, not a failure: an earlier
        release could write a truncated property response, and a run that found
        one could only fail, every time, with no way to replace it.
        """
        if not path.is_file():
            return None
        try:
            result = json.loads(path.read_text())
        except (OSError, ValueError):
            return None
        return result if self._complete(endpoint, data, result) else None

    def _request(self, endpoint, data, params=None):
        key = hashlib.sha256(json.dumps([endpoint, data, params], sort_keys=True).encode()).hexdigest()
        path = self.cache_path / (key + '.json')
        components, subject = request_components(endpoint, data, params)
        cached = self._cached(endpoint, data, path)
        if cached is not None:
            self.index.remember(subject, components)
            record(LEDGER, key, 'reused', subject=subject)
            return cached
        reason, difference = self.index.explain(components, subject, exists=path.is_file())
        started = time.monotonic()
        wait_for_slot(self.cache_path / '.request-rate.lock')
        try:
            response = self.session.post(f'{self.BASE_URL}/compound/{endpoint}',
                                         data=data, params=params, timeout=(5, 20))
            if response.status_code == 404:
                result = {}
            else:
                response.raise_for_status()
                result = response.json()
            if not self._complete(endpoint, data, result):
                raise RuntimeError('Incomplete PubChem property response; response was not cached')
            write_json(result, path)
            self.index.remember(subject, components)
            record(LEDGER, key, 'recomputed', reason=reason, seconds=time.monotonic() - started,
                   difference=difference, subject=subject)
            return result
        except requests.RequestException as exc:
            response = getattr(exc, 'response', None)
            status = response.status_code if response is not None else None
            message = f'HTTP {status}' if status is not None else 'falha de conexão ou tempo limite'
            raise RuntimeError(f'Não foi possível concluir a consulta PubChem ({message}), após as tentativas automáticas. '
                               'Tente novamente em alguns minutos; os detalhes estão no log da etapa.') from exc
        finally:
            self.last_request = time.monotonic()

    @staticmethod
    def _identity(smiles):
        from biomolexplorer.molecular_parsing import mol_from_smiles
        mol = mol_from_smiles(smiles) if isinstance(smiles, str) and smiles else None
        if mol is None:
            return None, None
        return Chem.MolToSmiles(mol, isomericSmiles=True), Chem.MolToInchiKey(mol)

    @staticmethod
    def read_chembl(paths):
        rows = []
        for directory in paths:
            for path in sorted(Path(directory).glob('*.csv')):
                for row in pd.read_csv(path).to_dict('records'):
                    structures = row.get('molecule_structures', {})
                    if isinstance(structures, str):
                        try:
                            structures = ast.literal_eval(structures)
                        except (ValueError, SyntaxError):
                            structures = {}
                    structures = structures if isinstance(structures, dict) else {}
                    row['canonical_smiles'] = structures.get('canonical_smiles') or row.get('canonical_smiles')
                    row['InChIKey'] = structures.get('standard_inchi_key') or row.get('InChIKey')
                    rows.append(row)
        return pd.DataFrame(rows)

    def search(self, chembl):
        """Exclude reference CIDs before property retrieval; preserve query provenance.

        Threshold is a search cutoff, not an individual similarity score. Errors
        propagate so an incomplete retrieval is not silently reported as complete.
        Successful API responses are cached for resumable runs.
        """
        if chembl.empty:
            raise ValueError('Nenhum composto de referência disponível para a busca PubChem.')
        references, known_smiles, known_keys = [], set(), set()
        for row in chembl.to_dict('records'):
            smiles, key = self._identity(row.get('canonical_smiles'))
            if not smiles:
                self.logger.warning('Skipping invalid reference SMILES: %s', row.get('molecule_chembl_id'))
                continue
            known_keys.add(key)
            supplied_key = row.get('InChIKey')
            if isinstance(supplied_key, str) and supplied_key:
                known_keys.add(supplied_key)
            if smiles not in known_smiles:
                references.append((row['molecule_chembl_id'], smiles))
            known_smiles.add(smiles)
        if not references:
            raise ValueError('Nenhuma estrutura de referência válida para a busca PubChem.')

        # Resolve every reference structure first, including structures with no hits
        # in their own similarity search, so exclusions apply across all queries.
        excluded = set()
        report_progress('pubchem.references', 0, len(references))
        for index, (_, smiles) in enumerate(references, 1):
            result = self._request('smiles/cids/JSON', {'smiles': smiles})
            excluded.update(result.get('IdentifierList', {}).get('CID', []))
            report_progress('pubchem.references', index, len(references))
        matches = []
        report_progress('pubchem.query', 0, len(references))
        for index, (name, smiles) in enumerate(references, 1):
            result = self._request('fastsimilarity_2d/smiles/cids/JSON', {'smiles': smiles},
                                   {'Threshold': self.threshold, 'MaxRecords': self.max_records})
            cids = result.get('IdentifierList', {}).get('CID', [])
            if len(cids) >= self.max_records:
                self.logger.warning('PubChem result limit reached for %s; results may be truncated', name)
            matches.extend((name, smiles, cid) for cid in dict.fromkeys(cids) if cid not in excluded)
            report_progress('pubchem.query', index, len(references))
        candidates = sorted({cid for _, _, cid in matches})
        records, accepted, new_structures = [], {}, {}
        properties = ('SMILES,ConnectivitySMILES,InChI,InChIKey,MolecularFormula,MolecularWeight,'
                      'Title,IUPACName,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,'
                      'RotatableBondCount,HeavyAtomCount,Charge,ExactMass,IsotopeAtomCount')
        report_progress('pubchem.properties', 0, len(candidates))
        for offset in range(0, len(candidates), 100):
            batch = candidates[offset:offset + 100]
            result = self._request(f'cid/property/{properties}/JSON', {'cid': ','.join(map(str, batch))})
            props = result.get('PropertyTable', {}).get('Properties', [])
            if {p['CID'] for p in props} != set(batch):
                raise RuntimeError('Incomplete PubChem property response; rerun to resume from cache')
            for prop in props:
                smiles, key = self._identity(prop.get('SMILES') or prop.get('IsomericSMILES')
                                             or prop.get('ConnectivitySMILES') or prop.get('CanonicalSMILES'))
                cid = prop['CID']
                existing = new_structures.get(smiles) or new_structures.get(key) or new_structures.get(prop.get('InChIKey'))
                if existing:
                    accepted[cid] = existing
                    continue
                if not smiles or smiles in known_smiles or key in known_keys or prop.get('InChIKey') in known_keys:
                    continue
                known_smiles.add(smiles)
                known_keys.update([key, prop.get('InChIKey')])
                accepted[cid] = cid
                for identity in (smiles, key, prop.get('InChIKey')):
                    if identity:
                        new_structures[identity] = cid
                record={'molecule_chembl_id': f'PUBCHEM{cid}', 'canonical_smiles': smiles,
                                'molecule_properties': {'full_mwt': float(prop['MolecularWeight'])},
                                'source': 'PubChem', 'PubChem_CID': cid, 'InChIKey': prop.get('InChIKey'),
                                'Molecular_Formula': prop.get('MolecularFormula'),
                                'Molecular_Weight': prop.get('MolecularWeight'),
                                'PubChem_Threshold_Percent': self.threshold}
                record.update({key:prop.get(key) for key in ('InChI','Title','IUPACName','XLogP',
                    'HBondDonorCount','HBondAcceptorCount','RotatableBondCount','HeavyAtomCount','Charge','ExactMass','IsotopeAtomCount')})
                record['PubChem_TPSA']=prop.get('TPSA')
                records.append(compound_properties(record,calculate=True,source='PubChem'))
            report_progress('pubchem.properties',
                            min(offset + 100, len(candidates)), len(candidates))
        compounds = pd.DataFrame(records, columns=self.COLUMNS)
        provenance = pd.DataFrame([(name, smiles, accepted[cid], self.threshold) for name, smiles, cid in matches
                                   if cid in accepted], columns=['Query', 'Query_SMILES', 'PubChem_CID',
                                                               'PubChem_Threshold_Percent']).drop_duplicates()
        write_dataframe(compounds, self.output_path / 'compounds.csv')
        write_dataframe(provenance, self.output_path / 'matches.csv')
        return compounds

    def reference(self,kind,value):
        """Resolve a manual SMILES, CID or unambiguous name using PUG REST."""
        value=value.strip() if isinstance(value,str) else ''
        if not value:raise ValueError('Informe um SMILES, CID ou nome para a busca PubChem.')
        if kind=='smiles':
            smiles,key=self._identity(value)
            if not smiles:raise ValueError('Informe um SMILES válido para a busca PubChem.')
            identifier='USER_'+hashlib.sha256(smiles.encode()).hexdigest()[:12]
        else:
            if kind=='cid':
                if not value.isdecimal() or int(value)<1:raise ValueError('Informe um CID PubChem inteiro positivo.')
                cid=int(value)
            elif kind=='name':
                cids=self._request('name/cids/JSON',{'name':value}).get('IdentifierList',{}).get('CID',[])
                if len(cids)!=1:raise ValueError('O nome não identifica um único composto PubChem. Informe seu CID ou SMILES.')
                cid=cids[0]
            else:raise ValueError('Escolha SMILES, CID ou nome para a referência PubChem.')
            props=self._request('cid/property/SMILES,ConnectivitySMILES,InChIKey/JSON',{'cid':str(cid)}).get('PropertyTable',{}).get('Properties',[])
            prop=props[0] if props else {}
            smiles,key=self._identity(prop.get('SMILES') or prop.get('IsomericSMILES') or prop.get('ConnectivitySMILES') or prop.get('CanonicalSMILES'))
            if not smiles:raise ValueError('A referência PubChem não possui um SMILES válido.')
            identifier='PUBCHEM'+str(cid)
        return pd.DataFrame([{'molecule_chembl_id':identifier,'canonical_smiles':smiles,'InChIKey':key}])
