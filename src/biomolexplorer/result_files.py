"""Authorized result-file management and dynamic ADMET datasets."""
import csv
import io
import json
import math
import time
from pathlib import Path
from uuid import uuid4

from .i18n import Data,Name
from .workspace import AccessDenied
from .visualizations import MAX_VIEW_BYTES, MAX_GRAPH_BYTES, SUFFIX, egg_view, load_view

# The worker records the method of every class it writes (wrappers/admet.py). A
# class computed here instead, for a file that carries none, has to say so: the
# summary and the compound card would otherwise present it as data of the file,
# and once a second method exists (#111) nothing would tell the two apart.
DISPLAY_SUFFIX = '(computed for display)'
DISPLAY_METHODS = {'BBB': 'BioMolExplorer legacy ellipse + penalties v1 '+DISPLAY_SUFFIX,
                   'HIA': 'BioMolExplorer local ellipse v1 '+DISPLAY_SUFFIX}

FILTERS = {'all': 'Todos os compostos da tabela', 'BBB+': 'Apenas BBB+',
           'BBB-': 'Apenas BBB−', 'HIA+': 'Apenas HIA+', 'HIA-':'Apenas HIA−',
           'selected':'Atendem à hipótese', 'rejected':'Não atendem à hipótese'}


class ResultFiles:
    def __init__(self, store):
        self.store = store

    def clear_project_results(self,token,pid):
        from .clear_results import clear_project_results
        return clear_project_results(self.store,token,pid)

    def _run(self, token, pid, rid):
        run = getattr(self.store,'get_result_run',self.store.get_run)(token, rid)
        if run['project_id'] != pid:
            raise AccessDenied('Resultado de outro projeto.')
        return run

    def origins(self, token, pid, rid, run=None):
        """Origin labels for a run; pass ``run`` when it is already loaded,
        since decoding a large run dominates a dashboard's first paint."""
        from .result_origins import ResultOrigins
        def load(run_id):
            try:return self._run(token,pid,run_id)
            except ValueError:return None
        run=run or load(rid)
        return ResultOrigins(run['stages'],rid,load_run=load)

    def stage(self, token, pid, rid, sid, run=None):
        run = run or self._run(token, pid, rid)
        stage = next((s for s in run['stages'] if s['id'] == sid), None)
        if stage is None:
            raise ValueError('Etapa não encontrada nesta execução.')
        return stage

    def files(self, token, pid, rid, sid, run=None):
        from .molecule_quality import is_quality_report
        run = run or self._run(token, pid, rid)
        stage = self.stage(token, pid, rid, sid, run=run)
        from .artifacts import records
        # Naming is taken from the origins below (naming, public_name and
        # display_name override the record's), so it is not computed twice.
        stage_records=records(stage,rid,decorate=False)
        catalog={r['path']:r for r in stage_records}
        root=self.store.project_dir(pid).resolve()
        paths=[p for name in stage.get('artifacts', [])
               if (p := self.store.scoped_path(pid, name, root)).is_file()
               and not (stage['operation']=='retrieve_structures' and p.name in ('pdb_codes.csv','retrieval_report.json'))
               and not (stage['operation'] == 'admet' and p.suffix.lower() == '.json' and not is_quality_report(p) and not p.name.endswith('_admet_report.json'))]
        origins=self.origins(token,pid,rid,run=run);origins.prime(stage['id'],rid,stage_records)
        sources=origins.describe_many(paths,stage['id'],rid)
        def information(path,source):
            record=catalog[str(path)]
            # In parts, so the presentation can write what is ours in the
            # reader's language without touching their names and selectors.
            # The joined text stays, for whoever reads the line whole.
            description=['Origem: ',Name(source['origin']),Data(' · '+record['selector'])]
            provenance=['Origem: ',Data(source['source_trace']+'\n'),'Execução ',Data(str(record['run_id'] or rid))]
            return dict(record,**source,size=path.stat().st_size,
                        description=''.join(description),description_parts=description,
                        provenance=''.join(provenance),provenance_parts=provenance)
        return [information(path,source) for path,source in zip(paths,sources)]

    def export_name(self,token,pid,rid,sid,filename,*,result_type=None,extension=None,qualifier=None):
        stage=self.stage(token,pid,rid,sid)
        if filename not in stage.get('artifacts',[]) and filename!=stage.get('log_path'):
            raise AccessDenied('Arquivo não autorizado para esta etapa.')
        self.store.scoped_path(pid,filename)
        from .artifact_naming import download_name,name_records
        origins=self.origins(token,pid,rid)
        context=origins.describe(filename,sid,rid)
        if not context.get('naming'):
            from .artifacts import records
            virtual=dict(stage,artifacts=[filename]);record=records(virtual,rid)[0]
            name_records([*origins.catalog.values(),(record,virtual)]);context=record
        return download_name(context,result_type=result_type,extension=extension,qualifier=qualifier)

    def preparation_failures(self,token,pid,rid,sid,filename):
        from .preparation_failures import REPORT_NAME
        stage=self.stage(token,pid,rid,sid);path=self.store.scoped_path(pid,filename)
        if path.name!=REPORT_NAME or str(path) not in stage.get('artifacts',[]):
            raise AccessDenied('Relatório não autorizado para esta etapa.')
        data=self.store.read_file(token,pid,str(path),MAX_VIEW_BYTES)
        return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))

    @staticmethod
    def _pdb_review_signature(path,ligands):
        from hashlib import sha256
        stat=path.stat()
        rows=sorted(tuple(str(r.get(key,'')) for key in ('PDB_CODE','LIGAND','RESNUM','CHAIN','RESOLUTION')) for r in ligands)
        return sha256(json.dumps([stat.st_size,stat.st_mtime_ns,rows]).encode()).hexdigest()

    def pdb_review_statuses(self,token,pid,rid):
        """Read each metadata table once; never parse every selected structure."""
        run=self.store.get_run(token,rid)
        if run['project_id']!=pid:raise AccessDenied('Resultado de outro projeto.')
        result={};tables={}
        for stage in run['stages']:
            if stage['operation']!='retrieve_structures':continue
            artifacts=set(stage.get('artifacts',[]))
            for value in artifacts:
                path=self.store.scoped_path(pid,value);metadata=path.parent/'pdb_codes.csv'
                if path.suffix.lower()!='.pdb' or str(metadata) not in artifacts or not path.is_file():continue
                if metadata not in tables:
                    data=self.store.read_file(token,pid,str(metadata),MAX_VIEW_BYTES)
                    grouped={}
                    for row in csv.DictReader(io.StringIO(data.decode('utf-8-sig'))):
                        grouped.setdefault(row['PDB_CODE'].upper(),[]).append(row)
                    tables[metadata]=grouped
                ligands=tables[metadata].get(path.stem.upper(),[])
                review=stage.get('pdb_reviews',{}).get(str(path),{})
                result[str(path)]=dict(ligands=ligands,reviewed=bool(review and
                    review.get('signature')==self._pdb_review_signature(path,ligands)),reviewed_at=review.get('reviewed_at'))
        return result

    def pdb_ligands(self, token, pid, rid, sid, filename):
        stage=self.stage(token,pid,rid,sid)
        path=self.store.scoped_path(pid,filename)
        if stage['operation']!='retrieve_structures' or str(path) not in stage.get('artifacts',[]) or path.suffix.lower()!='.pdb':
            raise AccessDenied('Estrutura não autorizada para esta etapa.')
        metadata=path.parent/'pdb_codes.csv'
        if str(metadata) not in stage.get('artifacts',[]):raise AccessDenied('Metadados PDB não autorizados.')
        data=self.store.read_file(token,pid,str(metadata),MAX_VIEW_BYTES)
        reader=csv.DictReader(io.StringIO(data.decode('utf-8-sig')))
        from hashlib import sha256
        from .pdb_ligands import analyze_ligands
        text=self.store.read_file(token,pid,str(path),MAX_VIEW_BYTES).decode('utf-8-sig')
        analysis=analyze_ligands(text,path.stem)
        available=[dict(row,RESNUM=str(row['RESNUM'])) for row in analysis['candidates']]
        available.sort(key=lambda r:(r['LIGAND'],int(r['RESNUM']),r['CHAIN'],r['ICODE']))
        ligands=[row for row in reader if row['PDB_CODE'].upper()==path.stem.upper()]
        review=stage.get('pdb_reviews',{}).get(str(path),{})
        return {'pdb_id':path.stem.upper(),'revision':sha256(data).hexdigest(),'resolution':analysis['resolution'],
                'ligands':ligands,'reviewed':bool(review and review.get('signature')==self._pdb_review_signature(path,ligands)),
                'available_ligands':available,
                'recommended_ligands':[r for r in available if r['RECOMMENDED']],
                'triage_available':str(path.parent/'ligand_candidates.csv') in stage.get('artifacts',[])}

    def set_pdb_ligands(self,token,pid,rid,sid,filename,records,revision):
        """Replace one structure's curated ligands, preserving other PDB rows."""
        import re
        from .storage import write_text
        from .stage_cache import artifact_manifest
        path=self.store.scoped_path(pid,filename)
        metadata=path.parent/'pdb_codes.csv'
        backup=None
        changes={}
        try:
            with self.store.change(token,pid,'editor','curate_pdb_ligands','Ligantes revisados: '+path.stem) as db:
                if db.execute("SELECT 1 FROM runs WHERE project_id=? AND status IN ('queued','running')",(pid,)).fetchone():
                    raise ValueError('Aguarde a execução terminar ou pausar antes de editar os ligantes.')
                context=self.pdb_ligands(token,pid,rid,sid,filename)
                if context['revision']!=revision:raise ValueError('Os ligantes foram alterados. Reabra a lista antes de salvar.')
                if not isinstance(records,list) or len(records)>10000:raise ValueError('Lista de ligantes inválida.')
                residues=set()
                for line in self.store.read_file(token,pid,str(path),MAX_VIEW_BYTES).decode().splitlines():
                    if line.startswith(('ATOM  ','HETATM')):
                        residues.add((line[17:20].strip().upper(),int(line[22:26]),line[21:22].strip()))
                curated=[];seen=set()
                with metadata.open(encoding='utf-8-sig',newline='') as stream:
                    reader=csv.DictReader(stream);fields=reader.fieldnames;existing=list(reader)
                for record in records:
                    ligand=str(record.get('LIGAND','')).strip().upper()
                    chain=str(record.get('CHAIN','')).strip()
                    try:number=int(record.get('RESNUM',''))
                    except (TypeError,ValueError):raise ValueError('Informe um número de resíduo inteiro.')
                    if not re.fullmatch(r'[A-Z0-9]{1,5}',ligand) or not re.fullmatch(r'[A-Za-z0-9]',chain):
                        raise ValueError('Informe código do ligante e cadeia válidos.')
                    key=(ligand,number,chain)
                    if key not in residues:raise ValueError('Este ligante/resíduo/cadeia não foi encontrado na estrutura baixada.')
                    if any(r.get('ICODE') for r in context['available_ligands']
                           if (r['LIGAND'],int(r['RESNUM']),r['CHAIN'])==key):
                        raise ValueError('Este resíduo possui código de inserção, não suportado na preparação atual. Selecione outra referência ou normalize a estrutura externamente.')
                    if key in seen:continue
                    seen.add(key)
                    row={k:'' for k in fields}
                    row.update(PDB_CODE=context['pdb_id'],LIGAND=ligand,RESNUM=str(number),CHAIN=chain)
                    if 'RESOLUTION' in fields:row['RESOLUTION']='' if context['resolution'] is None else str(context['resolution'])
                    curated.append(row)
                from .redocking_selection import sync_curated_pairs
                pipeline=json.loads(db.execute('SELECT pipeline FROM projects WHERE id=?',(pid,)).fetchone()[0])
                changes=sync_curated_pairs(pipeline,sid,path,
                    self.stage(token,pid,rid,sid)['artifacts'],
                    [row for row in existing if row['PDB_CODE'].upper()==context['pdb_id']],curated)
                if changes['updated_redocking_stages']:
                    db.execute('UPDATE projects SET pipeline=?,revision=revision+1,updated=? WHERE id=?',
                               (json.dumps(pipeline),time.time(),pid))
                rows=[row for row in existing if row['PDB_CODE'].upper()!=context['pdb_id']]+curated
                stream=io.StringIO(newline='');writer=csv.DictWriter(stream,fieldnames=fields)
                writer.writeheader();writer.writerows(rows)
                backup=metadata.read_text()
                write_text(stream.getvalue(),metadata)
                for run in db.execute('SELECT id,stages FROM runs WHERE project_id=?',(pid,)).fetchall():
                    stages=json.loads(run[1]);changed=False
                    for item in stages:
                        if str(metadata) in item.get('artifacts',[]):
                            item['artifact_manifest']=artifact_manifest(item['artifacts'])
                            item['curated_at']=time.time();changed=True
                            if str(path) in item.get('artifacts',[]):
                                item.setdefault('pdb_reviews',{})[str(path)]={
                                    'signature':self._pdb_review_signature(path,curated),'reviewed_at':time.time()}
                    if changed:db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(stages),run[0]))
        except Exception:
            if backup is not None:write_text(backup,metadata)
            raise
        return dict(self.pdb_ligands(token,pid,rid,sid,filename),**changes)

    @staticmethod
    def _transaction_stage(db,pid,rid,sid):
        """Read authoritative metadata using the deletion's existing transaction.

        Result projections may populate their SQLite cache on a separate
        connection; invoking them here can wait on our own write lock.
        Authorization has already been checked by store.change.
        """
        row=db.execute('SELECT stages FROM runs WHERE id=? AND project_id=?',(rid,pid)).fetchone()
        if row is None:raise AccessDenied('Execução não encontrada ou resultado de outro projeto.')
        stage=next((item for item in json.loads(row[0]) if item['id']==sid),None)
        if stage is None:raise ValueError('Etapa não encontrada nesta execução.')
        return stage

    @staticmethod
    def _renew_md_results(db,pid,sid):
        """Invalidate only this block's completed-pair reuse, not shared prep."""
        row=db.execute('SELECT pipeline FROM projects WHERE id=?',(pid,)).fetchone()
        pipeline=json.loads(row[0]);changed=False
        for stage in pipeline:
            if stage['id']==sid and stage['operation']=='dynamics_dock6':
                stage['result_cache_epoch']=uuid4().hex;changed=True
        if changed:
            db.execute('UPDATE projects SET pipeline=?,revision=revision+1 WHERE id=?',(json.dumps(pipeline),pid))

    def remove(self, token, pid, rid, sid, filename):
        """Audit deletion, invalidate producer caches and restore bytes on failure."""
        backup = path = None
        journal = None
        try:
            with self.store.change(token, pid, 'editor', 'remove_file', 'Arquivo removido: '+Path(filename).name) as db:
                if db.execute("SELECT 1 FROM runs WHERE project_id=? AND status IN ('queued','running','awaiting_input')", (pid,)).fetchone():
                    raise ValueError('Aguarde a execução terminar antes de remover arquivos.')
                stage = self._transaction_stage(db,pid,rid,sid)
                path = self.store.scoped_path(pid, filename)
                if str(path) not in stage.get('artifacts', []) or not path.is_file():
                    raise AccessDenied('Arquivo não autorizado para esta etapa.')
                backup_dir = self.store.project_dir(pid)/'.history'/'.removed'
                backup_dir.mkdir(parents=True, exist_ok=True)
                if str(path) not in self._shared_paths(db,pid,sid):
                    from .result_transactions import ResultTransaction
                    journal = ResultTransaction(self.store,db,pid)
                    backup = backup_dir/uuid4().hex
                    journal.prepare([(path,backup)])
                    journal.move(path,backup)
                    journal.flush()
                for row in db.execute('SELECT id,stages FROM runs WHERE project_id=?', (pid,)).fetchall():
                    stages = json.loads(row[1]); changed = False
                    for item in stages:
                        if item['id']==sid and str(path) in item.get('artifacts', []):
                            self._detach(item,{str(path)})
                            changed = True
                    if changed:
                        from .artifact_registry import register_run
                        register_run(db,pid,row[0],stages)
                        db.execute('UPDATE runs SET stages=? WHERE id=?', (json.dumps(stages), row[0]))
                self._renew_md_results(db,pid,sid)
        except Exception:
            if backup and backup.exists():
                backup.replace(path)
            if journal:journal.finish()
            raise
        self._cleanup_backup(backup)
        if journal:journal.finish()

    def remove_all(self, token, pid, rid, sid):
        """Remove this producer's references; preserve bytes used by other blocks."""
        backups=[];journal=None
        try:
            with self.store.change(token,pid,'editor','remove_stage_results','Resultados da etapa removidos') as db:
                if db.execute("SELECT 1 FROM runs WHERE project_id=? AND status IN ('queued','running','awaiting_input')",(pid,)).fetchone():
                    raise ValueError('Aguarde a execução terminar antes de remover arquivos.')
                stage=self._transaction_stage(db,pid,rid,sid)
                paths={str(self.store.scoped_path(pid,p)) for p in stage.get('artifacts',[])}
                protected=self._shared_paths(db,pid,sid)
                backup_dir=self.store.project_dir(pid)/'.history'/'.removed'
                backup_dir.mkdir(parents=True,exist_ok=True)
                selected=[]
                for filename in sorted(paths):
                    path=Path(filename)
                    if path.is_file() and filename not in protected:
                        backup=backup_dir/uuid4().hex
                        selected.append((path,backup))
                from .result_transactions import ResultTransaction
                journal=ResultTransaction(self.store,db,pid)
                journal.prepare(selected)
                for path,backup in selected:
                    journal.move(path,backup);backups.append((path,backup))
                journal.flush()
                for row in db.execute('SELECT id,stages FROM runs WHERE project_id=?',(pid,)).fetchall():
                    stages=json.loads(row[1]);changed=False
                    for item in stages:
                        if item['id']==sid and paths.intersection(item.get('artifacts',[])):
                            self._detach(item,paths);changed=True
                    if changed:
                        from .artifact_registry import register_run
                        register_run(db,pid,row[0],stages)
                        db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(stages),row[0]))
                self._renew_md_results(db,pid,sid)
        except Exception:
            for path,backup in reversed(backups):
                if backup.exists():backup.replace(path)
            if journal:journal.finish()
            raise
        for _,backup in backups:self._cleanup_backup(backup)
        if journal:journal.finish()
        return len(backups)

    @staticmethod
    def _shared_paths(db,pid,owner):
        protected={r[0] for r in db.execute('SELECT path FROM assets WHERE project_id=?',(pid,))}
        for row in db.execute('SELECT stages FROM runs WHERE project_id=?',(pid,)):
            for item in json.loads(row[0]):
                if item['id']==owner:continue
                protected.update(item.get('artifacts',[]))
                for entry in [item,*item.get('batches',[])]:
                    for paths in entry.get('input_files',{}).values():protected.update(paths)
        return protected

    @staticmethod
    def _detach(item,paths):
        for entry in [item,*item.get('batches',[])]:
            if not paths.intersection(entry.get('artifacts',[])):continue
            entry['artifacts']=[p for p in entry['artifacts'] if p not in paths]
            entry['artifact_manifest']={p:d for p,d in entry.get('artifact_manifest',{}).items() if p not in paths}
            entry['artifact_records']=[r for r in entry.get('artifact_records',[]) if r['path'] not in paths]
            entry['outputs_removed']=True;entry['curated_at']=time.time();entry['reused']=False
            entry.pop('cache_key',None)
            entry.pop('docking_accounting',None)

    def remove_project_results(self,token,pid):
        """Remove generated results, preserving the entire configured pipeline."""
        from .clear_results import clear_project_results
        return clear_project_results(self.store,token,pid,reset_configuration=False)

    @staticmethod
    def _cleanup_backup(backup):
        if backup is not None:
            try:
                backup.unlink(missing_ok=True)
            except OSError:
                # The audited change has committed; a cleanup failure must not
                # undo only its filesystem half. History excludes these backups.
                from .diagnostics import get_logger
                get_logger('backend').warning('Não foi possível limpar uma cópia temporária de arquivo removido.',exc_info=True)

    def admet_datasets(self, token, pid, rid, sid, run=None):
        run = run or self._run(token, pid, rid)
        stage = self.stage(token, pid, rid, sid, run=run)
        root = self.store.project_dir(pid).resolve()
        artifacts = [self.store.scoped_path(pid, p, root) for p in stage.get('artifacts', [])]
        result = []
        for path in artifacts:
            if path.suffix.lower() != '.csv' or not path.is_file():
                continue
            with path.open(encoding='utf-8-sig', newline='') as source:
                columns = set(csv.DictReader(source).fieldnames or [])
            if {'TPSA', 'WLOGP', 'molecule_chembl_id', 'canonical_smiles'} <= columns:
                result.append({'path': str(path), 'name': path.name})
        sources=self.origins(token,pid,rid,run=run).describe_many([item['path'] for item in result],sid,rid)
        for item,source in zip(result,sources):
            item.update(source)
            item['label']=item['display_name']
        return sorted(result,key=lambda item:(item['name'].endswith('_evaluated.csv'),len(item['name']),item['name']))

    @staticmethod
    def _admet_source_stem(path):
        import re
        from .artifact_naming import publication_metadata
        stem=Path(publication_metadata(path).get('legacy_name',Path(path).name)).stem
        return re.sub(r'_(?:evaluated|selected|rejected|alerts|BBB[+-]|HIA[+-]|rules[-_](?:lipinski-veber|lipinski|veber|fragment))$','',stem)

    def admet_alert_page(self,token,pid,rid,sid,filename,offset=0,limit=25,query=''):
        """One authorized, bounded review table per ADMET input, including history."""
        from .admet_config import ALERT_CATALOGS
        from .artifact_naming import output_role
        if type(offset) is not int or offset<0 or type(limit) is not int or not 1<=limit<=100:
            raise ValueError('Página de alertas inválida.')
        datasets=self.admet_datasets(token,pid,rid,sid)
        if filename not in {d['path'] for d in datasets}:raise AccessDenied('Tabela ADMET não autorizada.')
        current=Path(filename);stem=self._admet_source_stem(current)
        related=[Path(d['path']) for d in datasets if Path(d['path']).parent==current.parent and self._admet_source_stem(d['path'])==stem]
        def priority(path):
            role=output_role('admet',path,{})
            return 0 if role.startswith('alerts') else 1 if role=='evaluated' else 2 if role=='compounds' else 3
        path=min(related,key=priority)
        source=io.StringIO(self.store.read_file(token,pid,str(path),MAX_VIEW_BYTES+1).decode('utf-8-sig'))
        reader=csv.DictReader(source);fields=reader.fieldnames or []
        catalogs=[name for name in ALERT_CATALOGS if 'Alert_'+name in fields]
        legacy=not catalogs
        if legacy:
            config=self.stage(token,pid,rid,sid).get('configuration',{}).get('parameters',{})
            catalogs=[name for name in config.get('alert_catalogs',['PAINS','BRENK']) if name in ALERT_CATALOGS]
        rows=[];total=0;query=query.casefold().strip()
        for record in reader:
            identifier=record.get('molecule_chembl_id','');details=record.get('StructuralAlerts','')
            if query and query not in (identifier+' '+details+' '+record.get('canonical_smiles','')).casefold():continue
            if offset<=total<offset+limit:
                flags={name:(name+': ' in details if legacy else str(record.get('Alert_'+name,'')).lower() in ('true','1')) for name in catalogs}
                rows.append(dict(id=identifier,smiles=record.get('canonical_smiles',''),flags=flags,details=details))
            total+=1
        origins=self.origins(token,pid,rid)
        return dict(rows=rows,catalogs=catalogs,total=total,offset=offset,limit=limit,path=str(path),
                    label=origins.describe(str(path),sid,rid)['display_name'])

    def graph_datasets(self,token,pid,rid,sid):
        run=self._run(token,pid,rid)
        stage=self.stage(token,pid,rid,sid,run=run)
        root=self.store.project_dir(pid).resolve()
        result=[]
        for filename in stage.get('artifacts',[]):
            path=self.store.scoped_path(pid,filename,root)
            if not path.name.endswith(SUFFIX) or not path.is_file():continue
            if path.stat().st_size>MAX_GRAPH_BYTES:
                result.append({'path':str(path),'name':path.name+f' · acima do limite de {MAX_GRAPH_BYTES//(1024*1024)} MB','unavailable':True})
                continue
            model=load_view(self.store.read_file(token,pid,str(path),MAX_GRAPH_BYTES+1),max_bytes=MAX_GRAPH_BYTES)
            if model['kind']=='graph':
                result.append({'path':str(path),'name':model['title']})
        from collections import Counter
        titles=Counter(choice['name'] for choice in result)
        for index,choice in enumerate(result,1):
            if titles[choice['name']]>1:choice['name']=f"Análise {index:02d} · "+choice['name']
        sources=self.origins(token,pid,rid,run=run).describe_many([item['path'] for item in result],sid,rid)
        for item,source in zip(result,sources):
            item.update(source)
            # The whole lineage, for the option's tooltip and for searching.
            item['detail']=item['origin']+' — '+item['name']
        from .choice_labels import compact
        for item,label in zip(result,compact([item['detail'] for item in result])):
            item['label']=label
        return result

    def graph_model(self,token,pid,rid,sid,filename):
        stage=self.stage(token,pid,rid,sid)
        path=self.store.scoped_path(pid,filename)
        if str(path) not in stage.get('artifacts',[]) or not path.name.endswith(SUFFIX):
            raise AccessDenied('Grafo não autorizado para esta etapa.')
        content=self.store.read_file(token,pid,str(path),MAX_GRAPH_BYTES+1)
        model=load_view(content,max_bytes=MAX_GRAPH_BYTES)
        if model['kind']!='graph':raise ValueError('Selecione um resultado de grafos.')
        model['dataset_origin']=self.origins(token,pid,rid).describe(path,sid,rid)
        source=model['dataset_origin']['source_label']
        if not model['title'].startswith(source):model['title']=source+' — '+model['title']
        model['network_method']=self.network_method(token,pid,rid,stage)
        # Opening old topology must never start an unbounded MCS search.
        import hashlib
        model['dashboard_context']={'project_id':pid,'run_id':rid,'stage_id':sid,'path':str(path),'sha256':hashlib.sha256(content).hexdigest()}
        return model

    def network_method(self,token,pid,rid,stage):
        """How the relationships of a saved graph were searched.

        The artifact does not record the threshold or the search mode, so they
        are read from the similarity blocks this execution was configured with.
        A producer that left no usable record is reported as such.
        """
        from .bindings import sources
        binding=(stage.get('configuration') or {}).get('bindings',{}).get('similarity_path') or {}
        methods=[]
        for reference in sources(binding):
            if 'stage' not in reference:continue
            try:producer=self.stage(token,pid,reference.get('run_id') or rid,reference['stage'])
            except (ValueError,AccessDenied):continue
            configuration=producer.get('configuration') or {}
            if producer.get('operation')!='similarity' or configuration.get('provided_results'):continue
            parameters=configuration.get('parameters',{})
            threshold,approximate=parameters.get('threshold'),parameters.get('approximate')
            # An absent option is not a known mode: its default has changed.
            method=dict(name=producer.get('name',''),metric=str(parameters.get('metric') or ''),
                threshold=threshold if type(threshold) is int else None,
                approximate=approximate if type(approximate) is bool else None)
            if method not in methods:methods.append(method)
        return methods

    def graph_sources(self,token,pid,rid):
        from .artifact_sources import records
        run=self._run(token,pid,rid)
        result=[]
        origins=self.origins(token,pid,rid,run=run)
        for stage in run['stages']:
            if stage.get('status')!='succeeded':continue
            items=[{key:record[key] for key in ('artifact_id','path','name','stage_id','stage_name','run_id','context')}
                   for record in records(stage,rid) if Path(record['path']).suffix.lower()=='.csv']
            for item,description in zip(items,origins.describe_many([item['path'] for item in items],stage['id'],rid)):
                item.update({key:description[key] for key in ('source_label','origin','display_name','source_trace')})
                result.append(item)
        return result

    def graph_enrichment(self,token,pid,rid,sid,filename,source_id,expected_graph_sha256=None):
        from .molecular_network import enrich
        model=self.graph_model(token,pid,rid,sid,filename)
        if expected_graph_sha256 and expected_graph_sha256!=model['dashboard_context']['sha256']:
            raise ValueError('O resultado do grafo mudou. Atualize o dashboard antes de associar uma fonte.')
        source=next((s for s in self.graph_sources(token,pid,rid) if s['artifact_id']==source_id),None)
        if source is None:raise AccessDenied('Fonte molecular não autorizada para esta execução.')
        path=self.store.scoped_path(pid,source['path'])
        # Fingerprint sources can contain hundreds of MB of bits. Stream CSV
        # rows and retain only matching molecular metadata, never the bit column.
        import hashlib
        digest=hashlib.sha256()
        def lines():
            with path.open('rb') as stream:
                for index,raw in enumerate(stream):
                    digest.update(raw)
                    yield raw.decode('utf-8-sig' if index==0 else 'utf-8')
        result=enrich(model,lines(),source)
        result['source']=dict(source,content_sha256=digest.hexdigest())
        return result

    def _view(self,token,pid,rid,renderer,version,sources,parameters,build):
        """A derived view from the disposable cache (ADR-011).  Callers
        authorize the request first; the run and project revisions are part
        of the key because the run's names label the view."""
        from .view_cache import ViewCache
        revision,_,_,project_revision=self.store.result_revision(token,rid)
        return ViewCache(self.store.project_dir(pid)).get_or_build(renderer,version,sources,parameters,
            [revision,project_revision],build)

    def graph_png(self,token,pid,rid,sid,filename):
        from caad.graph_results import report_png
        stage=self.stage(token,pid,rid,sid)
        path=self.store.scoped_path(pid,filename)
        if str(path) not in stage.get('artifacts',[]) or not path.name.endswith(SUFFIX):
            raise AccessDenied('Grafo não autorizado para esta etapa.')
        return self._view(token,pid,rid,'graph_report_png',1,[path],dict(stage=sid,path=str(path)),
            lambda:report_png(self.graph_model(token,pid,rid,sid,filename)))

    def _graph_view(self,token,pid,rid,sid,filename,renderer,parameters,build):
        """A cached JSON view of an authorized saved graph."""
        from .component_profiles import VERSION,rdkit_version
        stage=self.stage(token,pid,rid,sid);path=self.store.scoped_path(pid,filename)
        if str(path) not in stage.get('artifacts',[]) or not path.name.endswith(SUFFIX):
            raise AccessDenied('Grafo não autorizado para esta etapa.')
        content=self._view(token,pid,rid,renderer,VERSION,[path],
            dict(parameters,stage=sid,path=str(path),rdkit=rdkit_version()),
            lambda:json.dumps(build(self.graph_model(token,pid,rid,sid,filename)),ensure_ascii=False).encode())
        return json.loads(content)

    def graph_profile(self,token,pid,rid,sid,filename,progress=None,cancelled=None):
        """The chemical profile of every component (#96); artifacts stay as they are."""
        from .component_profiles import profile
        return self._graph_view(token,pid,rid,sid,filename,'graph_component_profile',{},
            lambda model:profile(model,progress,cancelled))

    def graph_profile_export(self,token,pid,rid,sid,filename,kind,progress=None,cancelled=None):
        from .component_profiles import profile_csv
        if kind not in ('csv','json'):raise ValueError('Formato de exportação inválido.')
        data=self.graph_profile(token,pid,rid,sid,filename,progress,cancelled)
        return profile_csv(data) if kind=='csv' else json.dumps(data,ensure_ascii=False,indent=2).encode()

    def graph_component_mcs(self,token,pid,rid,sid,filename,component,timeout=10,limit=500,cancelled=None):
        """The MCS of one component, on request."""
        import threading
        from .component_profiles import component_mcs
        return self._graph_view(token,pid,rid,sid,filename,'graph_component_mcs',
            dict(component=component,timeout=timeout,limit=limit),
            lambda model:component_mcs(model,component,timeout,limit,cancelled or threading.Event()))

    def graph_mcc_csv(self,token,pid,rid,sid,filename):
        model=self.graph_model(token,pid,rid,sid,filename)
        allowed=set(model['mcc']);records=[dict(n['properties'],molecule_chembl_id=n['id']) for n in model['nodes'] if n['id'] in allowed]
        fields=list(dict.fromkeys(['molecule_chembl_id','canonical_smiles','degree']+[k for row in records for k in row]))
        stream=io.StringIO(newline='');writer=csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader();writer.writerows(records)
        return stream.getvalue().encode('utf-8')

    def remove_asset(self, token, pid, asset_id):
        backup=path=None
        try:
            with self.store.change(token,pid,'editor','remove_file','Arquivo de entrada removido') as db:
                if db.execute("SELECT 1 FROM runs WHERE project_id=? AND status IN ('queued','running','awaiting_input')",(pid,)).fetchone():
                    raise ValueError('Aguarde a execução terminar antes de remover arquivos.')
                from .bindings import asset_references
                pipeline=json.loads(db.execute('SELECT pipeline FROM projects WHERE id=?',(pid,)).fetchone()[0])
                if any(asset_id in asset_references(stage) for stage in pipeline):
                    raise ValueError('Este arquivo está associado a um bloco. Remova a associação nas configurações do bloco antes de excluir o arquivo.')
                row=db.execute('SELECT path FROM assets WHERE project_id=? AND id=?',(pid,asset_id)).fetchone()
                if row is None:raise AccessDenied('Arquivo não autorizado.')
                path=self.store.scoped_path(pid,row[0])
                if path.is_file():
                    backup_dir=self.store.project_dir(pid)/'.history'/'.removed';backup_dir.mkdir(parents=True,exist_ok=True)
                    backup=backup_dir/uuid4().hex;path.replace(backup)
                db.execute('DELETE FROM assets WHERE project_id=? AND id=?',(pid,asset_id))
        except Exception:
            if backup and backup.exists():backup.replace(path)
            raise
        self._cleanup_backup(backup)

    def admet_report(self,token,pid,rid,sid,filename,run=None,choices=None):
        run=run or self._run(token,pid,rid)
        stage=self.stage(token,pid,rid,sid,run=run)
        if filename not in {c['path'] for c in (choices or self.admet_datasets(token,pid,rid,sid,run=run))}:
            raise AccessDenied('Tabela ADMET não autorizada.')
        path=self.store.scoped_path(pid,filename)
        from .artifact_naming import publication_metadata
        original=publication_metadata(path).get('legacy_name',path.name)
        stems=[Path(original).stem]
        rules=[p+r for r in ('lipinski','veber','lipinski-veber','fragment') for p in ('_rules-','_rules_')]
        for suffix in ('_evaluated','_selected','_rejected','_alerts',*rules,'_BBB+','_BBB-','_HIA+','_HIA-'):
            if Path(original).stem.endswith(suffix):stems.append(Path(original).stem[:-len(suffix)])
        for stem in stems:
            for candidate in stage.get('artifacts',[]):
                report=Path(candidate)
                if report.parent==path.parent and publication_metadata(report).get('legacy_name',report.name)==stem+'_admet_report.json' and report.is_file():
                    return json.loads(self.store.read_file(token,pid,str(report),MAX_VIEW_BYTES+1))
        return None

    def admet_model(self, token, pid, rid, sid, filename, subset='all'):
        if subset not in FILTERS:
            raise ValueError('Filtro ADMET inválido.')
        # One decode of the run serves the authorization, the stage and the
        # report lookup below.
        run = self._run(token, pid, rid)
        choices = self.admet_datasets(token, pid, rid, sid, run=run)
        if filename not in {c['path'] for c in choices}:
            raise AccessDenied('Tabela ADMET não autorizada.')
        path = self.store.scoped_path(pid, filename)
        stage = self.stage(token, pid, rid, sid, run=run)
        model_path = str(path.with_name(path.stem+'_egg'+SUFFIX))
        if model_path in stage.get('artifacts', []) and Path(model_path).is_file():
            model = load_view(self.store.read_file(token, pid, model_path, MAX_VIEW_BYTES+1))
        else:
            import pandas as pd
            model = egg_view(pd.read_csv(io.BytesIO(self.store.read_file(token, pid, filename))), path.stem+' · BOILED-Egg')
        report = self.admet_report(token, pid, rid, sid, filename, run=run, choices=choices)
        # A stored view already declares its model; a view built here from a CSV
        # takes it from the analysis's own report, and falls back to the local
        # heuristic when the file declares nothing. Either way the model comes
        # from the result, never from the configuration open in this session.
        declared = (report or {}).get('barrier_model') or (report or {}).get('configuration', {}).get('barrier_model')
        stored = model.get('barrier_model')
        if stored not in ('local', 'boiled_egg'):
            # A view written before #111 declares nothing, and it was the local
            # heuristic; the report of its own analysis is the only other thing
            # allowed to say otherwise. The configuration open in this session
            # never is.
            model['barrier_model'] = declared if declared in ('local', 'boiled_egg') else 'local'
        nodes = model['nodes']
        # User-supplied results may omit classification columns. Compute missing
        # classifications with the same evaluator used by the ADMET worker.
        if any(not n['properties'].get('BBB') or not n['properties'].get('HIA') for n in nodes):
            from caad.admet import MoleculeEvaluator
            evaluator = MoleculeEvaluator()
            published = model.get('barrier_model') == 'boiled_egg'
            for node in nodes:
                props = node['properties']
                if published:
                    # Filling a gap with the local heuristic inside an analysis
                    # run under the published contours would put two models in
                    # one table, so the model of the file is used for both.
                    extra = evaluator.calculate_properties(props.get('canonical_smiles', ''))
                    if extra is None:
                        continue
                    verdict = evaluator.classify_barriers_published(extra['Mol'])
                    for name in ('HIA', 'BBB'):
                        if not props.get(name):
                            props[name] = verdict[name]
                            props.setdefault(name+'_method', verdict[name+'_method']+' '+DISPLAY_SUFFIX)
                    continue
                if not props.get('HIA'):
                    props['HIA'] = evaluator.classify_hia(node['x'], node['y'])
                    props.setdefault('HIA_method', DISPLAY_METHODS['HIA'])
                if not props.get('BBB'):
                    extra = evaluator.calculate_properties(props.get('canonical_smiles', ''))
                    if extra:
                        def descriptor(name):
                            value=props.get(name)
                            return value if type(value) in (int,float) and math.isfinite(value) else extra[name]
                        props['BBB'] = evaluator.classify_bbb(node['x'], node['y'],
                            descriptor('MW'),descriptor('HBD'),descriptor('RB'))
                        props.setdefault('BBB_method', DISPLAY_METHODS['BBB'])
        if subset in ('selected','rejected'):
            expected=subset=='selected'
            nodes=[n for n in nodes if str(n['properties'].get('ADMET_selected','')).lower()==str(expected).lower()]
        elif subset != 'all':
            nodes = [n for n in nodes if n['properties'].get(subset[:3]) == subset]
        return dict(model,nodes=nodes,title=path.stem+' · '+FILTERS[subset],
                    dataset_origin=next(c for c in choices if c['path']==filename),
                    admet_report=report)

    def admet_summary(self, token, pid, rid, sid, filename, *, limit=20):
        """Counts of one ADMET analysis, read from the table that holds its denominator.

        The file the reader has open is rarely that table: ``admet_datasets``
        sorts ``_evaluated.csv`` last, so the visualization opens the main
        output, which in filter mode holds only the selected compounds.  The
        summary therefore looks for the evaluated table of the same batch and
        says, in ``source``, which one it counted and whether the denominator
        is the batch's or only the open file's.

        The CSV is read as a stream: an evaluated table of a large library
        passes ``MAX_VIEW_BYTES``, and counting must not depend on holding it.
        """
        run = self._run(token, pid, rid)
        choices = self.admet_datasets(token, pid, rid, sid, run=run)
        if filename not in {c['path'] for c in choices}:
            raise AccessDenied('Tabela ADMET não autorizada.')
        if type(limit) is not int or not 1 <= limit <= 100:
            raise ValueError('Limite de motivos inválido.')
        from .admet_summary import summarize
        from .artifact_naming import output_role
        current = Path(filename)
        stem = self._admet_source_stem(filename)
        # Same directory and same source stem: a batch is what one ADMET run
        # wrote, never a filename that merely looks alike elsewhere. This is
        # the rule admet_alert_page already applies to find its review table.
        # The role, not the filename, names the evaluated table, so a published
        # artifact (B01__admet__evaluated.csv) is recognized as readily as the
        # worker's own output (<stem>_evaluated.csv).
        evaluated = next((c['path'] for c in choices
                          if Path(c['path']).parent == current.parent
                          and self._admet_source_stem(c['path']) == stem
                          and output_role('admet', c['path'], {}) == 'evaluated'), None)
        path = self.store.scoped_path(pid, evaluated or filename)
        if not path.is_file():
            raise FileNotFoundError('Arquivo indisponível.')
        with path.open(encoding='utf-8-sig', newline='') as stream:
            reader = csv.DictReader(stream)
            columns = list(reader.fieldnames or [])
            summary = summarize(reader, columns=columns, limit=limit)
        origins = self.origins(token, pid, rid, run=run)
        counted = str(evaluated or filename)
        return dict(summary, columns=columns, source=dict(
            path=counted, label=origins.describe(counted, sid, rid)['display_name'],
            evaluated=evaluated is not None, requested=filename,
            whole_batch=evaluated is not None or output_role('admet', filename, {}) == 'evaluated'),
            admet_report=self.admet_report(token, pid, rid, sid, counted, run=run, choices=choices))

    @staticmethod
    def _composition_paths(filenames):
        """The files of one visualization: distinct, bounded and authorized below."""
        from .admet_composition import LIMIT
        paths = list(filenames) if isinstance(filenames, (list, tuple)) else [filenames]
        if not paths or any(type(path) is not str for path in paths) or len(set(paths)) != len(paths):
            raise ValueError('Seleção de arquivos ADMET inválida.')
        if len(paths) > LIMIT:
            raise ValueError(f'Inclua no máximo {LIMIT} arquivos na mesma visualização.')
        return paths

    def admet_composition(self, token, pid, rid, sid, filenames, subset='all'):
        """One EGG model from the files the reader included in the visualization.

        Each file is read through ``admet_model``, so the authorization, the
        subset filter and the missing-classification repair are the same ones a
        single file receives.  A single included file keeps its own model
        untouched: only the list of what is on screen is added to it.
        """
        paths = self._composition_paths(filenames)
        models = [self.admet_model(token, pid, rid, sid, path, subset) for path in paths]
        from .admet_composition import compose
        composed = compose([dict(path=path, label=model['dataset_origin']['label'], nodes=model['nodes'])
                            for path, model in zip(paths, models)])
        for member, model in zip(composed['members'], models):
            member.update({key: model['dataset_origin'][key] for key in ('source_label', 'origin', 'display_name', 'source_trace')
                           if key in model['dataset_origin']})
        membership = {key: value for key, value in composed.items() if key != 'nodes'}
        # Every included file keeps its own report, named by its path. Electing
        # one as the composition's would describe the others wrongly, but
        # dropping them all left no hypothesis visible at all (#110).
        reports = [dict(path=path, label=model['dataset_origin']['label'], report=model.get('admet_report'))
                   for path, model in zip(paths, models)]
        if len(models) == 1:
            return dict(models[0], composition=membership, admet_reports=reports)
        return dict(models[0], nodes=composed['nodes'], composition=membership, admet_reports=reports,
                    title=f'Composição de {len(models)} análises ADMET · '+FILTERS[subset],
                    # The hypothesis of one file does not describe the others.
                    admet_report=None)

    def admet_comparison(self, token, pid, rid, sid, filenames, subset='all', *, limit=200):
        """What the included analyses share and where they disagree.

        The disagreements come from the composition itself, which already keeps
        both sides of each one; the hypothesis of every file comes from that
        file's own report.  No analysis is elected and no count spans two of
        them.
        """
        if type(limit) is not int or isinstance(limit, bool) or not 1 <= limit <= 1000:
            raise ValueError('Limite de comparação inválido.')
        model = self.admet_composition(token, pid, rid, sid, filenames, subset)
        from .admet_comparison import comparison
        reports = {entry['path']: entry['report'] for entry in model['admet_reports']}
        result = comparison(model['composition'], reports, limit=limit)
        return dict(result, subset=subset, filter=FILTERS[subset],
                    points=len(model['nodes']), title=model['title'])

    def composition_export_name(self, token, pid, rid, sid, filenames, *, result_type=None, extension=None, qualifier=None):
        """One export name for a visualization assembled from several files.

        A single file keeps the name its own artifact already publishes; a
        composition is named after every included file at once, so the download
        cannot be mistaken for the result of one of them.
        """
        paths = self._composition_paths(filenames)
        if len(paths) == 1:
            return self.export_name(token, pid, rid, sid, paths[0], result_type=result_type, extension=extension, qualifier=qualifier)
        stage = self.stage(token, pid, rid, sid)
        if any(path not in stage.get('artifacts', []) for path in paths):
            raise AccessDenied('Arquivo não autorizado para esta etapa.')
        origins = self.origins(token, pid, rid)
        namings = [origins.describe(path, sid, rid).get('naming') or {} for path in paths]
        targets = sorted({target for naming in namings
                          for target in (naming.get('targets') or ([naming['target']] if naming.get('target') else []))})
        sources = sorted({naming['source'] for naming in namings if naming.get('source')})
        from .artifact_naming import aggregate_download_name
        return aggregate_download_name('admet', result_type or 'ADMET', extension or 'csv', targets=targets,
            source=sources[0] if len(sources) == 1 else 'MIX', identifiers=sorted(paths), qualifier=qualifier)

    def admet_composition_csv(self, token, pid, rid, sid, filenames, subset):
        paths = self._composition_paths(filenames)
        if len(paths) == 1:
            return self.admet_csv(token, pid, rid, sid, paths[0], subset)
        from .admet_composition import SET_KEY
        model = self.admet_composition(token, pid, rid, sid, paths, subset)
        fields = list(dict.fromkeys(['molecule_chembl_id', 'canonical_smiles', 'TPSA', 'WLOGP', 'BBB', 'HIA', SET_KEY]+
            [key for node in model['nodes'] for key in node['properties']]))
        stream = io.StringIO(newline=''); writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader(); writer.writerows(node['properties'] for node in model['nodes'])
        return stream.getvalue().encode('utf-8')

    def admet_composition_png(self, token, pid, rid, sid, filenames, subset):
        paths = self._composition_paths(filenames)
        if len(paths) == 1:
            return self.admet_png(token, pid, rid, sid, paths[0], subset)
        if subset not in FILTERS:
            raise ValueError('Filtro ADMET inválido.')
        run = self._run(token, pid, rid)
        authorized = {choice['path'] for choice in self.admet_datasets(token, pid, rid, sid, run=run)}
        if any(path not in authorized for path in paths):
            raise AccessDenied('Tabela ADMET não autorizada.')
        stage = self.stage(token, pid, rid, sid, run=run)
        sources = []
        for filename in paths:
            path = self.store.scoped_path(pid, filename)
            model_path = path.with_name(path.stem+'_egg'+SUFFIX)
            sources.append(path)
            if str(model_path) in stage.get('artifacts', []) and model_path.is_file():
                sources.append(model_path)
        from .egg_plot import egg_png
        return self._view(token, pid, rid, 'admet_egg_composition_png', 1, sources,
            dict(stage=sid, paths=list(paths), subset=subset),
            lambda: egg_png(self.admet_composition(token, pid, rid, sid, paths, subset)))

    def admet_csv(self, token, pid, rid, sid, filename, subset):
        model = self.admet_model(token, pid, rid, sid, filename, subset)
        if subset == 'all':
            return self.store.read_file(token, pid, filename)
        # Existing subset CSVs contain only identifiers and SMILES. Downloads
        # from the explorer keep all properties shown by the interactive graph.
        fields = list(dict.fromkeys(['molecule_chembl_id', 'canonical_smiles', 'TPSA', 'WLOGP', 'BBB', 'HIA']+
            [k for n in model['nodes'] for k in n['properties']]))
        stream = io.StringIO(newline=''); writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader(); writer.writerows(n['properties'] for n in model['nodes'])
        return stream.getvalue().encode('utf-8')

    def admet_png(self, token, pid, rid, sid, filename, subset):
        if subset not in FILTERS:
            raise ValueError('Filtro ADMET inválido.')
        run = self._run(token, pid, rid)
        if filename not in {c['path'] for c in self.admet_datasets(token, pid, rid, sid, run=run)}:
            raise AccessDenied('Tabela ADMET não autorizada.')
        path = self.store.scoped_path(pid, filename)
        stage = self.stage(token, pid, rid, sid, run=run)
        model_path = path.with_name(path.stem+'_egg'+SUFFIX)
        sources = [path]+([model_path] if str(model_path) in stage.get('artifacts', []) and model_path.is_file() else [])
        from .egg_plot import egg_png
        return self._view(token, pid, rid, 'admet_egg_png', 1, sources, dict(stage=sid, path=str(path), subset=subset),
            lambda: egg_png(self.admet_model(token, pid, rid, sid, filename, subset)))
