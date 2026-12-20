"""Scientific queries addressed by entity or logical artifact, not by path.

The readers of this platform are correct and they are addressed physically: a
run, a stage and a filename.  That is what ties a dashboard to the storage
layout, and it is what REQ-API-002 asks to remove.

This module is the translation, not a second implementation.  A caller names an
occurrence or a scientific entity; the catalog of PHASE-01 says which artifact
that is; and the existing reader does the parsing and the paging exactly as
before.  The reader is the one the interface already uses for that stage:
``DockingResults`` for docking and consensus, ``CompoundTables`` for compound
tables, ``ResultTables`` for any other published CSV.  Nothing about how a CSV
is read changes here, so no query can disagree with the reader it wraps.

Three properties are preserved rather than reinvented: the ordinal contract of
the index (missing values last, ties in the original order), the verification of
the file stamp on every call, and the authorization check on every call.  ADR-007
records the interface; ADR-006 records why the tables stay CSV.
"""
import base64
import json
from pathlib import Path

from .workspace import AccessDenied

# The interface opens these stages with the docking reader (ui/stage_results.py).
DOCKING_OPERATIONS=('docking_vina','docking_dock6','docking_gnina','consensus')
# Where each source of compounds is retrieved, by the operation that retrieves it.
COMPOUND_SOURCES={'chembl':('retrieve_compounds',),'pubchem':('retrieve_pubchem',),
                  'import':('import_results',)}
# The columns the entity index reads a compound identifier from
# (artifact_registry.index_entities), in the same order.
COMPOUND_COLUMNS=('molecule_chembl_id','PubChem_CID','zinc_id','compound_id')
POSE_FIELDS=('molecule_chembl_id','receptor_id','engine','score','conformer_file','receptor_file')
# The largest page a reader serves (CompoundTables.page).
PAGE_LIMIT=100


class StaleCursor(ValueError):
    """The table changed after the cursor was issued.

    A cursor is bound to the content version of the table, so an append or a
    curation between two pages is reported instead of skipping or repeating
    rows.  The caller starts again from the first page.
    """


def _encode_cursor(state):
    raw=json.dumps(state,sort_keys=True,separators=(',',':')).encode()
    return base64.urlsafe_b64encode(raw).decode().rstrip('=')


def _decode_cursor(cursor):
    try:
        raw=base64.urlsafe_b64decode(cursor+'='*(-len(cursor)%4))
        state=json.loads(raw)
        if not isinstance(state,dict) or set(state)!={'o','v','q','s','a','p'}:raise ValueError
        if type(state['p']) is not int or state['p']<0:raise ValueError
        return state
    except (TypeError,ValueError,UnicodeError):
        raise ValueError('Cursor de paginação inválido.') from None


class QueryService:
    """Entity and artifact addressed access to the project's tables."""

    def __init__(self,store):
        self.store=store
        self._readers={}
        self._kinds={}
        self._stages={}

    # -- readers -----------------------------------------------------------

    def _reader(self,kind):
        reader=self._readers.get(kind)
        if reader is None:
            if kind=='docking':
                from .docking_results import DockingResults as Reader
            elif kind=='compounds':
                from .compound_tables import CompoundTables as Reader
            else:
                from .result_tables import ResultTables as Reader
            # One instance per kind keeps each reader's own bounded caches.
            reader=self._readers[kind]=Reader(self.store)
        return reader

    def _revision(self,run_id):
        with self.store.connect() as db:
            row=db.execute('''SELECT r.updated,r.status,coalesce(v.revision,0) FROM runs r INDEXED BY runs_metadata
                LEFT JOIN result_read_versions v ON v.run_id=r.id WHERE r.id=?''',(run_id,)).fetchone()
        return tuple(row) if row else None

    def _stage_info(self,run_id):
        """Operation and parameters of each stage of a run, without its records.

        The proofs are the compact projection of the run (``result_catalog``),
        so the artifact records — 91.6% of a run's JSON in the largest project
        measured — are never decoded to learn what a stage was.
        """
        revision=self._revision(run_id)
        cached=self._stages.get(run_id)
        if cached and cached[0]==revision:return cached[1]
        from .result_catalog import read_proofs
        stages={stage['id']:stage for stage in read_proofs(self.store,run_id) or []}
        self._stages[run_id]=(revision,stages)
        return stages

    def _operation(self,run_id,stage_id):
        return (self._stage_info(run_id).get(stage_id) or {}).get('operation')

    def _reader_for(self,token,project_id,address):
        """The reader the interface uses for this table.

        The choice depends on the stage's operation, which never changes, and on
        whether the compound reader authorizes the table, which can change with
        the run; it is cached against the run's revision.
        """
        run_id,stage_id,filename=address['run_id'],address['stage_id'],address['filename']
        key=(project_id,run_id,stage_id,filename)
        revision=self._revision(run_id)
        cached=self._kinds.get(key)
        if cached and cached[0]==revision:return self._reader(cached[1])
        if self._operation(run_id,stage_id) in DOCKING_OPERATIONS:kind='docking'
        else:
            try:
                compounds=self._reader('compounds').tables(token,project_id,run_id,stage_id)
                kind='compounds' if any(table['path']==str(Path(filename).resolve()) for table in compounds) else 'results'
            except ValueError:kind='results'
        self._kinds[key]=(revision,kind)
        return self._reader(kind)

    def _catalog(self,token,project_id,minimum='viewer'):
        """Every call checks membership and role before touching the catalog."""
        self.store.project(token,project_id,minimum)

    # -- artifacts ---------------------------------------------------------

    def artifacts(self,token,project_id,*,entity=None,content=None,producer=None,port=None,run_id=None):
        """Artifacts by scientific entity, by content digest or by producer.

        ``entity`` is a ``(type, identifier)`` pair, optionally with qualifiers
        as a third element.
        """
        from . import artifact_catalog
        self._catalog(token,project_id)
        with self.store.connect() as db:
            if entity is not None:
                kind,identifier,*rest=entity
                return artifact_catalog.artifacts_by_entity(db,project_id,kind,identifier,
                    rest[0] if rest else None)
            if content is not None:
                return artifact_catalog.artifacts_by_content(db,project_id,content)
            if producer is not None:
                return artifact_catalog.artifacts_by_producer(db,project_id,producer,run_id,port)
        raise ValueError('Informe uma entidade, um conteúdo ou um produtor na consulta.')

    def content(self,token,project_id,occurrence_id,*,validate=False):
        """Validated content of a logical artifact: the repository of ADR-007.

        The digest is verified against the catalog before the path is returned,
        from the content store when the object is managed and from its published
        location otherwise (``ArtifactManager.resolve``).
        """
        from .artifact_manager import ArtifactManager
        self._catalog(token,project_id)
        return ArtifactManager(self.store,project_id).resolve(occurrence_id,validate=validate)

    def lineage(self,token,project_id,occurrence_id,*,direction='upstream',depth=None):
        """What an artifact was computed from, or what was computed from it."""
        from . import artifact_catalog
        if direction not in ('upstream','downstream'):
            raise ValueError('A direção da linhagem deve ser montante ou jusante.')
        self._catalog(token,project_id)
        with self.store.connect() as db:
            walk=artifact_catalog.upstream if direction=='upstream' else artifact_catalog.downstream
            return walk(db,project_id,occurrence_id,depth)

    def provenance(self,token,project_id,occurrence_id):
        """The producing operation, its inputs, its software and its run."""
        from .artifact_manager import ArtifactManager
        self._catalog(token,project_id)
        return ArtifactManager(self.store,project_id).provenance(occurrence_id)

    # -- tables ------------------------------------------------------------

    def locate(self,token,project_id,occurrence_id):
        """The physical address of a logical artifact, resolved in one place.

        This is the only function here that knows a run, a stage and a file
        name exist.  Everything else addresses an occurrence.
        """
        self._catalog(token,project_id)
        with self.store.connect() as db:
            rows=[dict(row) for row in db.execute('''SELECT indexed_run_id,stage_id,storage_path,
                    artifact_type,output_port,content_sha256 FROM artifact_instances
                WHERE project_id=? AND occurrence_id=? ORDER BY created''',(project_id,occurrence_id))]
        if not rows:
            raise LookupError('A ocorrência não está no catálogo do projeto.')
        row=next((value for value in rows if Path(value['storage_path']).is_file()),rows[0])
        # The reader resolves its file inside the project, so the address it
        # needs is the stored path itself, which it re-checks against the
        # project root and against the stage's authorized tables.
        return {'run_id':row['indexed_run_id'],'stage_id':row['stage_id'],
                'filename':row['storage_path'],'name':Path(row['storage_path']).name,
                'artifact_type':row['artifact_type'],
                'output_port':row['output_port'],'content_sha256':row['content_sha256']}

    def table(self,token,project_id,occurrence_id,*,offset=0,limit=25,query='',
              sort_by=None,ascending=True,columns=None,cursor=None):
        """One page of a table, addressed by its occurrence.

        The paging, the ordering contract and the stamp verification are the
        reader's; this adds the logical addressing, an optional projection of
        the columns the caller wants to receive, and a cursor.

        The cursor is the keyset of the ordinal contract.  With missing values
        last and ties in the original order, the order of a view is a total
        order fixed by the content version, the search and the sort; the
        position in that order is therefore a key.  The cursor carries the
        version, and a page served from another version raises ``StaleCursor``
        rather than shifting rows between pages.
        """
        if columns is not None and (not isinstance(columns,(list,tuple))
                                    or any(not isinstance(name,str) for name in columns)):
            raise ValueError('As colunas pedidas devem ser uma lista de nomes.')
        state=None
        if cursor is not None:
            state=_decode_cursor(cursor)
            if state['o']!=occurrence_id:
                raise ValueError('O cursor pertence a outra tabela.')
            if offset or query or sort_by is not None:
                raise ValueError('Com um cursor, a busca, a ordenação e a posição vêm dele.')
            offset,query,sort_by,ascending=state['p'],state['q'],state['s'],state['a']
        address=self.locate(token,project_id,occurrence_id)
        reader=self._reader_for(token,project_id,address)
        page=reader.page(token,project_id,address['run_id'],address['stage_id'],
            address['filename'],offset=offset,limit=limit,query=query,sort_by=sort_by,ascending=ascending)
        if state is not None and page['version']!=state['v']:
            raise StaleCursor('A tabela mudou desde a página anterior. Recomece a paginação.')
        page['occurrence_id']=occurrence_id
        page['artifact_type']=address['artifact_type']
        page['content_sha256']=address['content_sha256']
        following=offset+len(page['rows'])
        page['next_cursor']=_encode_cursor({'o':occurrence_id,'v':page['version'],'q':query,
            's':sort_by,'a':ascending,'p':following}) if page['rows'] and following<page['matched'] else None
        if columns is not None:
            missing=[name for name in columns if name not in page['columns']]
            if missing:
                raise ValueError('A tabela não contém as colunas pedidas: '+', '.join(missing))
            wanted=list(dict.fromkeys(columns))
            # The projection bounds what crosses this interface.  What bounds
            # the reading is the page itself: the index returns the rows of one
            # page, never the whole table.
            page['columns']=wanted
            page['rows']=[dict(row,properties={name:row['properties'].get(name) for name in wanted})
                          for row in page['rows']]
        return page

    def _matching(self,token,project_id,occurrence_id,identifier,columns):
        """Every row of a table whose identifier columns hold ``identifier``.

        The readers search by substring, so ``CHEMBL1`` also finds
        ``CHEMBL10``; the pages of the search are walked to the end and the
        exact matches kept, so a near match can never push an exact one past
        the first page.  The walk uses a cursor, so it cannot mix versions.
        """
        found=[];cursor=None
        while True:
            if cursor is None:
                page=self.table(token,project_id,occurrence_id,limit=PAGE_LIMIT,query=identifier)
            else:
                page=self.table(token,project_id,occurrence_id,limit=PAGE_LIMIT,cursor=cursor)
            for row in page['rows']:
                if any(str(row['properties'].get(column) or '').strip()==identifier for column in columns):
                    found.append((page['version'],row))
            cursor=page['next_cursor']
            if cursor is None:return found

    def rows_by_id(self,token,project_id,occurrence_id,identifiers,*,column='molecule_chembl_id',limit=100):
        """Batch retrieval: the rows whose column matches one of the identifiers.

        The search of a compound table covers the compound code and the SMILES
        (``CompoundTables.page``), so ``column`` must be the code there; a
        generic table is searched in every column.  A batch larger than
        ``limit`` is refused rather than silently truncated.
        """
        if not isinstance(identifiers,(list,tuple,set)) or not identifiers:
            raise ValueError('Informe pelo menos um identificador na busca em lote.')
        wanted=[str(value) for value in dict.fromkeys(identifiers)]
        if len(wanted)>limit:
            raise ValueError('Peça até {0} identificadores por chamada.'.format(limit))
        found={}
        for identifier in wanted:
            matches=self._matching(token,project_id,occurrence_id,identifier,(column,))
            if matches:found[identifier]=matches[0][1]
        # The order the caller asked for, with what was not found left out.
        return [found[identifier] for identifier in wanted if identifier in found]

    def remove_row(self,token,project_id,occurrence_id,index,expected_version):
        """Curation through the logical address: the reader's audited removal.

        Edit permission is the reader's check, made before anything is read: a
        viewer is refused, and a table that is read-only for its stage stays so.
        """
        address=self.locate(token,project_id,occurrence_id)
        reader=self._reader_for(token,project_id,address)
        return reader.remove(token,project_id,address['run_id'],address['stage_id'],
            address['filename'],index,expected_version)

    # -- scientific queries ------------------------------------------------

    def entity_rows(self,token,project_id,compound,*,operations=None,where=None,limit=500):
        """Rows about one compound across the project's tables.

        The catalog says which tables mention the compound (REQ-CAT-003); the
        reader of each table returns its rows.  ``operations`` keeps the tables
        of those stages, and ``where`` keeps the rows whose columns hold the
        given values.  The result says whether it is complete, because
        ``limit`` bounds it.
        """
        if where is not None and not isinstance(where,dict):
            raise ValueError('Os filtros devem ser um dicionário de colunas e valores.')
        compound=str(compound).strip()
        if not compound:raise ValueError('Informe o composto da consulta.')
        candidates=[row for row in self.artifacts(token,project_id,entity=('compound',compound))
                    if row['storage_path'].lower().endswith('.csv')]
        rows=[]
        for artifact in candidates:
            operation=self._operation(artifact['indexed_run_id'],artifact['stage_id'])
            if operations is not None and operation not in operations:continue
            try:
                matches=self._matching(token,project_id,artifact['occurrence_id'],compound,COMPOUND_COLUMNS)
            except AccessDenied:
                # The catalog lists every published file; a table its stage does
                # not expose to users stays unexposed here too.
                continue
            for version,row in matches:
                if where and any(str(row['properties'].get(key))!=str(value) for key,value in where.items()):continue
                if len(rows)>=limit:return {'rows':rows,'complete':False}
                rows.append({'occurrence_id':artifact['occurrence_id'],'run_id':artifact['indexed_run_id'],
                    'stage_id':artifact['stage_id'],'operation':operation,'version':version,
                    'index':row['index'],'properties':row['properties']})
        return {'rows':rows,'complete':True}

    def docking_scores(self,token,project_id,compound,*,receptor=None,engine=None,limit=500):
        """Docking scores of a compound, optionally against one receptor or engine."""
        where={key:value for key,value in (('receptor_id',receptor),('engine',engine)) if value is not None}
        return self.entity_rows(token,project_id,compound,operations=('docking_vina','docking_dock6','docking_gnina'),
            where=where or None,limit=limit)

    def consensus_rows(self,token,project_id,compound,*,receptor=None,limit=500):
        """Consensus rows of a compound, optionally for one receptor."""
        return self.entity_rows(token,project_id,compound,operations=('consensus',),
            where={'receptor_id':receptor} if receptor is not None else None,limit=limit)

    def poses(self,token,project_id,compound,*,receptor=None,limit=500):
        """Docked poses of a compound, by receptor.

        A pose is the row of a docking table that names its conformer file; the
        row's ordinal and version are what ``DockingResults.pose`` takes to
        render it, so a viewer can open any pose returned here.
        """
        result=self.docking_scores(token,project_id,compound,receptor=receptor,limit=limit)
        poses=[dict({key:row[key] for key in ('occurrence_id','run_id','stage_id','operation','version','index')},
                    **{field:row['properties'].get(field) for field in POSE_FIELDS})
               for row in result['rows'] if row['properties'].get('conformer_file')]
        return {'rows':poses,'complete':result['complete']}

    def compounds(self,token,project_id,*,target=None,source=None):
        """Compound tables by the target they were retrieved for, or by source.

        ``target`` is the term a retrieval searched for (a ChEMBL target such as
        ``CHEMBL220``, or the name given to imported results); ``source`` is
        ``chembl``, ``pubchem`` or ``import``.  The tables are returned as
        occurrences, to be paged with ``table``: a target can hold millions of
        rows, and nothing here reads one.
        """
        if source is not None and source not in COMPOUND_SOURCES:
            raise ValueError('Fonte de compostos desconhecida: '+str(source))
        operations=COMPOUND_SOURCES[source] if source else tuple(name for group in COMPOUND_SOURCES.values() for name in group)
        self._catalog(token,project_id)
        with self.store.connect() as db:
            stages=db.execute('''SELECT DISTINCT indexed_run_id,stage_id FROM artifact_instances
                WHERE project_id=? ORDER BY indexed_run_id,stage_id''',(project_id,)).fetchall()
        reader=self._reader('compounds');found=[]
        for run_id,stage_id in stages:
            stage=self._stage_info(run_id).get(stage_id) or {}
            if stage.get('operation') not in operations:continue
            parameters=stage.get('parameters') or {}
            term=parameters.get('search_term',parameters.get('target'))
            if target is not None and str(term or '').casefold()!=str(target).casefold():continue
            try:tables=reader.tables(token,project_id,run_id,stage_id)
            except ValueError:continue
            if not tables:continue
            with self.store.connect() as db:
                occurrences={str(Path(row[0]).resolve()):row[1] for row in db.execute('''SELECT storage_path,occurrence_id
                    FROM artifact_instances WHERE project_id=? AND stage_id=? AND indexed_run_id=?''',
                    (project_id,stage_id,run_id))}
            for table in tables:
                occurrence=occurrences.get(table['path'])
                if occurrence is None:continue
                found.append({'occurrence_id':occurrence,'run_id':run_id,'stage_id':stage_id,
                    'operation':stage['operation'],'target':term,'name':table['name'],
                    'integrated':table['integrated']})
        return found

    # -- visualizations (ADR-011) ------------------------------------------

    def _visual(self,token,project_id,occurrence_id,operations):
        """The physical address of an occurrence produced by one of ``operations``."""
        address=self.locate(token,project_id,occurrence_id)
        if self._operation(address['run_id'],address['stage_id']) not in operations:
            raise ValueError('A ocorrência não pertence a este tipo de resultado.')
        return address

    def graph(self,token,project_id,occurrence_id):
        """Nodes, edges, components and the MCC of a graph result."""
        from .result_files import ResultFiles
        address=self._visual(token,project_id,occurrence_id,('graphs',))
        return ResultFiles(self.store).graph_model(token,project_id,address['run_id'],address['stage_id'],address['filename'])

    def graph_png(self,token,project_id,occurrence_id):
        """The graph report image, from the visualization cache."""
        from .result_files import ResultFiles
        address=self._visual(token,project_id,occurrence_id,('graphs',))
        return ResultFiles(self.store).graph_png(token,project_id,address['run_id'],address['stage_id'],address['filename'])

    def md_pairs(self,token,project_id,occurrence_id):
        """The receptor-ligand pairs of a molecular dynamics stage.

        Any artifact of the stage addresses it; the pairs are those the
        current block still selects, as the dashboard shows them.
        """
        from .md_results import MDResults
        address=self._visual(token,project_id,occurrence_id,('dynamics_dock6',))
        return MDResults(self.store).pairs(token,project_id,address['run_id'],address['stage_id'])

    def md_dashboard(self,token,project_id,occurrence_id,pair):
        """Analysis, protocol and energies of one molecular dynamics pair."""
        from .md_results import MDResults
        address=self._visual(token,project_id,occurrence_id,('dynamics_dock6',))
        return MDResults(self.store).dashboard(token,project_id,address['run_id'],address['stage_id'],pair)
