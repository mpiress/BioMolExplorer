"""Authenticated project storage; authorization is enforced on every public call."""
import hashlib
import hmac
import json
import re
import secrets
import shutil
import sqlite3
import time
from contextlib import contextmanager
from pathlib import Path
from uuid import uuid4

ROLES = {'viewer': 0, 'editor': 1, 'owner': 2}
COLORS = ['#14B8A6', '#6366F1', '#F59E0B', '#F43F5E', '#3B82F6', '#8B5CF6']


class AccessDenied(PermissionError):
    pass


class WorkspaceStore:
    def __init__(self, root, max_upload_bytes=200 * 1024 * 1024):
        self.root = Path(root).expanduser().resolve()
        self.root.mkdir(parents=True, exist_ok=True, mode=0o700)
        self.projects_root = self.root / 'projects'
        self.staging = self.root / 'staging'
        self.projects_root.mkdir(exist_ok=True, mode=0o700)
        self.staging.mkdir(exist_ok=True, mode=0o700)
        self.database = self.root / 'workspace.sqlite3'
        self.max_upload_bytes = max_upload_bytes
        self._enable_concurrent_reads()
        with self.connect() as db:
            db.executescript('''
                CREATE TABLE IF NOT EXISTS users(id TEXT PRIMARY KEY, email TEXT UNIQUE NOT NULL,
                    name TEXT NOT NULL, salt TEXT NOT NULL, password TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS sessions(token TEXT PRIMARY KEY, user_id TEXT REFERENCES users(id), expires REAL NOT NULL);
                CREATE TABLE IF NOT EXISTS remembered_sessions(token TEXT PRIMARY KEY,
                    user_id TEXT REFERENCES users(id), expires REAL NOT NULL, created REAL NOT NULL);
                CREATE TABLE IF NOT EXISTS projects(id TEXT PRIMARY KEY, owner TEXT REFERENCES users(id), name TEXT NOT NULL,
                    description TEXT NOT NULL, color TEXT NOT NULL, tags TEXT NOT NULL, pipeline TEXT NOT NULL,
                    revision INTEGER NOT NULL DEFAULT 0, archived INTEGER NOT NULL DEFAULT 0, deleted INTEGER NOT NULL DEFAULT 0,
                    created REAL NOT NULL, updated REAL NOT NULL);
                CREATE TABLE IF NOT EXISTS members(project_id TEXT REFERENCES projects(id), user_id TEXT REFERENCES users(id),
                    role TEXT NOT NULL, accepted INTEGER NOT NULL DEFAULT 0, PRIMARY KEY(project_id,user_id));
                CREATE TABLE IF NOT EXISTS assets(id TEXT PRIMARY KEY, project_id TEXT REFERENCES projects(id),
                    name TEXT NOT NULL, path TEXT NOT NULL, size INTEGER NOT NULL, kind TEXT NOT NULL, created REAL NOT NULL);
                CREATE TABLE IF NOT EXISTS uploads(id TEXT PRIMARY KEY, project_id TEXT REFERENCES projects(id),
                    user_id TEXT REFERENCES users(id), name TEXT NOT NULL, kind TEXT NOT NULL, expires REAL NOT NULL);
                CREATE TABLE IF NOT EXISTS runs(id TEXT PRIMARY KEY, project_id TEXT REFERENCES projects(id),
                    user_id TEXT REFERENCES users(id), status TEXT NOT NULL, stages TEXT NOT NULL,
                    created REAL NOT NULL, updated REAL NOT NULL, error TEXT);
                CREATE INDEX IF NOT EXISTS runs_project ON runs(project_id,created);
                CREATE INDEX IF NOT EXISTS runs_active_project ON runs(project_id)
                    WHERE status IN ('queued','running','awaiting_input');
                -- Every column of a run but its stages.  created, updated and
                -- error are stored after the stages JSON, so reading them from
                -- the row walks the whole JSON (about 100 ms for a 733 MB run).
                -- Queries name this index with INDEXED BY, since the planner
                -- otherwise prefers the primary key.
                CREATE INDEX IF NOT EXISTS runs_metadata ON runs(id,project_id,user_id,status,created,updated,error);
                CREATE INDEX IF NOT EXISTS assets_project ON assets(project_id);
                CREATE TABLE IF NOT EXISTS project_locations(project_id TEXT PRIMARY KEY REFERENCES projects(id), path TEXT UNIQUE NOT NULL);
                CREATE TABLE IF NOT EXISTS pending_deletions(id TEXT PRIMARY KEY, owner TEXT NOT NULL,
                    original TEXT NOT NULL, parked TEXT NOT NULL, created REAL NOT NULL, uploads TEXT NOT NULL DEFAULT '[]');
                CREATE TABLE IF NOT EXISTS project_history(id TEXT PRIMARY KEY, project_id TEXT REFERENCES projects(id),
                    user_id TEXT, actor_name TEXT NOT NULL, actor_email TEXT NOT NULL, action TEXT NOT NULL,
                    summary TEXT NOT NULL, created REAL NOT NULL, has_before INTEGER NOT NULL);
                CREATE INDEX IF NOT EXISTS history_project ON project_history(project_id,created);
                CREATE TABLE IF NOT EXISTS block_ids(project_id TEXT REFERENCES projects(id),stage_id TEXT NOT NULL,block_id TEXT NOT NULL,PRIMARY KEY(project_id,stage_id));
                CREATE TABLE IF NOT EXISTS execution_preferences(project_id TEXT PRIMARY KEY REFERENCES projects(id) ON DELETE CASCADE,
                    stage_ids TEXT NOT NULL,confirmed INTEGER NOT NULL,updated REAL NOT NULL);
                CREATE TABLE IF NOT EXISTS result_file_transactions(id TEXT PRIMARY KEY,project_id TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS execution_manifests(
                    project_id TEXT NOT NULL,run_id TEXT NOT NULL,stage_id TEXT NOT NULL,
                    schema_version INTEGER NOT NULL,manifest TEXT NOT NULL,updated REAL NOT NULL,
                    PRIMARY KEY(project_id,run_id,stage_id));
                CREATE TABLE IF NOT EXISTS artifact_instances(
                    occurrence_id TEXT NOT NULL,artifact_id TEXT NOT NULL,project_id TEXT NOT NULL,
                    indexed_run_id TEXT NOT NULL,producer_run_id TEXT,stage_id TEXT NOT NULL,block_id TEXT,
                    output_port TEXT,artifact_type TEXT NOT NULL,schema_version INTEGER NOT NULL,
                    storage_path TEXT NOT NULL,content_sha256 TEXT,state TEXT NOT NULL,metadata TEXT NOT NULL,
                    dependencies TEXT NOT NULL,provenance TEXT NOT NULL,created REAL NOT NULL,
                    PRIMARY KEY(project_id,indexed_run_id,occurrence_id));
                CREATE INDEX IF NOT EXISTS artifacts_project_stage ON artifact_instances(project_id,stage_id,indexed_run_id);
                CREATE INDEX IF NOT EXISTS artifacts_content ON artifact_instances(project_id,content_sha256);
                -- The index of this table is declared in catalog_schema: an
                -- index created here as well would come back after a migration
                -- replaced it.
                CREATE TABLE IF NOT EXISTS artifact_entities(
                    project_id TEXT NOT NULL,occurrence_id TEXT NOT NULL,artifact_id TEXT NOT NULL,entity_type TEXT NOT NULL,
                    entity_id TEXT NOT NULL,qualifiers TEXT NOT NULL,metadata TEXT NOT NULL,
                    PRIMARY KEY(project_id,occurrence_id,entity_type,entity_id,qualifiers));
                CREATE TABLE IF NOT EXISTS artifact_entity_indexes(
                    project_id TEXT NOT NULL,occurrence_id TEXT NOT NULL,artifact_id TEXT NOT NULL,content_sha256 TEXT,
                    state TEXT NOT NULL,error TEXT,updated REAL NOT NULL,
                    PRIMARY KEY(project_id,occurrence_id));
                CREATE TABLE IF NOT EXISTS artifact_migration_issues(
                    project_id TEXT NOT NULL,consumer_stage_id TEXT NOT NULL,input_port TEXT NOT NULL,
                    reference_index INTEGER NOT NULL,producer_stage_id TEXT NOT NULL,reason TEXT NOT NULL,details TEXT NOT NULL,
                    PRIMARY KEY(project_id,consumer_stage_id,input_port,reference_index));
            ''')
            from .result_catalog import create_schema
            create_schema(db)
            from .artifact_registry import backfill,migrate_schema
            migrate_schema(db)
            # Ordered catalog migrations run before any indexing, so the
            # backfill below writes into the current schema.
            from .catalog_schema import apply as apply_catalog_schema
            apply_catalog_schema(db)
            backfill(db)
            from .artifact_catalog import backfill_operations
            backfill_operations(db)
            # A claim left by a worker that was killed must not block its
            # signature for the next run.
            from .operation_claims import recover as recover_claims
            recover_claims(db)
            from .semantic_references import migrate_project_references
            for row in db.execute('SELECT id,pipeline FROM projects WHERE deleted=0').fetchall():
                migrate_project_references(db,row['id'],json.loads(row['pipeline']))

        from .project_folders import finish
        try:
            finish(self)
        except (OSError, ValueError):
            import logging
            logging.getLogger(__name__).exception('Não foi possível concluir a limpeza de projetos excluídos.')
        from .result_transactions import recover
        try:recover(self)
        except (OSError,ValueError):
            import logging
            logging.getLogger(__name__).exception('Não foi possível recuperar uma limpeza de resultados interrompida.')

    def project_destination(self, token, name, parent):
        from .project_folders import plan
        return plan(self, token, name, parent)

    def create_project_in_parent(self, token, name, description='', color=COLORS[0], tags=None,
                                 parent=None, confirmation=None):
        from .project_folders import create
        return create(self, token, name, parent, description, color, tags, confirmation)

    def _enable_concurrent_reads(self):
        """Write-ahead logging, so reading a project never waits for its run.

        A rollback journal needs an exclusive lock to commit, so every write of
        an execution stopped the interface that was following it, and the final
        state of a run only became readable when its audit had finished.  The
        mode is a property of the file and survives for every later session.
        Shared memory is not available on every filesystem: a refusal keeps the
        previous mode instead of preventing the workspace from opening.
        """
        try:
            db = sqlite3.connect(self.database, timeout=30)
        except sqlite3.Error:
            return
        try:
            db.execute('PRAGMA journal_mode=WAL')
        except sqlite3.Error:
            pass
        finally:
            db.close()

    @contextmanager
    def connect(self):
        db = sqlite3.connect(self.database, timeout=30)
        db.row_factory = sqlite3.Row
        db.execute('PRAGMA foreign_keys=ON')
        try:
            with db:
                yield db
        finally:
            db.close()

    @staticmethod
    def _password(password, salt):
        return hashlib.scrypt(password.encode(), salt=bytes.fromhex(salt), n=16384, r=8, p=1).hex()

    def register(self, name, email, password):
        name, email = name.strip(), email.strip().lower()
        if not name or len(name) > 100 or not re.fullmatch(r'[^\s@]+@[^\s@]+\.[^\s@]+', email):
            raise ValueError('Informe seu nome e um e-mail válido.')
        if not isinstance(password, str) or not 10 <= len(password) <= 1024:
            raise ValueError('A senha deve ter entre 10 e 1024 caracteres.')
        salt, user_id = secrets.token_hex(16), uuid4().hex
        hashed = self._password(password, salt)
        try:
            with self.connect() as db:
                db.execute('INSERT INTO users VALUES (?,?,?,?,?)', (user_id, email, name, salt, hashed))
        except sqlite3.IntegrityError:
            raise ValueError('Este e-mail já possui uma conta.') from None
        return self.login(email, password)

    def login(self, email, password):
        if not isinstance(password, str) or len(password) > 1024:
            raise AccessDenied('E-mail ou senha inválidos.')
        with self.connect() as db:
            user = db.execute('SELECT * FROM users WHERE email=?', (email.strip().lower(),)).fetchone()
        # Derive even for unknown accounts to avoid a cheap account timing oracle.
        derived = self._password(password, user['salt'] if user else '00' * 16)
        if not user or not hmac.compare_digest(derived, user['password']):
            raise AccessDenied('E-mail ou senha inválidos.')
        token = secrets.token_urlsafe(32)
        with self.connect() as db:
            db.execute('DELETE FROM sessions WHERE expires<?', (time.time(),))
            db.execute('INSERT INTO sessions VALUES (?,?,?)', (self._digest(token), user['id'], time.time() + 8 * 3600))
        return token

    def account_exists(self,email):
        with self.connect() as db:
            return db.execute('SELECT 1 FROM users WHERE email=?',(email.strip().lower(),)).fetchone() is not None

    def reset_password(self,email,password):
        if not isinstance(password,str) or not 10<=len(password)<=1024:
            raise ValueError('A senha deve ter entre 10 e 1024 caracteres.')
        email=email.strip().lower();salt=secrets.token_hex(16)
        hashed=self._password(password,salt)
        with self.connect() as db:
            user=db.execute('SELECT id FROM users WHERE email=?',(email,)).fetchone()
            if user is None:raise ValueError('Não existe uma conta cadastrada com este e-mail.')
            db.execute('UPDATE users SET salt=?,password=? WHERE id=?',(salt,hashed,user['id']))
            db.execute('DELETE FROM sessions WHERE user_id=?',(user['id'],))
            db.execute('DELETE FROM remembered_sessions WHERE user_id=?',(user['id'],))

    def remember_session(self,token,lifetime=30*24*3600):
        user=self.user(token);device=secrets.token_urlsafe(48);now=time.time()
        with self.connect() as db:
            db.execute('DELETE FROM remembered_sessions WHERE expires<?',(now,))
            db.execute('INSERT INTO remembered_sessions VALUES (?,?,?,?)',
                (self._digest(device),user['id'],now+lifetime,now))
        return device

    def resume_remembered(self,device):
        digest=self._digest(device);now=time.time();token=secrets.token_urlsafe(32)
        with self.connect() as db:
            row=db.execute('SELECT user_id FROM remembered_sessions WHERE token=? AND expires>?',
                (digest,now)).fetchone()
            if row is None:raise AccessDenied('A sessão lembrada expirou. Entre novamente.')
            db.execute('INSERT INTO sessions VALUES (?,?,?)',(self._digest(token),row['user_id'],now+8*3600))
        return token

    def forget_remembered(self,device):
        with self.connect() as db:
            db.execute('DELETE FROM remembered_sessions WHERE token=?',(self._digest(device),))

    @staticmethod
    def _digest(token):
        if not isinstance(token,str) or not token:
            raise AccessDenied('Entre na aplicação para continuar.')
        return hashlib.sha256(token.encode()).hexdigest()

    def user(self, token):
        with self.connect() as db:
            user = db.execute('''SELECT u.id,u.name,u.email FROM users u JOIN sessions s ON u.id=s.user_id
                WHERE s.token=? AND s.expires>?''', (self._digest(token), time.time())).fetchone()
        if user is None:
            raise AccessDenied('Sua sessão expirou. Entre novamente.')
        return dict(user)

    def logout(self, token, timeout=30):
        """Revoke a session without inheriting a long-lived transaction."""
        digest = self._digest(token)
        db = sqlite3.connect(self.database, timeout=timeout)
        try:
            db.execute('PRAGMA foreign_keys=ON')
            with db:
                db.execute('DELETE FROM sessions WHERE token=?', (digest,))
        finally:
            db.close()

    def _require_user(self, user_id, project_id, minimum='viewer'):
        with self.connect() as db:
            project = db.execute('SELECT * FROM projects WHERE id=? AND deleted=0', (project_id,)).fetchone()
            member = db.execute('SELECT role FROM members WHERE project_id=? AND user_id=? AND accepted=1',
                                (project_id, user_id)).fetchone()
        role = 'owner' if project and project['owner'] == user_id else member['role'] if member else None
        if project is None or role is None or ROLES[role] < ROLES[minimum]:
            raise AccessDenied('Projeto não encontrado ou acesso não autorizado.')
        result = dict(project)
        from .graph_contract import normalize_legacy_graphs
        result.update(role=role, tags=json.loads(result['tags']), pipeline=normalize_legacy_graphs(json.loads(result['pipeline'])))
        result['directory'] = str(self.project_dir(project_id))
        return result

    def project(self, token, project_id, minimum='viewer'):
        return self._require_user(self.user(token)['id'], project_id, minimum)

    def project_dir(self, project_id, db=None):
        if not re.fullmatch('[a-f0-9]{32}', project_id):
            raise ValueError('Identificador de projeto inválido.')
        if db is None:
            with self.connect() as connection:
                row = connection.execute('SELECT path FROM project_locations WHERE project_id=?', (project_id,)).fetchone()
        else:
            row=db.execute('SELECT path FROM project_locations WHERE project_id=?',(project_id,)).fetchone()
        return Path(row['path']) if row else self.projects_root / project_id

    def create_project(self, token, name, description='', color=COLORS[0], tags=None, directory=None):
        user = self.user(token)
        self._validate_metadata(name, color, tags or [])
        project_id, now = uuid4().hex, time.time()
        if directory is not None and not str(directory).strip():
            raise ValueError('Informe a pasta do projeto.')
        folder = Path(directory).expanduser().absolute() if directory is not None else self.projects_root / project_id
        if folder.resolve() != folder:
            raise ValueError('Escolha uma pasta sem links simbólicos ou segmentos .. no caminho.')
        if folder.exists() and (not folder.is_dir() or any(folder.iterdir())):
            raise ValueError('Escolha uma pasta nova ou vazia para evitar sobrescrever arquivos existentes.')
        with self.connect() as db:
            db.execute('BEGIN IMMEDIATE')
            for row in db.execute('SELECT id FROM projects'):
                other = self.project_dir(row['id'])
                if folder.is_relative_to(other) or other.is_relative_to(folder):
                    raise ValueError('A pasta não pode conter nem pertencer a outro projeto.')
            if self.database.is_relative_to(folder) or folder.is_relative_to(self.staging):
                raise ValueError('Escolha uma pasta exclusiva para os arquivos do projeto.')
            folder.mkdir(parents=True, exist_ok=True, mode=0o700)
            db.execute('INSERT INTO projects VALUES (?,?,?,?,?,?,?,0,0,0,?,?)',
                (project_id, user['id'], name.strip(), description[:4000], color, json.dumps(tags or []), '[]', now, now))
            db.execute('INSERT INTO project_locations VALUES (?,?)', (project_id, str(folder)))
            from .project_state import record
            record(self, db, project_id, user['id'], 'create', 'Projeto criado')
        return self.project(token, project_id)

    @contextmanager
    def change(self, token, project_id, role, action, summary, *, reuse_snapshot=False, compact_runs=True):
        from .project_state import snapshot, record
        user = self.user(token)
        with self.connect() as db:
            db.execute('BEGIN IMMEDIATE')
            self._require_user(user['id'], project_id, role)
            before = snapshot(self, db, project_id,compact_runs=compact_runs)
            yield db
            record(self, db, project_id, user['id'], action, summary, before,reuse_snapshot=reuse_snapshot,
                   compact_runs=compact_runs)

    def history(self, token, project_id):
        self.project(token, project_id)
        with self.connect() as db:
            return [dict(row) for row in db.execute('SELECT * FROM project_history WHERE project_id=? ORDER BY created DESC', (project_id,))]

    def rollback(self, token, project_id, event_id):
        from .project_state import rollback
        return rollback(self, token, project_id, event_id)

    def integrity_report(self, token, project_id, *, content=False, history=False):
        """Read-only integrity assessment of one project (ADR-012); repairs nothing."""
        from .integrity import assess
        self.project(token, project_id, 'owner')
        with self.connect() as db:
            return assess(db, workspace_root=self.root, project_id=project_id, content=content, history=history)

    def export_project(self, token, project_id, version=None):
        from .project_archive import FORMAT_VERSION, export_project
        return export_project(self, token, project_id, version=version or FORMAT_VERSION)

    def import_project(self, token, archive, directory):
        from .project_archive import import_project
        return import_project(self, token, archive, directory)

    @staticmethod
    def _validate_metadata(name, color, tags):
        if not isinstance(name, str) or not name.strip() or len(name) > 120:
            raise ValueError('Dê ao projeto um nome de até 120 caracteres.')
        if color not in COLORS or not isinstance(tags, list) or len(tags) > 20 or not all(isinstance(tag, str) and len(tag) <= 40 for tag in tags):
            raise ValueError('Cor ou tags inválidas.')

    def list_projects(self, token, archived=False):
        user = self.user(token)
        with self.connect() as db:
            ids = db.execute('''SELECT DISTINCT p.id FROM projects p LEFT JOIN members m ON m.project_id=p.id
                WHERE p.deleted=0 AND p.archived=? AND (p.owner=? OR (m.user_id=? AND m.accepted=1)) ORDER BY p.updated DESC''',
                (int(archived), user['id'], user['id'])).fetchall()
        return [self._require_user(user['id'], row['id']) for row in ids]

    def update_project(self, token, project_id, name, description, color, tags, archived=False):
        self.project(token, project_id, 'editor')
        self._validate_metadata(name, color, tags)
        with self.change(token, project_id, 'editor', 'metadata', 'Nome, descrição, tags ou cor alterados') as db:
            db.execute('UPDATE projects SET name=?,description=?,color=?,tags=?,archived=?,updated=? WHERE id=?',
                       (name.strip(), description[:4000], color, json.dumps(tags), int(archived), time.time(), project_id))

    def delete_project(self, token, project_id, expected_directory=None):
        from .project_folders import delete
        delete(self, token, project_id, expected_directory)

    def save_pipeline(self, token, project_id, stages, expected_revision,
                      base_pipeline=None, prune_results=False, confirmation=None,
                      presentation_only=False):
        self.project(token, project_id, 'editor')
        from .semantic_references import migrate_pipeline_references
        stages,_,_=migrate_pipeline_references(stages)
        from .pipeline import validate_pipeline
        validate_pipeline(stages)
        with self.connect() as db:
            existing=db.execute('SELECT pipeline,revision FROM projects WHERE id=?',(project_id,)).fetchone()
        if expected_revision>0 and existing and existing['revision']==expected_revision and json.loads(existing['pipeline'])==stages:
            # An unchanged pipeline is a no-op, unless the caller confirmed the
            # invalidation of results made obsolete by disk changes (curation,
            # edited inputs). Those must still be pruned here.
            if not prune_results or not self.result_removal_plan(token,project_id,stages)['affected']:
                return self.project(token,project_id)
        # MD and pose validation configuration never need to inflate immutable
        # docking execution JSON into the audit snapshot. Keep exact native
        # blobs and rollback semantics while limiting this optimization to a
        # revision that only changes those downstream evaluation blocks.
        compact_md=False
        if existing and existing['revision']==expected_revision:
            before={stage['id']:stage for stage in json.loads(existing['pipeline'])}
            after={stage['id']:stage for stage in stages}
            changed={key for key in before.keys()|after.keys() if before.get(key)!=after.get(key)}
            compact_md=bool(changed) and all(
                all(item is None or item.get('operation') in ('dynamics_dock6','pose_validation') for item in (before.get(key),after.get(key)))
                for key in changed)
        def md_run_versions(connection):
            return [tuple(row) for row in connection.execute('''SELECT r.id,r.updated,r.status,coalesce(v.revision,0)
                FROM runs r LEFT JOIN result_read_versions v ON v.run_id=r.id WHERE r.project_id=? ORDER BY r.id''',(project_id,))]
        md_versions=None;md_history=None
        if compact_md:
            from .result_catalog import read_proofs
            with self.connect() as db:md_versions=md_run_versions(db)
            # Warm compact proofs before BEGIN IMMEDIATE: a cold read model
            # may publish its derived index on a separate connection.
            md_history=[(rid,read_proofs(self,rid) or [],status) for rid,updated,status,revision in md_versions]
        from .result_sync import finish
        moved=[];journal=None
        try:
            # ``compact_runs`` is not asked for here: it is the default since
            # #41.  ``compact_md`` still decides the molecular-dynamics branch
            # below, which is what it was really about.
            with self.change(token, project_id, 'editor', 'pipeline', 'Pipeline e configurações dos blocos alterados',reuse_snapshot=not prune_results) as db:
                current = db.execute('SELECT pipeline,revision FROM projects WHERE id=?', (project_id,)).fetchone()
                if current['revision'] != expected_revision:
                    if base_pipeline is None:
                        raise ValueError('O projeto foi alterado por outro usuário. Reabra-o antes de salvar.')
                    from .project_merge import merge_pipeline
                    from .graph_contract import normalize_legacy_graphs
                    stages = merge_pipeline(base_pipeline, stages, normalize_legacy_graphs(json.loads(current['pipeline'])))
                    validate_pipeline(stages)
                stored_pipeline=json.loads(current['pipeline'])
                if presentation_only:
                    from .result_state import signature
                    previous={stage['id']:signature(stage) for stage in stored_pipeline}
                    candidate={stage['id']:signature(stage) for stage in stages}
                    if any(stage_id not in candidate or candidate[stage_id]!=value for stage_id,value in previous.items()):
                        raise ValueError('Uma alteração científica não pode usar o salvamento somente de apresentação.')
                from .result_sync import plan,apply
                proposal=None
                if presentation_only:
                    proposal=dict(affected=0, active_conflicts=[], pipeline=stages,paths=[], runs=[], confirmation=None)
                elif compact_md and md_run_versions(db)==md_versions:
                    lightweight=plan(db,project_id,stages,self.project_dir(project_id,db),history=md_history)
                    # Only a no-removal decision can use proofs. Pruning must
                    # hydrate complete native records, never serialize proofs
                    # in place of the authoritative execution/provenance JSON.
                    if not lightweight['affected']:proposal=lightweight
                if proposal is None:proposal=plan(db,project_id,stages,self.project_dir(project_id,db))
                if proposal['affected']:
                    if not prune_results:
                        raise ValueError('Confirme a invalidação dos resultados antes de salvar esta alteração.')
                    if confirmation is not None and confirmation!=proposal['confirmation']:
                        raise ValueError('Os resultados foram alterados. Revise a confirmação antes de salvar.')
                    if proposal['active_conflicts'] or db.execute("SELECT 1 FROM runs WHERE project_id=? AND status IN ('queued','running')",(project_id,)).fetchone():
                        raise ValueError('Aguarde ou cancele a execução antes de limpar os resultados.')
                    stages=proposal['pipeline'];validate_pipeline(stages)
                    from .result_transactions import ResultTransaction
                    journal=ResultTransaction(self,db,project_id)
                    apply(self,db,project_id,proposal,moved,journal)
                db.execute('UPDATE projects SET pipeline=?,revision=revision+1,updated=? WHERE id=?',
                    (json.dumps(stages, allow_nan=False), time.time(), project_id))
                from .semantic_references import migrate_project_references
                migrate_project_references(db,project_id,stages)
        except BaseException:
            finish(moved,rollback=True)
            if journal:journal.finish()
            raise
        finish(moved)
        if journal:journal.finish()
        if moved:
            # The pruned results were links to their objects (ADR-013): the
            # bytes only go when the objects go with them.
            from .clear_results import _sweep
            _sweep(self,project_id)
        return self.project(token, project_id)

    def execution_order(self,token,project_id):
        from .execution_order import read
        return read(self,token,project_id)

    def save_execution_order(self,token,project_id,order):
        from .execution_order import save
        return save(self,token,project_id,order)

    def available_results(self,token,project_id,*,include_checkpoints=False,review=False):
        project=self.project(token,project_id)
        from .published_results import catalog
        return list(catalog(self,project_id,project['pipeline'],include_checkpoints=include_checkpoints,compact=review).values())

    def result_removal_plan(self,token,project_id,stages):
        self.project(token,project_id,'editor')
        from .result_sync import plan
        with self.connect() as db:
            history=None
            if any(stage.get('operation') in ('consensus','docking_vina','docking_dock6','docking_gnina','redocking') for stage in stages):
                from .result_catalog import read_proofs
                ids=db.execute('SELECT id,status FROM runs WHERE project_id=?',(project_id,)).fetchall()
                history=((rid,read_proofs(self,rid) or [],status) for rid,status in ids)
            proposal=plan(db,project_id,stages,self.project_dir(project_id,db),history=history)
        return {key:proposal[key] for key in ('affected','shared_preserved','blocks','active_conflicts','confirmation')}

    def invite(self, token, project_id, email, role='viewer'):
        project = self.project(token, project_id, 'owner')
        if role not in ('viewer', 'editor'):
            raise ValueError('Escolha leitor ou editor.')
        with self.change(token, project_id, 'owner', 'invite', f'Convite para {email.strip().lower()} como {role}') as db:
            recipient = db.execute('SELECT id FROM users WHERE email=?', (email.strip().lower(),)).fetchone()
            if not recipient:
                raise ValueError('O convidado precisa criar uma conta antes de receber o convite.')
            if recipient['id'] == project['owner']:
                raise ValueError('Você já é o proprietário.')
            existing = db.execute('SELECT role,accepted FROM members WHERE project_id=? AND user_id=?',
                                  (project_id,recipient['id'])).fetchone()
            if existing and existing['accepted'] and existing['role'] == role:
                raise ValueError('Este usuário já tem acesso ao projeto com essa permissão.')
            db.execute('INSERT INTO members VALUES (?,?,?,0) ON CONFLICT(project_id,user_id) DO UPDATE SET role=excluded.role,accepted=0',
                       (project_id, recipient['id'], role))

    def invitations(self, token):
        user = self.user(token)
        with self.connect() as db:
            return [dict(row) for row in db.execute('''SELECT p.id,p.name,u.name AS owner_name,m.role FROM members m
                JOIN projects p ON p.id=m.project_id JOIN users u ON u.id=p.owner
                WHERE m.user_id=? AND m.accepted=0 AND p.deleted=0''', (user['id'],))]

    def accept_invitation(self, token, project_id, accept=True, expected_role=None):
        user = self.user(token)
        if type(accept) is not bool or expected_role not in (None,'viewer','editor'):
            raise ValueError('Resposta ou permissão do convite inválida.')
        with self.connect() as db:
            db.execute('BEGIN IMMEDIATE')
            pending = db.execute('''SELECT m.role FROM members m JOIN projects p ON p.id=m.project_id
                WHERE m.project_id=? AND m.user_id=? AND m.accepted=0 AND p.deleted=0''',
                (project_id,user['id'])).fetchone()
            if not pending:
                raise AccessDenied('Convite inexistente, revogado ou já respondido.')
            if expected_role is not None and pending['role'] != expected_role:
                raise ValueError('A permissão do convite mudou. Confira o convite atualizado antes de responder.')
            if accept:
                db.execute('UPDATE members SET accepted=1 WHERE project_id=? AND user_id=? AND accepted=0', (project_id, user['id']))
            else:
                db.execute('DELETE FROM members WHERE project_id=? AND user_id=? AND accepted=0', (project_id, user['id']))
            from .project_state import snapshot, record
            # Acceptance is also an attributable project change. Reconstruct its previous membership.
            before = snapshot(self, db, project_id)
            before['members'] = [m for m in before['members'] if m['user_id'] != user['id']] + [
                {'project_id':project_id,'user_id':user['id'],'email':user['email'],'role':pending['role'],'accepted':0}]
            record(self, db, project_id, user['id'], 'invitation', 'Convite aceito' if accept else 'Convite recusado', before)

    def members(self, token, project_id):
        self.project(token, project_id, 'owner')
        with self.connect() as db:
            return [dict(row) for row in db.execute('''SELECT u.id,u.name,u.email,m.role,m.accepted FROM members m
                JOIN users u ON u.id=m.user_id WHERE m.project_id=?''', (project_id,))]

    def revoke(self, token, project_id, user_id):
        self.project(token, project_id, 'owner')
        with self.change(token, project_id, 'owner', 'revoke', 'Acesso de colaborador revogado') as db:
            db.execute('DELETE FROM members WHERE project_id=? AND user_id=?', (project_id, user_id))

    def prepare_upload(self, token, project_id, name, kind):
        user = self.user(token)
        self._require_user(user['id'], project_id, 'editor')
        if Path(name).name != name or not name or '\\' in name or len(name) > 180 or any(c in name for c in '\r\n\x00'):
            raise ValueError('Nome de arquivo inválido.')
        from .import_inputs import KINDS
        if kind not in KINDS:
            raise ValueError('Tipo de arquivo inválido.')
        ticket = uuid4().hex
        with self.connect() as db:
            db.execute('INSERT INTO uploads VALUES (?,?,?,?,?,?)',
                       (ticket, project_id, user['id'], name, kind, time.time() + 600))
        return ticket

    def finish_upload(self, token, ticket):
        user = self.user(token)
        with self.connect() as db:
            row = db.execute('SELECT * FROM uploads WHERE id=? AND user_id=? AND expires>?',
                             (ticket, user['id'], time.time())).fetchone()
        if row is None:
            raise AccessDenied('Envio expirado ou não autorizado.')
        self._require_user(user['id'], row['project_id'], 'editor')
        source = self.staging / ticket
        if source.is_symlink() or not source.is_file() or source.stat().st_size > self.max_upload_bytes:
            source.unlink(missing_ok=True)
            raise ValueError('Arquivo inexistente ou maior que o limite de envio.')
        asset_id = uuid4().hex
        from .input_validation import validate_file
        # Validate with the original filename: the upload ticket has no extension.
        folder = self.project_dir(row['project_id']) / 'assets' / asset_id
        folder.mkdir(parents=True, mode=0o700)
        target = folder / row['name']
        shutil.move(source, target)
        try:
            validate_file(target, row['kind'])
            with self.change(token, row['project_id'], 'editor', 'upload', f'Arquivo fornecido: {row["name"]}') as db:
                db.execute('INSERT INTO assets VALUES (?,?,?,?,?,?,?)',
                           (asset_id, row['project_id'], row['name'], str(target), target.stat().st_size, row['kind'], time.time()))
                db.execute('DELETE FROM uploads WHERE id=?', (ticket,))
        except BaseException:
            shutil.rmtree(folder, ignore_errors=True)
            raise
        return asset_id

    def import_local_file(self, token, project_id, path, kind='other'):
        # Native desktop picker supplies this path; web clients use signed uploads.
        source = Path(path)
        if not source.is_file() or source.stat().st_size > self.max_upload_bytes:
            raise ValueError('Arquivo inexistente ou maior que o limite de envio.')
        ticket = self.prepare_upload(token, project_id, source.name, kind)
        shutil.copyfile(source, self.staging / ticket)
        return self.finish_upload(token, ticket)

    def assets(self, token, project_id):
        self.project(token, project_id)
        with self.connect() as db:
            return [dict(row) for row in db.execute('SELECT id,name,size,kind,created FROM assets WHERE project_id=? ORDER BY created DESC', (project_id,))]

    def asset_path(self, token, project_id, asset_id):
        self.project(token, project_id)
        with self.connect() as db:
            row = db.execute('SELECT path FROM assets WHERE id=? AND project_id=?', (asset_id, project_id)).fetchone()
        if row is None:
            raise AccessDenied('Arquivo não autorizado.')
        return self.scoped_path(project_id, row['path'])

    def scoped_path(self, project_id, path, root=None):
        """Resolve ``path`` inside the project; pass ``root`` (the resolved
        project directory) when checking many paths to avoid one database
        lookup per file."""
        from .paths import within
        resolved = Path(path).resolve()
        if not within(resolved, self.project_dir(project_id).resolve() if root is None else root):
            raise AccessDenied('O caminho deve pertencer ao projeto.')
        return resolved

    def read_file(self, token, project_id, path, max_bytes=None):
        self.project(token, project_id)
        path = self.scoped_path(project_id, path)
        if not path.is_file():
            raise FileNotFoundError('Arquivo indisponível.')
        with path.open('rb') as stream:
            return stream.read(max_bytes) if max_bytes else stream.read()

    def list_runs(self, token, project_id):
        project=self.project(token, project_id)
        from .result_visibility import project_run
        with self.connect() as db:
            return [project_run(self._run_row(row),project['pipeline'],fresh=True) for row in db.execute('SELECT * FROM runs WHERE project_id=? ORDER BY created DESC LIMIT 100', (project_id,))]

    def has_active_run(self,token,project_id,statuses=('queued','running','awaiting_input')):
        """Status-only check; never loads run stage JSON (hundreds of MB per run)."""
        self.project(token,project_id)
        statuses=tuple(statuses)
        with self.connect() as db:
            return db.execute(f"SELECT 1 FROM runs WHERE project_id=? AND status IN ({','.join('?' for _ in statuses)}) LIMIT 1",
                              (project_id,*statuses)).fetchone() is not None

    def get_result_run(self,token,run_id):
        with self.connect() as db:
            owner=db.execute('SELECT project_id FROM runs WHERE id=?',(run_id,)).fetchone()
        if owner is None:raise AccessDenied('Execução não encontrada.')
        project=self.project(token,owner['project_id'])
        from .result_catalog import read_run
        from .result_visibility import project_run
        run=read_run(self,run_id)
        if run is None or run['project_id']!=owner['project_id']:raise AccessDenied('Execução não encontrada.')
        project=self.project(token,owner['project_id'])
        return project_run(run,project['pipeline'],fresh=True)

    def list_result_runs(self,token,project_id,*,limit=20):
        if type(limit) is not int or not 1<=limit<=100:raise ValueError('Limite de execuções inválido.')
        self.project(token,project_id)
        with self.connect() as db:
            ids=[row[0] for row in db.execute('''SELECT id FROM runs WHERE project_id=?
                ORDER BY CASE WHEN status IN ('queued','running','awaiting_input') THEN 0 ELSE 1 END,created DESC LIMIT ?''',(project_id,limit))]
        return [self.get_result_run(token,rid) for rid in ids]

    def review_run(self,token,run_id):
        """State and progress of one execution, without its file descriptors.

        What the progress panel shows is the state of each block.  Reading it
        from the proof projection keeps following a run cheap, however many
        files it has already produced.
        """
        with self.connect() as db:
            row=db.execute('SELECT project_id,user_id,status,created,updated,error FROM runs WHERE id=?',(run_id,)).fetchone()
        if row is None:raise AccessDenied('Execução não encontrada.')
        project=self.project(token,row['project_id'])
        from .result_catalog import read_proofs
        from .result_visibility import project_run
        return project_run(dict(row,id=run_id,stages=read_proofs(self,run_id) or []),project['pipeline'],fresh=True)

    def list_review_runs(self,token,project_id,*,limit=100):
        """Block states of the recent executions, without their file descriptors.

        Finding where a result lives only needs the state of each block.  The
        proof projection answers that from the read model, so a project with
        gigabytes of execution history stays navigable.
        """
        if type(limit) is not int or not 1<=limit<=100:raise ValueError('Limite de execuções inválido.')
        project=self.project(token,project_id)
        from .result_catalog import read_proofs
        from .result_visibility import project_run
        with self.connect() as db:
            rows=[dict(row) for row in db.execute('''SELECT id,user_id,status,created,updated,error FROM runs
                WHERE project_id=? ORDER BY created DESC LIMIT ?''',(project_id,limit))]
        return [project_run(dict(row,project_id=project_id,stages=read_proofs(self,row['id']) or []),project['pipeline'],fresh=True)
                for row in rows]

    def result_revision(self,token,run_id):
        with self.connect() as db:
            row=db.execute('''SELECT r.project_id,r.status,r.updated,coalesce(v.revision,0) AS revision FROM runs r
                INDEXED BY runs_metadata LEFT JOIN result_read_versions v ON v.run_id=r.id WHERE r.id=?''',(run_id,)).fetchone()
        if row is None:raise AccessDenied('Execução não encontrada.')
        project=self.project(token,row['project_id'])
        return row['revision'],row['status'],row['updated'],project['revision']

    @staticmethod
    def _run_row(row):
        result = dict(row)
        result['stages'] = json.loads(result['stages'])
        return result

    def get_run(self, token, run_id):
        with self.connect() as db:
            row = db.execute('SELECT * FROM runs WHERE id=?', (run_id,)).fetchone()
        if row is None:
            raise AccessDenied('Execução não encontrada.')
        project=self.project(token, row['project_id'])
        from .result_visibility import project_run
        return project_run(self._run_row(row),project['pipeline'],fresh=True)
