"""Human-readable dataset origins from exact, transitive artifact provenance."""
from pathlib import Path

from .artifacts import records


class ResultOrigins:
    def __init__(self, stages, run_id=None, load_run=None):
        self.load_run = load_run
        self.loaded = {run_id}
        self.catalog = {}
        self.by_path = {}
        self.memo = {}
        self.stages = {}
        self.previous = {}
        self.batches = {}
        # Records materialized since the last naming pass.  Naming is a
        # whole-catalog operation, so it runs once per batch of descriptions
        # (see describe_many) rather than once per file.
        self.unnamed = False
        self.add(stages, run_id)

    def add(self, stages, run_id):
        for stage in stages:
            self.stages[(run_id, stage['id'])] = stage
            previous={record['path']:record for record in stage.get('artifact_records',[])}
            batches={str(path):batch for batch in stage.get('batches',[]) for path in batch.get('artifacts',[])}
            self.previous[id(stage)]=previous;self.batches[id(stage)]=batches
            for path in dict.fromkeys(stage.get('artifacts',[])):
                prior=previous.get(path,{})
                origin=prior.get('run_id') or batches.get(path,{}).get('reused_from_run') or stage.get('reused_from_run') or run_id
                key=(origin,stage['id'],path)
                # A run loaded lazily by find() re-registers artifacts that
                # this same pass may already have materialized and memoized.
                # Replacing the record with None strands those routes: the
                # description then reads an unmaterialized entry.
                if self.catalog.get(key,(None,))[0] is None:
                    self.catalog[key]=(None,stage)
                keys=self.by_path.setdefault(path,[])
                if key not in keys:keys.append(key)

    def prime(self, stage_id, run_id, items):
        """Reuse undecorated records() of a whole stage, already computed by
        the caller, instead of materializing them one file at a time."""
        stage=self.stages.get((run_id,stage_id))
        if stage is None:return
        for record in items:
            key=(record['run_id'],stage_id,record['path'])
            if self.catalog.get(key,(True,))[0] is None:
                self.catalog[key]=(dict(record),stage);self.unnamed=True

    def materialize(self,key):
        record,stage=self.catalog[key]
        if record is None:
            prior=self.previous[id(stage)].get(key[2])
            batch=self.batches[id(stage)].get(key[2])
            # The batch is narrowed to this file: records() indexes every
            # artifact of the batches it receives, thousands in a docking batch.
            subset=dict(stage,artifacts=[key[2]],artifact_records=[prior] if prior else [],
                        batches=[dict(batch,artifacts=[key[2]])] if batch else [])
            record=records(subset,key[0],decorate=False)[0]
            self.catalog[key]=(record,stage)
            self.unnamed=True
        return record,stage

    def find(self, reference):
        path = reference.get('path')
        def matches():
            return [key for key in self.by_path.get(path, [])
                    if not reference.get('stage_id') or key[1] == reference['stage_id']]
        candidates = matches()
        run_id = reference.get('run_id')
        exact = [key for key in candidates if key[0] == run_id]
        if exact:
            return exact[0]
        if self.load_run and run_id and run_id not in self.loaded:
            self.loaded.add(run_id)
            run = self.load_run(run_id)
            if run:
                self.add(run['stages'], run_id)
            candidates = matches()
            exact = [key for key in candidates if key[0] == run_id]
            if exact:
                return exact[0]
        return candidates[0] if len(candidates) == 1 else None

    def parents(self, record, stage):
        inputs = record.get('inputs') or {}
        if not inputs:
            batch = self.batches.get(id(stage), {}).get(record['path'], {})
            inputs = {field: [dict(path=str(p), name=Path(p).name) for p in paths]
                      for field, paths in (batch or stage).get('input_files', {}).items()}
        if record.get('operation') == 'graphs' and inputs.get('similarity_path'):
            # Molecular annotation files do not change the origin of the edges.
            inputs = {'similarity_path': inputs['similarity_path']}
        return [ref for rows in inputs.values() for ref in rows]

    def routes(self, key, seen=frozenset()):
        if key in seen:
            return []
        if key in self.memo:
            return self.memo[key]
        record, stage = self.materialize(key)
        config = stage.get('configuration', stage)
        params = config.get('parameters', {})
        step = dict(stage_id=record['stage_id'], stage_name=record['stage_name'],
                    operation=record['operation'], name=record['name'], path=record['path'],
                    run_id=record['run_id'], identifier=params.get('search_term') or
                    record.get('context', {}).get('search_term') or '',
                    target=record.get('context', {}).get('target') or params.get('target') or '')
        parents = self.parents(record, stage)
        paths = []
        for parent in parents:
            parent_key = self.find(parent)
            if parent_key:
                paths.extend(route + [step] for route in self.routes(parent_key, seen | {key}))
            else:
                leaf = dict(stage_id=parent.get('stage_id', parent.get('asset_id', '')),
                            stage_name=parent.get('stage_name', parent.get('name', '')),
                            operation='external', name=parent.get('name', Path(parent.get('path', '')).name),
                            path=parent.get('path', ''), run_id=parent.get('run_id'), identifier='')
                paths.append([leaf, step])
        if not paths:
            paths = [[step]]
        unique = {}
        for route in paths:
            unique[tuple((s['stage_id'], s['path'], s['run_id']) for s in route)] = route
        self.memo[key] = list(unique.values())
        return self.memo[key]

    def describe(self, path, stage_id=None, run_id=None):
        return self.describe_many([path], stage_id, run_id)[0]

    def describe_many(self, paths, stage_id=None, run_id=None):
        """Describe several artifacts of one stage with a single naming pass.

        Every route is materialized first and the catalog is named once, so
        listing a stage costs O(n) namings instead of one whole-catalog pass
        per file.
        """
        resolved = []
        for path in paths:
            key = self.find(dict(path=str(path), stage_id=stage_id, run_id=run_id))
            resolved.append((path, key, self.routes(key) if key is not None else None))
        if self.unnamed:
            from .artifact_naming import name_records
            name_records((record,stage) for record,stage in self.catalog.values() if record is not None)
            self.unnamed = False
        return [self._summary(path, key, routes) for path, key, routes in resolved]

    def _summary(self, path, key, routes):
        if key is None:
            return dict(source_label=Path(path).name, origin=Path(path).name,
                        display_name=Path(path).name, source_trace='', source_routes=[])
        roots = []; branches = []; traces = []
        for route in routes:
            root = route[0]
            label = root['stage_name'] or root['name']
            target=str(root.get('target') or '')
            if target and target not in ('MeuAlvo','Estruturas') and target.casefold() not in label.casefold():
                label+=' · '+target
            if root['identifier'] and str(root['identifier']).casefold() not in label.casefold():
                label += ' · ' + str(root['identifier'])
            if label not in roots:
                roots.append(label)
            branch = ' → '.join(s['stage_name'] + (' · ' + s['name'] if s['operation'] == 'admet' else '')
                                for s in route[1:-1])
            if branch and branch not in branches:
                branches.append(branch)
            traces.append(' → '.join(s['stage_name'] + ' / ' + s['name'] for s in route))
        source = ' + '.join(roots)
        origin = source + (' — ' + ' + '.join(branches) if branches else '')
        scope=''
        # Describing reads the record, so it materializes it instead of
        # assuming an earlier route left it in the catalog.
        record,_=self.materialize(key)
        if record['operation']=='graphs':
            from .graph_exports import subset_label
            scope=subset_label(path)
        from .artifact_naming import human_name
        display=human_name(record)
        return dict(source_label=source, origin=origin, display_name=display, public_name=display,naming=record.get('naming',{}),
                    source_trace='\n'.join(dict.fromkeys(traces)), source_routes=routes)
