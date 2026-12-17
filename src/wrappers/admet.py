from biomolexplorer.paths import directory, resolve_path, worker_count
from kernel.header_builder import HeaderBuilder

__doc__ = HeaderBuilder.build(

    module_title="ADMET analysis",

   module_description=(
    "Wrapper module for ADMET-based molecular evaluation "
    "functionalities available in the src/caad diretory"
),

    module_version="1.0.0"
)

#----------------------------------------------------------------------------------------------
from pathlib import Path
import pandas as pd
import os
import json
#----------------------------------------------------------------------------------------------

#----------------------------------------------------------------------------------------------
from caad.admet import MoleculeEvaluator, BoiledEggPlotter
from kernel.utilities import fileHandling
from biomolexplorer.visualizations import egg_view, write_view, SUFFIX
#----------------------------------------------------------------------------------------------

# The method recorded on every row, per barrier model. A result keeps the
# strings of the model that produced it: nothing here reclassifies history.
BARRIER_METHODS={
 'local':dict(BBB_method='BioMolExplorer legacy ellipse + penalties v1',
              HIA_method='BioMolExplorer local ellipse v1'),
 'boiled_egg':{},  # classify_barriers_published writes BBB_method and HIA_method itself
}
BARRIER_REPORT={
 'local':dict(BBB='Local legacy ellipse with penalties; not validated BOILED-Egg',
              HIA='Local ellipse approximation; passive permeability only'),
 'boiled_egg':dict(
    BBB='BOILED-Egg BBB contour (Daina-Zoete 2016, Figure S2/Data S2) with RDKit TPSA(S,P) and Crippen logP; no local penalty',
    HIA='BOILED-Egg HIA contour (Daina-Zoete 2016, Figure S1/Data S1) with RDKit TPSA(S,P) and Crippen logP',
    barrier_descriptors='The published contours were trained on the authors OpenBabel WLOGP, which no available implementation reproduces. '
        'Measured over the article own training sets, substituting RDKit descriptors moves MCC from 0.7047 to 0.6943 for HIA and from 0.7853 to 0.6683 for BBB. '
        'The published performance does not apply to these results.'),
}
#----------------------------------------------------------------------------------------------

class ADMETWrapper:

    def __init__(self, base_output_path, base_input_path=None, input_file=None, verbose=0,
                 admet_profile='legacy', admet_mode=None, prediction_backend='rdkit',
                 bbb_target=None, hia_target=None, rule_set=None, max_rule_violations=None,
                 alert_policy=None, alert_catalogs=None, property_limits=None,dataset_origin=None,
                 barrier_model=None):
        from biomolexplorer.admet_config import resolve_config
        self.config=resolve_config(dict(admet_profile=admet_profile,admet_mode=admet_mode,
            prediction_backend=prediction_backend,bbb_target=bbb_target,hia_target=hia_target,
            rule_set=rule_set,max_rule_violations=max_rule_violations,alert_policy=alert_policy,
            alert_catalogs=alert_catalogs,property_limits=property_limits,barrier_model=barrier_model))
        self.base_output_path = base_output_path
        self.set_output_path()

        self.base_input_path = base_input_path
        self.dataset_origin = dataset_origin
        self.csv_files = self.set_input_path(input_file)

        self.evaluator = MoleculeEvaluator()
        from biomolexplorer.admet_descriptors import DescriptorCache
        # Descriptors are checkpointed per molecule (ADR-004); subsets, merges
        # and thresholds are applied outside the cache.
        self.descriptors=DescriptorCache(self.base_output_path,self.evaluator,self.config['alert_catalogs'],
                                         self.config['admet_profile']=='legacy',self.config['barrier_model'])
        self.df_results = None
        self.excluded_count = 0

        self.verbose = 0


    def set_input_path(self, input_file) -> list:

        base_input_path = Path(directory(self.base_input_path))

        if not base_input_path.is_dir():
            raise FileNotFoundError(f"O caminho especificado não existe ou não é um diretório: {self.base_input_path}")

        csv_files = [str(arquivo.name) for arquivo in base_input_path.glob('*.csv')] if input_file is None else [input_file]
        return csv_files


    def set_output_path(self) -> None:
        base_output_path = Path(directory(self.base_output_path))
        if not base_output_path.exists() or not self.base_output_path is None:
           os.makedirs(base_output_path, exist_ok=True)


    def _load_data(self, filename):
        f1 = fileHandling(input_path=self.base_input_path, output_path=self.base_output_path)
        df = f1.csv_to_dataframe(filename)

        missing = {'molecule_chembl_id','canonical_smiles'} - set(df.columns)
        if missing:
            raise ValueError('O CSV de compostos precisa das colunas: ' + ', '.join(sorted(missing)))

        from biomolexplorer.molecule_quality import clean_dataframe
        return clean_dataframe(df,source=str(Path(self.base_input_path)/(filename+'.csv')))


    def run_pipeline(self):
        from biomolexplorer.admet_config import selection_reasons,DESCRIPTORS
        from rdkit import rdBase
        self.total_evaluated=0;self.total_hypothesis_selected=0
        for filename in self.csv_files:
            filename=Path(filename).stem;df_input=self._load_data(filename)
            from biomolexplorer.dataset_identity import output_stem,admet_origin
            origin=self.dataset_origin or admet_origin([Path(self.base_input_path)/(filename+'.csv')])
            filename=output_stem(filename,origin)
            rows=[];self.excluded_count=0
            provider=dict(provider='RDKit',version=rdBase.rdkitVersion,domain_assessment='not_assessed')
            predictions={}
            if self.config['prediction_backend']=='admet_ai' and len(df_input):
                from biomolexplorer.admet_predictors import predict_admet_ai
                predictions,provider=predict_admet_ai(df_input['canonical_smiles'].tolist())
            for _,row in df_input.iterrows():
                smiles=row['canonical_smiles'];properties=self.evaluate_structure(smiles)
                if properties is None:continue
                legacy_toxic=properties.pop('_legacy_toxic')
                result=row.to_dict()
                result.update(properties)
                result.update(PGP=properties['PGP'] if self.config['admet_profile']=='legacy' else 'not_evaluated',
                    **BARRIER_METHODS[self.config['barrier_model']],
                    ADMET_profile=self.config['admet_profile'],Prediction_backend=self.config['prediction_backend'],
                    Barrier_model=self.config['barrier_model'])
                result.update(predictions.get(smiles,{}))
                reasons=selection_reasons(result,self.config)
                if self.config['admet_profile']=='legacy':
                    result['PGP_method']='Legacy descriptor heuristic; not a validated substrate model'
                    if legacy_toxic:reasons.append('Legacy structural exclusion (not measured toxicity)')
                result.update(ADMET_selected=not reasons,ADMET_reasons='; '.join(reasons))
                rows.append(result)
            columns=list(dict.fromkeys([*df_input.columns,*DESCRIPTORS,'BBB','HIA','PGP','BBB_method','HIA_method',
                'StructuralAlert_count','StructuralAlerts','ADMET_warnings','ADMET_profile','Prediction_backend','Barrier_model','ADMET_selected','ADMET_reasons',
                *['Alert_'+name for name in self.config['alert_catalogs']],
                *[key for row in rows for key in row]]))
            evaluated=pd.DataFrame(rows,columns=columns)
            selected=evaluated[evaluated['ADMET_selected']==True].copy()
            self.excluded_count=len(evaluated)-len(selected)
            self.total_evaluated+=len(evaluated);self.total_hypothesis_selected+=len(selected)
            results=selected if self.config['admet_mode']=='filter' else evaluated
            self.df_results=results;self.evaluated=evaluated
            # Preserve every valid molecule and each failed criterion even when filtering.
            evaluated.to_csv(Path(self.base_output_path)/(filename+'_evaluated.csv'),index=False)
            self.generate_plot(results,filename)
            from biomolexplorer.admet_outputs import export_standard,SCHEMA_VERSION
            outputs=export_standard(evaluated,self.config,self.base_output_path,filename)
            metadata=dict(schema_version=SCHEMA_VERSION,outputs=outputs,dataset_origin=origin,output_stem=filename,
                configuration=self.config,provider=provider,rdkit_version=rdBase.rdkitVersion,
                evaluated=len(evaluated),selected=len(selected),output=len(results),
                descriptors=DESCRIPTORS,barrier_model=self.config['barrier_model'],methods=dict(
                    **BARRIER_REPORT[self.config['barrier_model']],
                    ESOL_logS='RDKit ESOL-style refit by Pat Walters, log10 mol/L',
                    logKp='Potts–Guy-style regression with RDKit logP substitution, log10 cm/s',
                    alerts='RDKit PAINS/BRENK/NIH/ZINC/ChEMBL matches; not proof of toxicity'),
                unavailable_without_trained_model=['CYP inhibition/substrate','hERG','AMES','DILI','clearance','half-life','PPBR','VDss'],
                limitations=['No pH-dependent logD/pKa or unbound brain exposure model',
                    'No validated applicability-domain or prediction-interval assessment',
                    'Rules and thresholds are research hypotheses, not efficacy/safety certification'])
            (Path(self.base_output_path)/(filename+'_admet_report.json')).write_text(json.dumps(metadata,ensure_ascii=False,indent=2)+'\n')
        self.descriptors.flush()
        return self.df_results

    def evaluate_structure(self,smiles):
        """Descriptors of one molecule, reused across subsets, merges and runs."""
        return self.descriptors.get(smiles)

    def generate_plot(self, results, filename):
        if results is None:
            raise ValueError("Nenhum dado processado para gerar o gráfico.")
        BoiledEggPlotter.plot(results, self.base_output_path, filename+'_egg.png',
                              self.config['barrier_model'])
        # The model that classified these points is stored with them, so a
        # figure redrawn later cannot be drawn under a model it did not use.
        # Set here rather than inside egg_view: that function sits in the import
        # closure of nearly every operation, and editing it would have moved
        # sixteen cache identities to carry one string.
        write_view(Path(self.base_output_path) / (filename + '_egg' + SUFFIX),
                   dict(egg_view(results, filename + ' · BOILED-Egg'),
                        barrier_model=self.config['barrier_model']))


    def print_summary(self, results):
        if results is None:
            return
        total_valid = len(results)
        print('\n========== SUMMARY ==========')
        print(f'Total molecules input: {total_valid + self.excluded_count}')
        print(f'Compounds outside configured research criteria: {self.excluded_count}')
        print(f'Molecules processed: {total_valid}')
        print(f'BBB+: {len(results[results["BBB"]=="BBB+"])}')
        print(f'BBB-: {len(results[results["BBB"]=="BBB-"])}')
        print(f'HIA+: {len(results[results["HIA"]=="HIA+"])}')
        print('=============================\n')
