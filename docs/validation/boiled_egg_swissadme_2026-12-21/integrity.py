"""Is reference.json's extraction sound? TPSA is portable, so it is the probe."""
import json,sys
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
RDLogger.DisableLog('rdApp.*')
sys.path.insert(0,sys.argv[1]+'/src')
from biomolexplorer import boiled_egg
ref=json.load(open(sys.argv[1]+'/src/biomolexplorer/resources/boiled_egg/reference.json'))

print('== A. baseline: as contagens publicadas saem do reference.json? ==')
for which in ('HIA','BBB'):
    data=ref['datasets'][which];name=getattr(boiled_egg,which)
    outcomes=[]
    for mol_name,smiles,tpsa,wlogp,cls in data['molecules']:
        predicted='+' if boiled_egg.inside(name,tpsa,wlogp) else '-'
        outcomes.append((cls,predicted))
    tp=sum(1 for a,p in outcomes if a=='+' and p=='+');tn=sum(1 for a,p in outcomes if a=='-' and p=='-')
    fp=sum(1 for a,p in outcomes if a=='-' and p=='+');fn=sum(1 for a,p in outcomes if a=='+' and p=='-')
    print('  %s  TP=%d TN=%d FP=%d FN=%d   publicado=%s'%(which,tp,tn,fp,fn,ref['datasets'][which].get('published') or boiled_egg.PUBLISHED.get(name)))

print()
print('== B. TPSA do conjunto x TPSA do RDKit (TPSA e portavel) ==')
for which in ('HIA','BBB'):
    rows=ref['datasets'][which]['molecules'];bad=[]
    for mol_name,smiles,tpsa,wlogp,cls in rows:
        mol=Chem.MolFromSmiles(smiles)
        if mol is None:bad.append((mol_name,'SMILES invalido',None,None));continue
        mine=rdMolDescriptors.CalcTPSA(mol,includeSandP=True)
        if abs(mine-tpsa)>0.5:bad.append((mol_name,'',tpsa,mine))
    print('  %s: %d de %d com |delta TPSA| > 0.5'%(which,len(bad),len(rows)))
    for item in bad[:12]:print('     %-40s conjunto=%-8s rdkit=%s'%(item[0],item[2],'%.2f'%item[3] if item[3] is not None else item[1]))
    if len(bad)>12:print('     ... e mais %d'%(len(bad)-12))

print()
print('== C. a gabapentina: o -1.370 e necessario para reproduzir a matriz? ==')
data=ref['datasets']['BBB'];name=boiled_egg.BBB
for label,override in (('conjunto (-1.370)',None),('servico (+1.370)',1.370)):
    outcomes=[]
    for mol_name,smiles,tpsa,wlogp,cls in data['molecules']:
        value=override if (override is not None and mol_name=='Gabapentin') else wlogp
        outcomes.append((cls,'+' if boiled_egg.inside(name,tpsa,value) else '-'))
    tp=sum(1 for a,p in outcomes if a=='+' and p=='+');tn=sum(1 for a,p in outcomes if a=='-' and p=='-')
    fp=sum(1 for a,p in outcomes if a=='-' and p=='+');fn=sum(1 for a,p in outcomes if a=='+' and p=='-')
    print('  %-20s TP=%d TN=%d FP=%d FN=%d'%(label,tp,tn,fp,fn))
