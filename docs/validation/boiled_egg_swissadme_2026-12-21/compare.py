"""Three-way comparison: SwissADME today, this project, and the 2016 paper."""
import csv,json,sys
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
RDLogger.DisableLog('rdApp.*')
sys.path.insert(0,sys.argv[1]+'/src')
from biomolexplorer import boiled_egg

root=sys.argv[1]
folder=root+'/docs/validation/boiled_egg_swissadme_2026-12-21/'
service=list(csv.DictReader(open(folder+'swissadme_export.csv',encoding='utf-8')))
key=list(csv.DictReader(open(folder+'submission_key.csv',encoding='utf-8')))
assert len(service)==len(key)==15,(len(service),len(key))

print('== 1. identidade das linhas ==')
bad=[]
for s,k in zip(service,key):
    a=Chem.MolFromSmiles(s['Canonical SMILES']);b=Chem.MolFromSmiles(k['smiles'])
    same=Chem.MolToSmiles(a)==Chem.MolToSmiles(b)
    if not same:bad.append(k['name'])
    print('%-3s %-26s %-12s SMILES %s  formula %s'%(
        k['molecule_number'],k['name'],s['Molecule'],'igual' if same else 'DIFERE',
        'igual' if s['Formula']==rdMolDescriptors.CalcMolFormula(b) else 'DIFERE'))
print('divergencias:',bad or 'nenhuma')

print()
print('== 2. WLOGP e TPSA: servico x projeto x artigo ==')
print('%-3s %-26s %8s %8s %8s | %8s %8s %8s'%('#','name','WL_serv','logP_nos','WL_art','TPSA_s','TPSA_n','TPSA_a'))
for s,k in zip(service,key):
    art=k['wlogp_published_bbb'] or k['wlogp_published_hia'] or ''
    arta=k['tpsa_published_bbb'] or k['tpsa_published_hia'] or ''
    print('%-3s %-26s %8s %8s %8s | %8s %8s %8s'%(
        k['molecule_number'],k['name'],s['WLOGP'],'%.3f'%float(k['logp_biomolexplorer']),art or '--',
        s['TPSA'],k['tpsa_biomolexplorer'],arta or '--'))

print()
print('== 3. classe publicada x saida do servico (so as que tem gabarito) ==')
print('%-3s %-26s %-18s %-18s %s'%('#','name','HIA art / GI serv','BBB art / BBB serv','veredito'))
agree=dis=0
for s,k in zip(service,key):
    lines=[]
    if k['hia_published']:
        serv='+' if s['GI absorption']=='High' else '-'
        ok=serv==k['hia_published'];agree+=ok;dis+=not ok
        lines.append(('HIA',k['hia_published'],serv,ok))
    if k['bbb_published']:
        serv='+' if s['BBB permeant']=='Yes' else '-'
        ok=serv==k['bbb_published'];agree+=ok;dis+=not ok
        lines.append(('BBB',k['bbb_published'],serv,ok))
    if not lines:continue
    hia=next((l for l in lines if l[0]=='HIA'),None);bbb=next((l for l in lines if l[0]=='BBB'),None)
    print('%-3s %-26s %-18s %-18s %s'%(k['molecule_number'],k['name'],
        ('%s / %s'%(hia[1],hia[2])) if hia else '--',
        ('%s / %s'%(bbb[1],bbb[2])) if bbb else '--',
        'OK' if all(l[3] for l in lines) else 'DIVERGE: '+','.join(l[0] for l in lines if not l[3])))
print('concordancias %d, divergencias %d'%(agree,dis))

print()
print('== 4. nossa geometria alimentada com os descritores do servico ==')
print('%-3s %-26s %-22s %-22s'%('#','name','HIA margem serv/nos','BBB margem serv/nos'))
for s,k in zip(service,key):
    ts,ws=float(s['TPSA']),float(s['WLOGP'])
    tn,wn=float(k['tpsa_biomolexplorer']),float(k['logp_biomolexplorer'])
    row=[]
    for cls in ('HIA','BBB'):
        name=getattr(boiled_egg,cls)
        ms=boiled_egg.margin(name,ts,ws);mn=boiled_egg.margin(name,tn,wn)
        flip='' if (ms<0)==(mn<0) else '  <-- vira'
        row.append('%+.4f / %+.4f%s'%(ms,mn,flip))
    print('%-3s %-26s %-22s %-22s'%(k['molecule_number'],k['name'],row[0],row[1]))
