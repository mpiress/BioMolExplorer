"""What the SwissADME return establishes, molecule by molecule."""
import csv,json,statistics,sys
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
RDLogger.DisableLog('rdApp.*')
sys.path.insert(0,sys.argv[1]+'/src')
from biomolexplorer import boiled_egg
folder=sys.argv[1]+'/docs/validation/boiled_egg_swissadme_2026-12-21/'
service=list(csv.DictReader(open(folder+'swissadme_export.csv',encoding='utf-8')))
key=list(csv.DictReader(open(folder+'submission_key.csv',encoding='utf-8')))

def verdict(tpsa,wlogp):
    return ('+' if boiled_egg.inside(boiled_egg.HIA,tpsa,wlogp) else '-',
            '+' if boiled_egg.inside(boiled_egg.BBB,tpsa,wlogp) else '-')

print('== classificacao: servico x nossa geometria com cada jogo de descritores ==')
print('%-3s %-26s %-11s %-13s %-13s %s'%('#','name','serv HIA/BBB','nos+serv desc','nos+nossos','concorda com o servico'))
agree_ours=agree_servdesc=0
for s,k in zip(service,key):
    ts,ws=float(s['TPSA']),float(s['WLOGP'])
    tn,wn=float(k['tpsa_biomolexplorer']),float(k['logp_biomolexplorer'])
    serv=('+' if s['GI absorption']=='High' else '-','+' if s['BBB permeant']=='Yes' else '-')
    a=verdict(ts,ws);b=verdict(tn,wn)
    agree_servdesc+=sum(1 for i in (0,1) if a[i]==serv[i])
    agree_ours+=sum(1 for i in (0,1) if b[i]==serv[i])
    note=[]
    if a!=serv:note.append('desc-serv difere')
    if b!=serv:note.append('nossos desc diferem')
    print('%-3s %-26s %-11s %-13s %-13s %s'%(k['molecule_number'],k['name'],'/'.join(serv),
        '/'.join(a),'/'.join(b),'; '.join(note) or 'tudo igual'))
print('de 30 chamadas (15 moleculas x 2 barreiras): nossa geometria + descritores do servico acerta %d; + nossos descritores acerta %d'%(agree_servdesc,agree_ours))

print()
print('== o desvio de descritor, agora medido contra o servico dos autores ==')
d_serv=[];d_pub=[]
for s,k in zip(service,key):
    d_serv.append(float(k['logp_biomolexplorer'])-float(s['WLOGP']))
    pub=k['wlogp_published_bbb'] or k['wlogp_published_hia']
    if pub:d_pub.append(float(s['WLOGP'])-float(pub))
print('  nosso MolLogP - WLOGP do servico, 15 moleculas: mediana %+.3f, maximo |%.3f|'%(
    statistics.median(d_serv),max(abs(x) for x in d_serv)))
print('  WLOGP do servico - WLOGP de 2016, 12 pares com gabarito: mediana %+.3f, exatos %d, |delta|>1 em %d'%(
    statistics.median(d_pub),sum(1 for x in d_pub if abs(x)<0.005),sum(1 for x in d_pub if abs(x)>1)))

print()
print('== a quinacrina, que foi o motivo do grupo A ==')
s=service[4];k=key[4]
ts,ws=float(s['TPSA']),float(s['WLOGP']);tn,wn=float(k['tpsa_biomolexplorer']),float(k['logp_biomolexplorer'])
for label,t,w in (('descritores do servico',ts,ws),('nossos descritores',tn,wn)):
    print('  %-24s TPSA=%6.2f WLOGP=%6.3f  HIA margem %+.4f (%s)  BBB margem %+.4f (%s)'%(
        label,t,w,boiled_egg.margin(boiled_egg.HIA,t,w),'+' if boiled_egg.inside(boiled_egg.HIA,t,w) else '-',
        boiled_egg.margin(boiled_egg.BBB,t,w),'+' if boiled_egg.inside(boiled_egg.BBB,t,w) else '-'))
print('  o proprio servico: GI absorption=%s, BBB permeant=%s'%(s['GI absorption'],s['BBB permeant']))
