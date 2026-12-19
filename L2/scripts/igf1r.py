"""Coordinate conversion and checks for the two specified IGF1R crystal chains."""
from pathlib import Path
import math, json, csv, hashlib, itertools
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
PDBS=('5U8R','5U8Q')
DIGEST={'5U8R':'cbb1b8eec9d5512820801de830e3fffe214e816ebb5c3d4384a0a1e44b48f065',
        '5U8Q':'4c26e7c048222d64ae118c27e299ee0baf8e1bc2961457a495116adefadbc980'}
AA=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'))
SITE={'R407H':(407,'HIS'),'R431L':(431,'LEU')}
SIDE={'HIS':'CB CG ND1 CD2 CE1 NE2'.split(),'LEU':'CB CG CD1 CD2'.split()}
BACK={'N','CA','C','O','OXT'}
def ensure(ok,msg):
    if not ok: raise ValueError(msg)
def getcsv(name):
    with (ROOT/'inputs'/name).open(encoding='utf-8-sig',newline='') as h: return list(csv.DictReader(h))
def table(path,rows):
    ensure(rows,'No rows for '+str(path))
    with path.open('w',encoding='utf-8',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def jsonout(name,data):
    name.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def load(p):
    source=ROOT/'inputs'/(p+'.cif')
    ensure(sha(source)==DIGEST[p],p+' expected archived mmCIF revision 2.2')
    lines=source.read_text().splitlines()
    fields=[r.strip().split('.',1)[1] for r in lines if r.startswith('_atom_site.')]
    out={}
    for line in lines:
        if not line.startswith('ATOM '):continue
        row=dict(zip(fields,line.split(),strict=True))
        if row['auth_asym_id']!='A' or row['pdbx_PDB_model_num']!='1' or row['type_symbol'] in ('H','D'):continue
        if row['label_alt_id'] not in ('.','A') or float(row['occupancy'])<=0:continue
        n=int(row['auth_seq_id']); aa=row['auth_comp_id']; at=row['auth_atom_id']
        ensure(aa in AA and row['pdbx_PDB_ins_code'] in ('.','?') and 1<=n<=905,'Unexpected residue')
        res=out.setdefault(n,dict(aa=aa,atoms={},meta={}))
        ensure(aa==res['aa'] and at not in res['atoms'],'Duplicate atom')
        res['atoms'][at]=[float(row['Cartn_'+k]) for k in 'xyz']
        res['meta'][at]=[float(row['occupancy']),float(row['B_iso_or_equiv']),row['type_symbol']]
    ensure(all(j in out and BACK-{'OXT'}<=out[j]['atoms'].keys() for j in range(300,461)),p+' incomplete L2')
    for n,aa in [(407,'ARG'),(431,'ARG'),(405,'ASP'),(374,'ASN'),(402,'TRP')]:
        ensure(out[n]['aa']==aa,p+' numbering check '+str(n))
    return out
def pdbfile(p,ref,path,alias=None,changed=None):
    target,alt=SITE[alias] if alias else (-1,'')
    text=['REMARK   1 IGF1R '+p+' AUTHOR CHAIN A, ATOM ONLY, MODEL 1, ALT . OR A',
          'REMARK   2 P08069 PRECURSOR = AUTHOR RESIDUE + 30 IN THIS CHAIN',
          'REMARK   3 '+('MODEL '+alias+' FIXED BACKBONE, NEW SIDECHAIN B=0' if alias else 'REFERENCE COORDINATES, NOT A COMPLETE COMPLEX')]
    serial=0
    for n,row in ref.items():
        aa=alt if n==target else row['aa']
        atoms=row['atoms'] if n!=target else {**{k:v for k,v in row['atoms'].items() if k in BACK},**changed}
        for at,xyz in atoms.items():
            occ,b,elem=([1,0,at[0]] if n==target and at not in BACK else row['meta'][at])
            x,y,z=xyz;serial+=1
            ensure(0<occ<=1.01 and np.isfinite(x+y+z+b),'Bad atom')
            line=f'ATOM  {serial:5d} {(" "+at):4s} {aa:3s} A{n:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{b:6.2f}          {elem:>2s}  '
            ensure(len(line)==80 and line[21]=='A','PDB field overflow')
            text.append(line)
    text+=['TER','END']
    path.write_bytes(('\n'.join(text)+'\n').encode('ascii'))
def readpdb(path):
    res={}
    for line in path.read_text().splitlines():
        if line.startswith('ATOM  ') and line[21]=='A':
            n=int(line[22:26]);at=line[12:16].strip();aa=line[17:20].strip()
            r=res.setdefault(n,dict(aa=aa,atoms={}))
            ensure(aa==r['aa'] and at not in r['atoms'],'Bad exported atoms')
            r['atoms'][at]=[float(line[k:k+8]) for k in [30,38,46]]
    return res
def validate(ref,obs,alias=None):
    n,alt=SITE[alias] if alias else (-1,'')
    ensure(set(obs)==set(ref),'Unexpected residue set')
    for i,r in ref.items():
        a=obs[i]
        required=(set(SIDE[alt])|{'N','CA','C','O'}) if i==n else set(r['atoms'])
        ensure(a['aa']==(alt if i==n else r['aa']) and set(a['atoms'])==required,'Wrong residue or atom set at A'+str(i))
        for at,x in a['atoms'].items():
            ensure(all(map(math.isfinite,x)),'Nonfinite coordinates')
            if i!=n or at in BACK:ensure(math.dist(x,r['atoms'][at])<0.002,'Backbone or neighbour moved')
    if alias:
        x=obs[n]['atoms']
        ensure(1.32<math.dist(x['CA'],x['CB'])<1.75,'CA-CB geometry')
        ensure(1.32<math.dist(x['CB'],x['CG'])<1.75,'CB-CG geometry')
        bonds=[('CG','CD1'),('CG','CD2')] if alt=='LEU' else [('CG','ND1'),('ND1','CE1'),('CE1','NE2'),('NE2','CD2'),('CD2','CG')]
        for a,b in bonds:
            ensure(1.13<math.dist(x[a],x[b])<1.78,'Side-chain ring/branch geometry')
        ensure(all(math.dist(x[a],x[b])>1.10 for a,b in itertools.combinations(SIDE[alt],2)),'Overlapping side-chain atoms')
def dmin(r,s,no=False):
    a,b=r['atoms'],s['atoms']
    names=(set(a)&{'NE','NH1','NH2'}) if no else set(a)-BACK
    partners=(set(b)&{'OD1','OD2','OE1','OE2'}) if no else set(b)
    return min((math.dist(a[x],b[y]),x,y) for x in names for y in partners)
def prepare():
    (ROOT/'wt').mkdir(exist_ok=True)
    (ROOT/'tables').mkdir(exist_ok=True)
    checks=[]
    rows=getcsv('L2_pairs.csv')
    for p in PDBS:
        ref=load(p)
        dest=ROOT/'wt'/(p+'_A.pdb')
        pdbfile(p,ref,dest);validate(ref,readpdb(dest))
        for n,j in [(431,405),(407,374),(407,402)]:
            row=next(x for x in rows if x['model']==p+' A' and x['pos']==str(n+30) and x['neighbor']==str(j+30))
            for no in ([False,True] if j==405 else [False]):
                d,x,y=dmin(ref[n],ref[j],no)
                k,u,v=('NO_A','N','O') if no else ('d_A','atom_arg','atom_other')
                ensure(abs(d-float(row[k]))<0.00001 and x==row[u] and y==row[v],'CSV distance mismatch')
                checks.append(dict(PDB=p,chain='A',auth_site=n,auth_partner=j,P08069_site=n+30,P08069_partner=j+30,
                                   metric=k,site_atom=x,partner_atom=y,distance_A=row[k]))
        print(f'{p}, цепь A. Число остатков равно {len(ref)}. Расстояния для Arg407 и Arg431 совпадают с таблицей.')
    table(ROOT/'tables'/'wt_check.csv',checks)
    return checks
if __name__=='__main__':prepare()
