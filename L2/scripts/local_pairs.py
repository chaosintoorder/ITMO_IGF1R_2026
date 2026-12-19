"""IGF1R case study. Read saved L2 coordinates and report local distances in Å.
No external programs or network access. The statistical unit is a template and a substitution.
"""
from pathlib import Path
import math
import csv
import json
import hashlib

BASE = Path(__file__).resolve().parents[1]
OUT = BASE/'tables'/'foldx_wsl'
COORD = BASE/'inputs'/'wsl_L2'
CASES = {'R407H':(407, 'HIS', {374:'ASN',402:'TRP'}), 'R431L':(431,'LEU',{405:'ASP'})}
STAGES = ['input','repair','paired_WT','variant']
MAIN = {'CA','N','C','O','OXT'}
CUTOFF = 5.0
L2 = set(range(300,461))
def require(condition,reason):
    if not condition: raise ValueError(reason)
def load_chain(file, label, expected):
    residues, xyz = {}, {}
    for s in file.read_text(encoding='ascii').splitlines():
        if not s.startswith('ATOM  ') or s[21]!='A': continue
        i = int(s[22:26])
        if i not in L2: continue
        require(s[16]==' ' and s[26]==' ',f'Unexpected alternate location or insertion in {label}')
        atom, aa = s[12:16].strip(), s[17:20].strip()
        require(atom and atom[0] in 'NCOS',f'Unexpected atom {atom} in {label}')
        require(residues.setdefault(i,aa)==aa and atom not in xyz.setdefault(i,{}),f'Duplicate atom at {i}')
        xyz[i][atom] = tuple(float(s[k:k+8]) for k in (30,38,46))
        require(all(math.isfinite(x) for x in xyz[i][atom]),f'Invalid coordinates for {label}')
    require(set(residues)==L2 and all({'N','CA','C','O'}<=set(xyz[i]) for i in L2), f'Incomplete L2 in {label}')
    if expected is not None: require(residues==expected,f'Sequence mismatch for {label}')
    return residues, xyz

def metrics(xyz, site, j):
    # Side-chain heavy atoms on the target, all heavy atoms on the other residue.
    first=[a for a in xyz[site] if a not in MAIN]
    second=list(xyz[j])
    require(first and second, 'Missing atoms')
    d,a,b = min((math.dist(xyz[site][a],xyz[j][b]),a,b) for a in first for b in second)
    # Optional Arg/His nitrogen to Asp side-chain oxygen metric, undefined for Leu.
    no = [(math.dist(xyz[site][a],xyz[j][b]),a,b) for a in first if a.startswith('N')
          for b in second if b.startswith('OD')]
    if no:
        dno, na, ob = min(no)
        return d,a+'-'+b,round(dno,6),na+'-'+ob
    return d,a+'-'+b,None,None

def save(name,rows):
    with (OUT/name).open('w',newline='',encoding='utf-8') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def main():
    source=json.loads((OUT/'provenance.json').read_text(encoding='utf-8'))
    for rel,h in source['file_sha256'].items():
        file=BASE/rel
        require(hashlib.sha256(file.read_bytes()).hexdigest()==h,f'Unexpected file {rel}')
    all_rows,selected,transitions = [],[],[]
    for label,(site,mutant,partners) in CASES.items():
        for pdb in ('5U8R','5U8Q'):
            inputs={'input':BASE/'wt'/(pdb+'_A.pdb'),'repair':COORD/(pdb+'_repair.pdb'),
                    **{s:COORD/(pdb+'_'+label+'_'+s+'.pdb') for s in STAGES[2:]}}
            data = {}
            contacts = {}
            key = dict(PDB=pdb,alias=label,site_P08069=site+30)
            ref=None
            for stage in STAGES:
                expected={**ref,site:mutant} if stage=='variant' else ref
                residues,xyz=load_chain(inputs[stage],pdb+' '+label+' '+stage,expected)
                if stage=='input':
                    ref=residues
                    require(ref[site]=='ARG' and all(ref[i]==aa for i,aa in partners.items()),'Mapping mismatch')
                data[stage]={}
                contacts[stage]=set()
                for j in sorted(L2-{site-1,site,site+1}):
                    distance,atoms,dno,no_atoms=metrics(xyz,site,j)
                    if distance<=CUTOFF: contacts[stage].add(j)
                    row=dict(**key, stage=stage,site_aa=residues[site],partner_P08069=j+30,
                             partner_aa=residues[j],atoms=atoms,d_A=round(distance,6),
                             within_5A=distance<=CUTOFF,within_0p005A_of_cutoff=abs(distance-CUTOFF)<=0.005)
                    all_rows.append(row)
                    if j in partners:
                        data[stage][j]=row
                        selected.append(dict(**row,sidechain_NO_A=dno,sidechain_NO_atoms=no_atoms))
                require(len(data[stage])==len(partners),'Missing selected pair')
            def names(s):
                return ' '.join(ref[x]+str(x+30) for x in sorted(s)) or '-'
            for before,after in zip(STAGES,STAGES[1:]):
                x,y=contacts[before],contacts[after]
                transitions.append(dict(**key,before=before,after=after,n_before=len(x),n_after=len(y),
                  n_retained=len(x&y),n_lost=len(x-y),n_gained=len(y-x),lost_P08069=names(x-y),gained_P08069=names(y-x)))
    require((len(all_rows),len(selected),len(transitions))==(2528,24,12),'Unexpected shape')
    save('local_pairs.csv',selected)
    save('contact_changes.csv',transitions)
    save('contact_detail.csv',all_rows)
    print('Проверено четыре этапа для каждой пары. Число возможных соседей в L2 для одной позиции равно 158.')

if __name__=='__main__':main()

