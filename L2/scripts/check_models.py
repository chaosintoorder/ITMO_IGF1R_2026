"""Recount all PyMOL contacts from the saved coordinates. No PyMOL dependency."""
from rotamers import ROOT, PDBS, SITE, load, readpdb, validate, compare, manuscript_rows, table, ensure, csv
from math import isclose

def read(name):
    with (ROOT/'tables'/name).open(encoding='utf-8-sig',newline='') as fp:
        return list(csv.DictReader(fp))

def match(saved, current):
    if str(current)==saved: return True
    try: return isclose(float(saved),float(current),abs_tol=1e-6)
    except ValueError: return False

def run():
    old=read('rotamer_summary.csv')
    details={(r['file'],int(r['neighbor'])):r for r in read('rotamer_pairs.csv')}
    ensure(len(old)==12 and len(details)==1896,'Missing saved PyMOL outputs')
    reports=[]
    for p in PDBS:
        ref=load(p)
        for label in SITE:
            for i in [1,2,3]:
                name=f'{p}_{label}_{i}.pdb'
                obs=readpdb(ROOT/'models'/name)
                validate(ref,obs,label)
                pairs,summary=compare(ref,obs,p,label,i,{})
                source=next(r for r in old if r['file']==name)
                for row in pairs:
                    saved=details[name,row['neighbor']]
                    ensure(all(match(saved[k],v) for k,v in row.items()),'Distance mismatch '+name)
                ensure(all(match(source[k],v) for k,v in summary.items()),'Counts differ '+name)
                reports.append(summary)
    current=manuscript_rows(reports)
    saved=read('table5_counts.csv')
    ensure(len(saved)==4 and all(all(match(prev[k],v) for k,v in curr.items())
        for prev,curr in zip(saved,current)), 'Table 5 mismatch')
    table(ROOT/'tables'/'table5_counts.csv',current)
    print('Проверены 12 моделей PyMOL и 1896 пар остатков.')
if __name__=='__main__': run()
