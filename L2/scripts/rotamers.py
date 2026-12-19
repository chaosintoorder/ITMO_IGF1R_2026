"""Model only two individual IGF1R substitutions. Run in an isolated Python process."""
from igf1r import *
import importlib.metadata, sys, os, re, platform, tempfile, shutil
from datetime import datetime,timezone
def library_info(cmd,w,sel,alt):
    # Mirror the bin choice of the PyMOL wizard to document use of a fallback.
    info={'requested':'dep','observed_bin':'unconfirmed','phi_deg':'NA','psi_deg':'NA'}
    res=cmd.phi_psi(sel)
    if len(res)==1:
        phi,psi=next(iter(res.values()))
        info.update(phi_deg=round(phi,3),psi_deg=round(psi,3))
        if hasattr(w,'dep_library') and w.dep_library is not None:
            for step in (10,20,60):
                phi,psi=[int(step*round(v/step)) for v in (phi,psi)]
                if (alt,phi,psi) in w.dep_library:
                    info['observed_bin']=f'dep {phi} {psi}'
                    return info
    info['observed_bin']='check wizard log for backbone-independent fallback'
    return info
def enumerate_states(cmd,p,alias):
    n,alt=SITE[alias]
    cmd.reinitialize()
    cmd.load(str(ROOT/'wt'/(p+'_A.pdb')),'receptor')
    sel='receptor and chain A and resi '+str(n)+' and resn ARG'
    ensure(cmd.count_atoms('('+sel+') and name CA')==1,'Check A'+str(n))
    cmd.wizard('mutagenesis')
    w=cmd.get_wizard()
    ensure(w is not None,'No PyMOL Mutagenesis Wizard')
    if w.dep!='dep':w.set_dep('dep')
    w.set_mode(alt)
    info=library_info(cmd,w,sel,alt)
    cmd.select('selected_res',sel)
    w.do_select('selected_res')
    ensure('mutation' in cmd.get_names('objects'),'PyMOL did not make a mutation object')
    k=int(cmd.count_states('mutation'))
    ensure(k>0,'Missing rotamer states')
    result=[]
    for idx in range(1,min(3,k)+1):
        m=cmd.get_model('mutation',state=idx)
        side={a.name:list(map(float,a.coord)) for a in m.atom if a.name in SIDE[alt]}
        ensure(len(side)==len(SIDE[alt]),'Unexpected PyMOL side-chain atom names')
        try: title=cmd.get_title('mutation',idx) or ''
        except Exception:title=''
        pct=re.fullmatch(r'\s*([0-9]+(?:\.[0-9]+)?)%\s*',str(title))
        score=getattr(w,'bump_scores',[]) or []
        result.append((idx,side,{**info,'available':k,'library_percent':float(pct.group(1)) if pct else 'NA',
                       'wizard_bump_score':float(score[idx-1]) if len(score)>=idx else 'NA'}))
    cmd.set_wizard()
    ensure(len({tuple(round(v,3) for at in sorted(a) for v in a[at]) for _,a,_ in result})==len(result),'Duplicated states')
    return result
def compare(ref,obs,p,alias,i,info):
    n,alt=SITE[alias];ident=p+'_'+alias+'_'+str(i)+'.pdb'
    rows=[]
    for j in range(300,461):
        if abs(n-j)<=1:continue
        d0,x,y=dmin(ref[n],ref[j]);d1,u,v=dmin(obs[n],obs[j])
        rows.append(dict(file=ident,PDB=p,alias=alias,state=i,site=n+30,neighbor=j+30,aa=AA[ref[j]['aa']],
                         ref_atoms=x+'-'+y,model_atoms=u+'-'+v,reference_A=round(d0,6),model_A=round(d1,6),
                         ref_contact=d0<=5,model_contact=d1<=5,near_cutoff=min(abs(d0-5),abs(d1-5))<.005))
    ensure(len(rows)==158,'L2 denominator differs')
    ref_count=sum(r['ref_contact'] for r in rows)
    primary=next(x for x in getcsv('L2_primary.csv') if x['model']==p+' A' and x['pos']==str(n+30))
    ensure(ref_count==int(primary['n_contacts']),'An archived reference count changed')
    # A geometric warning only. Includes all other observed A residues, including +/-1.
    neighbours=[(dmin(obs[n],row)[0],j) for j,row in obs.items() if j!=n]
    mind,partner=min(neighbours)
    report=dict(file=ident,PDB=p,alias=alias,state=i,reference=ref_count,model=sum(r['model_contact'] for r in rows),
                retained=sum(r['ref_contact'] and r['model_contact'] for r in rows),
                lost=sum(r['ref_contact'] and not r['model_contact'] for r in rows),
                new=sum(not r['ref_contact'] and r['model_contact'] for r in rows),
                min_other_chainA_residue_A=round(mind,4),closest_auth=partner,
                geom_flag_below_2A=mind<2.,borderline_pairs=sum(r['near_cutoff'] for r in rows),**info)
    ensure(ref_count==report['retained']+report['lost'] and report['model']==report['retained']+report['new'],'Contact accounting')
    return rows,report
def manuscript_rows(summaries):
    out=[]
    for alias in SITE:
        for p in PDBS:
            rows=sorted((r for r in summaries if r['alias']==alias and r['PDB']==p),key=lambda q:q['state'])
            ensure(1<=len(rows)<=3 and [r['state'] for r in rows]==list(range(1,len(rows)+1)),'Unexpected state indices')
            ensure(len({r['reference'] for r in rows})==1,'Inconsistent WT counts')
            label={'R407H':'p.Arg437His','R431L':'p.Arg461Leu'}[alias]
            out.append(dict(Template=p+' A',Variant=label,States=len(rows),WT_count=rows[0]['reference'],
                            Counts_by_state=' / '.join(str(r['model']) for r in rows),
                            Flags=sum(bool(r['geom_flag_below_2A']) for r in rows)))
    return out
def build():
    from pymol import cmd
    import pymol
    version=cmd.get_version()[0]
    meta={'PyMOL':version,'wheel':importlib.metadata.version('pymol-open-source'),
        'python':platform.python_version(),'platform':platform.platform(),'numpy':np.__version__,
        'selection':'first three library states or all if fewer, no score selection',
        'fixed':'all observed chain A heavy atoms except target side chain, in the WT reference frame',
        'user_run_UTC':datetime.now(timezone.utc).isoformat(),'library_files':{}}
    data=Path(os.environ.get('PYMOL_DATA',''))/'chempy'/'sidechains'
    if data.is_dir():meta['library_files']={f.name:sha(f) for f in data.glob('*.pkl')}
    pairs=[];summaries=[]
    target=ROOT/'models'
    ensure(not target.exists(),'A models folder already exists. Use a fresh run.')
    with tempfile.TemporaryDirectory(dir=ROOT) as temp:
        dest=Path(temp)/'models';dest.mkdir()
        for p in PDBS:
            ref=load(p)
            validate(ref,readpdb(ROOT/'wt'/(p+'_A.pdb')))
            for alias in SITE:
                for i,side,info in enumerate_states(cmd,p,alias):
                    path=dest/(p+'_'+alias+'_'+str(i)+'.pdb')
                    pdbfile(p,ref,path,alias,side)
                    obs=readpdb(path)
                    validate(ref,obs,alias)
                    rows,report=compare(ref,obs,p,alias,i,info)
                    pairs.extend(rows);summaries.append(report)
        ensure(len({(r['PDB'],r['alias']) for r in summaries})==4,'Incomplete set')
        table(ROOT/'tables'/'rotamer_pairs.csv',pairs)
        table(ROOT/'tables'/'rotamer_summary.csv',summaries)
        table(ROOT/'tables'/'table5_counts.csv',manuscript_rows(summaries))
        selected=[r for r in pairs if (r['site'],r['neighbor']) in ((461,435),(437,404),(437,432))]
        table(ROOT/'tables'/'selected_pairs.csv',selected)
        jsonout(ROOT/'tables'/'rotamer_method.json',meta)
        dest.rename(target)
    print('Structural checks passed for',len(summaries),'models.')
if __name__=='__main__':build()
