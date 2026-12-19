from igf1r import *
def build_view():
    refs={p:load(p) for p in PDBS}
    data={}
    def cas(p):return np.array([refs[p][i]['atoms']['CA'] for i in range(300,461)])
    ref=cas(PDBS[0])
    for p in PDBS:
        x=cas(p)
        u,_,vt=np.linalg.svd((x-x.mean(0)).T@(ref-ref.mean(0)))
        rot=u@np.diag([1,1,np.sign(np.linalg.det(u@vt))])@vt
        def tx(a):return ((np.asarray(a)-x.mean(0))@rot+ref.mean(0)).round(6).tolist()
        def item(row):return dict(aa=row['aa'],a={k:tx(v) for k,v in row['atoms'].items()})
        data[p]={'wt':{n:item(refs[p][n]) for n in range(300,461)},'m':{}}
        for alias,(n,_) in SITE.items():
            models=[]
            for path in sorted((ROOT/'models').glob(p+'_'+alias+'_*.pdb')):
                obs=readpdb(path);validate(refs[p],obs,alias)
                models.append({'key':path.stem.split('_')[-1],'res':item(obs[n])})
            data[p]['m'][n]=models
    s=(ROOT/'scripts'/'viewer_template.html').read_text(encoding='utf-8')
    path=ROOT/'IGF1R_3D.html'
    path.write_text(s.replace('/*DATA*/null',json.dumps(data,separators=(',',':'),allow_nan=False)),encoding='utf-8')
    return path
if __name__=='__main__':print(build_view().name)
