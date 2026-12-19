#!/usr/bin/env python3
"""Victor Florin | ITMO | IGF1R. Local workflow for Linux (Ubuntu, WSL 2).
Python 3.8+ standard library only. Never sends files over the network.
python3 IGF1R_FoldX.py --check
python3 IGF1R_FoldX.py --run FoldX.zip --version 5.1
Only run an official licensed FoldX 5.x Linux x86-64 download in an authorized environment.
"""
from pathlib import Path
from datetime import datetime,timezone
import sys,os,math,csv,json,hashlib,io,tempfile,platform,subprocess,re,shutil,statistics,zipfile,argparse,time

WT={'5U8R':'0f977c8405482b9120f4e05b3afcb1a90a188aa43acbad0faef52d67b7299c34',
    '5U8Q':'23e4b4088a61a3470da5632ad893b7c0e55762e0794a41c2686b8089bc9df113'}
JOBS={'R407H':(407,'HIS','RA407H;'),'R431L':(431,'LEU','RA431L;')}
PARAM=['--pH=7.0','--temperature=298','--ionStrength=0.05','--timeSeedRotabase=false']
NR=5
PROTOCOL={'common':PARAM,'individual_list':{k:v[-1] for k,v in JOBS.items()},'RepairPDB_per_chain':1,
          'BuildModel_calls_per_case':NR,'numberOfRuns':1,'out-pdb':True,'energy':'variant minus paired WT in kcal/mol'}
def require(condition,msg):
    if not condition:raise ValueError(msg)
def now():return datetime.now(timezone.utc)
def stamp():return now().strftime('%Y%m%dT%H%M%S_%fZ')
def digest(b):return hashlib.sha256(b).hexdigest()
def savej(f,d):f.write_text(json.dumps(d,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
def table(f,rows):
    with f.open('w',encoding='utf-8',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def number(v):
    x=float(v);require(math.isfinite(x),'Nonfinite energy');return x
def member(z,name,limit):
    found=[f for f in z.infolist() if f.filename==name]
    require(len(found)==1 and found[0].file_size<=limit,'Missing, duplicate or oversized member '+name)
    return z.read(found[0])
def source_path(userfile):
    if userfile:return Path(userfile).expanduser().resolve()
    if Path('wt/5U8R_A.pdb').is_file():return Path.cwd()
    archives=list(Path.cwd().glob('IGF1R_L2_*.zip'))
    require(len(archives)==1,'В папке нужен один IGF1R_L2_*.zip. Для явного выбора добавьте --source "имя.zip".')
    return archives[0]
def residues(data):
    out={}
    for line in data.decode('ascii','replace').splitlines():
        if line.startswith(('ATOM  ','HETATM')) and line[21:22]=='A' and line[12:16].strip()=='CA':
            n=int(line[22:26]);aa=line[17:20].strip()
            require(n not in out,'Duplicate C-alpha or insertion')
            out[n]='HIS' if aa in ('H1S','H2S','H3S','HIE','HSD','HSE','HSP','HID','HIP') else aa
    return out
def wtfiles(src):
    out={}
    for p,h in WT.items():
        name='wt/'+p+'_A.pdb'
        if src.is_dir():raw=(src/name).read_bytes()
        else:
            with zipfile.ZipFile(src) as z:raw=member(z,name,1600000)
        require(digest(raw)==h,'Исходные координаты отличаются для '+p+'. Нужен ZIP L2 от 19:51 UTC или его точная копия.')
        r=residues(raw)
        require(all(r.get(n)=='ARG' for n,_,_ in JOBS.values()),'Unexpected sites')
        out[p]=raw
        print(f'{p}, цепь A. Число Cα равно {len(r)}. Проверены Arg407, Arg431 и SHA-256.',flush=True)
    return out
def memory():
    try:
        m={s.split(':')[0]:int(s.split()[1])*1024 for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith(('MemAvailable:','MemTotal:'))}
        avail=m['MemAvailable']
        for root,cap,used in [('/sys/fs/cgroup','memory.max','memory.current'),('/sys/fs/cgroup/memory','memory.limit_in_bytes','memory.usage_in_bytes')]:
            try:
                avail=min(avail,max(0,int((Path(root)/cap).read_text())-int((Path(root)/used).read_text())))
            except (ValueError,OSError):pass
        return round(avail/2**30,3)
    except (OSError,ValueError,KeyError):return None
def system(base):
    ram=memory();space=round(shutil.disk_usage(base).free/2**30,3)
    print(f'Linux {platform.machine()}. Доступно {ram} ГиБ ОЗУ и {space} ГиБ на диске.')
    if (ram is not None and ram<2) or space<1:print('Малый запас ресурсов. Рекомендуется закрыть другие приложения и проверить свободное место.')
    print('Два вызова RepairPDB и 20 вызовов BuildModel выполняются последовательно.')
    return dict(python=platform.python_version(),kernel=platform.release(),arch=platform.machine(),
                libc=list(platform.libc_ver()),available_GiB=ram,disk_free_GiB=space)
def extract_binary(src,dest):
    def elf(x):return len(x)>=20 and x[:6]==b'\x7fELF\x02\x01' and int.from_bytes(x[18:20],'little')==62
    require(src.is_file(),'Проверьте путь к официальной поставке FoldX.')
    if zipfile.is_zipfile(src):
        with zipfile.ZipFile(src) as z:
            matches=[]
            for it in z.infolist():
                if it.is_dir() or it.file_size>150_000_000 or 'foldx' not in Path(it.filename).name.lower():continue
                with z.open(it) as fp:
                    if elf(fp.read(24)):matches.append(it)
            require(len(matches)==1,'Нужен один исполняемый файл FoldX 5.x Linux x86-64. Можно указать распакованный бинарный файл.')
            b=z.read(matches[0])
        dest.write_bytes(b);dest.chmod(0o700)
    else:
        require(src.stat().st_size<150000000,'Unexpected size')
        b=src.read_bytes()
        require(elf(b),'Нужен Linux x86-64 или официальный ZIP. Windows .exe не подходит.')
        require(os.access(src,os.X_OK),'Нет права исполнения. Для официального бинарного файла выполните chmod u+x "имя_файла".')
        dest=src
    return dest,digest(b)
def one(folder,pattern):
    fs=list(folder.glob(pattern));require(len(fs)==1,'Expected one '+pattern+' in '+folder.name);return fs[0]
def energy(f):
    lines=f.read_text(encoding='utf-8-sig',errors='replace').splitlines()
    for i,line in enumerate(lines):
        fields=[' '.join(k.lower().split()) for k in line.strip().split('\t')]
        if len(fields)>1 and fields[0] in ('pdb','pdb file') and 'total energy' in fields:
            out=[];idx=fields.index('total energy')
            for row in lines[i+1:]:
                if not row.strip() or row.lstrip().startswith(('#','---')):continue
                vals=row.strip().split('\t');require(len(vals)>idx,'Truncated row')
                out.append((Path(vals[0].strip()).name,number(vals[idx])))
            return out
    raise ValueError('Check Pdb and total energy columns of '+f.name)
def code(f):
    return digest(b'\n'.join(sorted(x[12:54] for x in f.read_bytes().splitlines() if x.startswith((b'ATOM  ',b'HETATM')) and x[21:22]==b'A')))
def check_repair(f,ref):
    nr=residues(f.read_bytes());old=residues(ref)
    require(all(nr.get(i)==old.get(i) and i in old for i in range(300,461)),'L2 renumbered or altered by RepairPDB')
    require(all(old.get(i)==aa for i,aa in nr.items()),'Unexpected residue in repair')
    return nr
def pair(work,alias,repaired):
    n,alt,_=JOBS[alias];files={}
    for f in work.glob('*.pdb'):
        if f.name=='wtinput.pdb':continue
        obs=residues(f.read_bytes())
        if not obs:continue
        require(set(obs)==set(repaired),'Different Cα set in output')
        changes={i for i in obs if obs[i]!=repaired[i]}
        require(not changes or (changes=={n} and obs[n]==alt),'Check variant coordinates')
        key='mut' if changes else 'wt'
        require(key not in files,'Extra PDB in BuildModel output')
        files[key]=f
    require(set(files)=={'mut','wt'},'Paired controls missing')
    dif=energy(one(work,'Dif_*.fxout'));raw=energy(one(work,'Raw_*.fxout'))
    require(len(dif)==1 and len(raw)==2,'Expected one paired difference and two raw rows')
    def key(name):return Path(name).stem.casefold()
    names={key(f.name):k for k,f in files.items()}
    keys=[names.get(key(name)) for name,v in raw]
    if set(keys)!={'wt','mut'}:keys=['wt' if name.upper().startswith('WT_') else 'mut' for name,_ in raw]
    require(set(keys)=={'wt','mut'},'Cannot identify the paired WT in Raw')
    vals=dict(zip(keys,[v for name,v in raw]))
    ddg=dif[0][1]
    require(abs(ddg-(vals['mut']-vals['wt']))<=.02,'Dif differs from Raw mutant minus matched WT')
    return dict(ddG_kcal_mol=ddg,WT_kcal_mol=vals['wt'],variant_kcal_mol=vals['mut'],WT_file=files['wt'].name,variant_file=files['mut'].name)
def groups(rows):
    groups={(p,a):{} for a in JOBS for p in WT}
    for r in rows:
        k=(r['PDB'],r['alias']);t=int(r['repeat'])
        require(k in groups and 1<=t<=NR and t not in groups[k],'Duplicate/unexpected run')
        v=number(r['ddG_kcal_mol'])
        require(abs(number(r['variant_kcal_mol'])-number(r['WT_kcal_mol'])-v)<=.02,'Incorrect sign or energies in runs.csv')
        groups[k][t]=v
    require(all(len(d)==NR for d in groups.values()),'Incomplete series. Keep the diagnostics ZIP.')
    return {k:[d[i] for i in range(1,NR+1)] for k,d in groups.items()}
def summary(rows):
    return [dict(PDB=p,alias=a,n=len(v),mean_kcal_mol=statistics.mean(v),SD_kcal_mol=statistics.stdev(v),
                 min_kcal_mol=min(v),max_kcal_mol=max(v),unique_values=len(set(v))) for (p,a),v in groups(rows).items()]
def command(exe,args,work,target):
    target.mkdir(parents=True,exist_ok=False)
    (target/'command.txt').write_text('FoldX '+' '.join(args)+'\n',encoding='utf-8')
    try:
        with (target/'console.log').open('wb') as log:
            cp=subprocess.run([str(exe)]+args,cwd=work,stdout=log,stderr=subprocess.STDOUT,timeout=3600,
                              env={**os.environ,'LC_ALL':'C','OMP_NUM_THREADS':'1'})
        f=target/'console.log'
        f.write_bytes(f.read_bytes().replace(os.fsencode(str(exe)),b'<FoldX>').replace(os.fsencode(str(work)),b'<work>'))
        require(cp.returncode==0,'FoldX returned '+str(cp.returncode)+'. See console.log')
    finally:
        for path in work.iterdir():
            if path.is_file() and not path.is_symlink() and (path.suffix in ('.pdb','.fxout') or path.name=='individual_list.txt'):
                shutil.copyfile(path,target/path.name)
def bundle(base,output):
    items=[]
    for f in sorted(base.rglob('*')):
        if f.is_symlink() or not f.is_file() or f.name=='rotabase.txt':continue
        if f.suffix not in ('.pdb','.fxout','.log','.csv','.txt','.json'):continue
        with f.open('rb') as fp:require(not fp.read(4).startswith((b'\x7fELF',b'MZ',b'PK\x03\x04')),'Binary blocked')
        items.append(f)
    with zipfile.ZipFile(output,'x',zipfile.ZIP_DEFLATED,compresslevel=5) as z:
        for f in items:z.write(f,'foldx/'+f.relative_to(base).as_posix())
        z.write(Path(__file__),'scripts/IGF1R_FoldX.py')
    with zipfile.ZipFile(output) as z:require(not z.testzip(),'ZIP check failed')
def run(inputs,binary,version,label,directory,sysinfo):
    import resource
    require(platform.system()=='Linux' and platform.machine() in ('x86_64','AMD64'),'Expected 64-bit Linux x86-64')
    require(re.fullmatch(r'5(?:\.\d+)*(?:[-+_][a-zA-Z0-9._-]+)?',version),'Укажите фактическую версию FoldX 5.x.')
    base=directory/'foldx'
    binary=Path(binary).expanduser().resolve()
    require(binary.is_file() and base not in binary.parents,'Укажите собственный официальный дистрибутив вне папки результатов.')
    directory.mkdir(exist_ok=True,parents=True);base.mkdir()
    t0=time.monotonic();state='incomplete';nowid=stamp()
    meta=dict(schema='IGF1R-FoldX-2',environment=label,system=sysinfo,WT_sha256=WT,version=version,
              protocol=PROTOCOL,runner_sha256=digest(Path(__file__).read_bytes()),start_utc=now().isoformat(),
              scope='Observed receptor chain A only. No ligand, glycans or partner chain. Technical calls may be identical.',
              repair={})
    rows=[]
    try:
        with tempfile.TemporaryDirectory(dir=directory,prefix='.fx_') as temp:
            temp=Path(temp).resolve()
            exe,meta['executable_sha256']=extract_binary(binary,temp/'FoldX')
            savej(base/'method.json',meta)
            for p,b in inputs.items():
                print(p,'RepairPDB',flush=True)
                with tempfile.TemporaryDirectory(dir=temp) as td:
                    w=Path(td);(w/'ref.pdb').write_bytes(b)
                    command(exe,['--command=RepairPDB','--pdb=ref.pdb']+PARAM,w,base/p/'repair')
                    rf=one(w,'*_Repair.pdb');seq=check_repair(rf,b);repaired=rf.read_bytes()
                    meta['repair'][p]=dict(sha256=digest(repaired),atom_sha256=code(rf),n_CA=len(seq),
                                           removed_CA=sorted(set(residues(b))-set(seq)))
                    savej(base/'method.json',meta)
                for alias,(_,_,job) in JOBS.items():
                    for rep in range(1,NR+1):
                        print(p,alias,rep,'/',NR,flush=True)
                        with tempfile.TemporaryDirectory(dir=temp) as td:
                            work=Path(td);(work/'wtinput.pdb').write_bytes(repaired)
                            (work/'individual_list.txt').write_bytes((job+'\n').encode('ascii'))
                            args=['--command=BuildModel','--pdb=wtinput.pdb','--mutant-file=individual_list.txt','--numberOfRuns=1','--out-pdb=true']+PARAM
                            command(exe,args,work,base/p/(alias+'_%02d'%rep))
                            rows.append(dict(PDB=p,alias=alias,repeat=rep,**pair(work,alias,seq)))
                            table(base/'runs.csv',rows)
        stats=summary(rows);table(base/'summary.csv',stats)
        meta['runs_sha256']=digest((base/'runs.csv').read_bytes())
        state='complete'
    except (Exception,KeyboardInterrupt) as exc:
        meta['error']=type(exc).__name__+' '+str(exc).replace(str(binary),'<private input>').replace(str(directory),'<project>')
        raise
    finally:
        meta.update(status=state,verified_pairs=len(rows),seconds=round(time.monotonic()-t0,2),
                    child_peak_RSS_MiB=round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/1024,3),
                    output_MiB_before_zip=round(sum(f.stat().st_size for f in base.rglob('*') if f.is_file())/2**20,3),
                    end_utc=now().isoformat())
        savej(base/'method.json',meta)
        name='IGF1R_FoldX_'+label+'_'+nowid+('_INCOMPLETE' if state!='complete' else '')+'.zip'
        out=directory.parent/name
        bundle(base,out)
        print('ZIP',out,flush=True)
        print('Проверено пар',len(rows),'из 20. Максимум RSS дочернего процесса',meta['child_peak_RSS_MiB'],'МиБ')
    return out
def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--check',action='store_true');group.add_argument('--run',metavar='FoldX.zip')
    parser.add_argument('--source',help='L2 results ZIP or folder containing wt/')
    parser.add_argument('--version',default='');parser.add_argument('--out',type=Path)
    opt=parser.parse_args()
    label='WSL' if os.environ.get('WSL_DISTRO_NAME') or 'microsoft' in platform.release().lower() else 'Linux'
    data=wtfiles(source_path(opt.source));info=system(Path.cwd())
    if opt.check:
        print('Подготовка завершена. FoldX не запускался.');return
    run(data,opt.run,opt.version.strip(),label,(opt.out or Path.cwd()/('run_'+label+'_'+stamp())).resolve(),info)
if __name__=='__main__':
    try:main()
    except Exception as exc:
        print('Расчёт остановлен -',type(exc).__name__,exc,file=sys.stderr)
        sys.exit(1)
