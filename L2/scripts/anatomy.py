"""IGF1R viewer. Build the map from the archived AlphaFold DB v6 and RCSB 5U8Q files."""
from igf1r import *
from view import build_view
import re,shlex
def model_data():
    af=ROOT/'inputs'/'AF-P08069-F1-model_v6.pdb'
    ensure(sha(af)=='9f6b7fc7b7603ecf15810c65bdf4bba1b1518afaa4520cad953aca0d1fcb463f','Expected AFDB v6')
    residues={}
    for line in af.read_text().splitlines():
        if line.startswith('ATOM  ') and line[21]=='A':
            i=int(line[22:26]);at=line[12:16].strip()
            r=residues.setdefault(i,{'aa':AA[line[17:20].strip()]})
            if at in ('CA','C','O'): r[at]=[float(line[k:k+8]) for k in (30,38,46)]
            if at=='CA':r['p']=float(line[60:66])
    seq=''.join(residues[i]['aa'] for i in range(1,1368))
    record=ROOT/'inputs'/'P08069.json'
    ensure(sha(record)=='94971c99415eec238964abbb8fe8738874e38a9ac065c65d2fe7f7f0174a6728','Expected reviewed P08069 snapshot')
    uni=json.loads(record.read_text())
    ensure(seq==uni['sequence']['value'] and list(residues)==list(range(1,1368)),'AFDB sequence mismatch')
    bounds={(a['type'],a['location']['start']['value'],a['location']['end']['value']) for a in uni['features']}
    for row in [('Signal',1,30),('Chain',31,736),('Chain',741,1367),('Transmembrane',936,959),('Domain',999,1274)]:
        ensure(row in bounds,'Recheck domain limits')
    ids=[67,437,461,739,1135]
    ensure(seq[736:740]=='RKRR' and ''.join(seq[i-1] for i in ids)=='ARRRD','Precursor indices incorrect')
    variant=getcsv('AF_sites.csv')
    ensure([int(v['pos']) for v in variant]==ids and all(float(v['pLDDT'])==residues[int(v['pos'])]['p'] for v in variant),'Mapping differs')
    pae=getcsv('AF_PAE_sites_A.csv')
    ensure([int(r['aligned_on']) for r in pae]==ids,'PAE indices incorrect')
    def item(i,x,aa,plddt=None):
        co=np.array(x['O'])-x['C'] if 'O' in x and 'C' in x else np.array([0,0,0])
        return [i,*x['CA'],plddt,*co.round(3).tolist(),aa]
    full=[item(i,r,r['aa'],r['p']) for i,r in residues.items()]
    text=(ROOT/'inputs'/'5U8Q.cif').read_text()
    ref=load('5U8Q')
    op=shlex.split(text.split('_pdbx_struct_oper_list.vector[3]',1)[1].split('#',1)[0])
    matrix=[np.array(op[k+4:k+16],float).reshape(3,4) for k in [0,16]]
    ensure(np.allclose(matrix[0],np.eye(3,4)) and np.allclose(matrix[1],np.diag([-1,-1,1])@np.eye(3,4)),'Assembly operators')
    ensure(re.search(r'oper_expression\s+1,2\s',text) and re.search(r'asym_id_list\s+A,B,',text),'Assembly 1 mapping')
    receptor=[item(i+30,r['atoms'],AA[r['aa']]) for i,r in ref.items() if 'CA' in r['atoms']]
    ensure(all(r[-1]==seq[r[0]-1] for r in receptor) and len(receptor)==801,'5U8Q observed sequence')
    ensure({i[0] for i in receptor}&set(ids)=={437,461},'5U8Q observed site list')
    ligand={}
    for line in text.splitlines():
        if not line.startswith('ATOM '):continue
        row=line.split()
        if row[18]=='B' and row[20]=='1' and row[4] in ('.','A') and float(row[13])>0:
            ligand.setdefault(int(row[16]),{'aa':AA[row[17]]})[row[19]]=[float(v) for v in row[10:13]]
    hormone=[item(i,r,r['aa']) for i,r in ligand.items() if 'CA' in r]
    ensure(len(hormone)==48,'5U8Q IGF-1 coverage')
    return dict(af=full,rec=receptor,lig=hormone,ops=[m.tolist() for m in matrix],
                sites=ids,pae=[[float(r[str(j)]) for j in ids] for r in pae])
def atlas():
    data=model_data()
    path=build_view()
    local=path.read_text(encoding='utf-8')
    local=local.replace('IGF1R - Локальные контакты','IGF1R - Карта рецептора и локальные контакты')
    local=local.replace("document.querySelectorAll('canvas')","document.querySelectorAll('#local canvas')")
    local=local.replace('draw);init(431);','draw);init(431);window.initLocal=init;window.redrawLocal=draw;')
    template=(ROOT/'scripts'/'atlas.html').read_text(encoding='utf-8')
    css,body=template.split('<!--SPLIT-->')
    text=local.replace('</style></head>',css+'</style></head>').replace('<body><main>', '<body>'+body.replace('/*MODEL*/null',json.dumps(data,separators=(',',':'),allow_nan=False))+'<main id="local" hidden>')
    ensure(text.count('id="local"')==1 and text.count('window.initLocal=')==1,'Template integrity')
    from english import english
    enpath = path.with_name('IGF1R_3D_EN.html')
    enpath.write_text(english(text),encoding='utf-8')
    path.write_text(text,encoding='utf-8')
    print('Проверены 1367 позиций модели AlphaFold DB. В каждой копии 5U8Q видны 801 остаток рецептора и 48 остатков IGF-1.')
    print('Русская карта',path.name)
    print('Английская карта',enpath.name)
if __name__=='__main__':atlas()
