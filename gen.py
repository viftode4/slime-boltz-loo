import json,math,sys,csv
OB='/home/vlad/slime/inhabitants/obpose/home/ob/'
# auth->(chain,seq idx) from 29HN.cif
m={}
for l in open(OB+'29HN.cif'):
    if l.startswith('ATOM'):
        f=l.split(); m[(f[18],int(f[16]))]=(f[6] if False else f[18], int(f[8]))
# columns: label_asym=f[6], label_seq=f[8], auth_seq=f[16], auth_asym=f[18]
seqA='SMGKSVDMYIERAGDITWEKDAEVTGNSPRLDVALDESGDFSLVEE'
seqB='MKEVKKGETTDGVYRVMTRRLLGSTQVGVGVMQEGVFHTMWHVTKGAALRSGEGRLDPYWGDVKQDLVSYCGPWKLDAAWDGLSEVQLLAVPPGERAKNIQTLPGIFKTKDGDIGAVALDYPAGTSGSPILDKCGRVIGLYGNGVVIKNGSYVSAITQGKREEETPVE'
smi=json.load(open(OB+'chemcomp_smiles.json'))
rows=list(csv.reader(open(OB+'loo.csv')))[1:]
import argparse
ap=argparse.ArgumentParser(); ap.add_argument('n',type=int,nargs='?',default=6)
ap.add_argument('--residues',help='JSON [[chain,authseq],...] fixed pocket instead of per-ligand crystal pocket')
a=ap.parse_args(); n=a.n
fixed=json.loads(a.residues) if a.residues else None
out=0
for r in rows:
    id=r[0]; comp=id.split('_')[1]
    if comp not in smi: continue
    atoms=[];lig=[]
    for l in open(OB+f'loo-reference/{id}.pdb'):
        if l.startswith(('ATOM','HETATM')):
            xyz=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
            if l.startswith('HETATM'): lig.append(xyz)
            else: atoms.append((l[21],int(l[22:26]),xyz))
    res=set()
    for ch,rn,x in atoms:
        if min(math.dist(x,y) for y in lig)<4.5: res.add((ch,rn))
    cont=[]
    for ch,rn in (sorted(map(tuple,fixed)) if fixed else sorted(res)):
        k=m.get((ch,rn))
        if k: cont.append([k[0],k[1]])
    # sanity: chain ids in label_asym are A,B
    y=f"""version: 1
sequences:
  - protein:
      id: A
      sequence: {seqA}
      msa: empty
  - protein:
      id: B
      sequence: {seqB}
      msa: empty
  - ligand:
      id: L
      smiles: '{smi[comp]}'
constraints:
  - pocket:
      binder: L
      contacts: {json.dumps(cont)}
      max_distance: 6
templates:
  - cif: 29HN.cif
    force: true
    threshold: 2
"""
    open(f'{id}.yaml','w').write(y); out+=1
    print(id,len(cont),smi[comp])
    if out>=n: break
