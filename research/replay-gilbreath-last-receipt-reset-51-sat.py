import ctypes as c, sys, re, os
LIB=c.CDLL('libz3.so.4'); ptr=c.c_void_p
LIB.Z3_mk_config.restype=ptr;LIB.Z3_mk_context.argtypes=[ptr];LIB.Z3_mk_context.restype=ptr
LIB.Z3_eval_smtlib2_string.argtypes=[ptr,c.c_char_p];LIB.Z3_eval_smtlib2_string.restype=c.c_char_p
LIB.Z3_del_config.argtypes=[ptr];LIB.Z3_del_context.argtypes=[ptr]
mode=sys.argv[1] if len(sys.argv)>1 else 'sat'
K=51; rows=[list(map(int,l.split()))[1:] for l in open('/tmp/gilDom.txt')]
# parity masks may contain tuples but every genuine lift is a model of this relaxation.
G=[];N=1967000;a=1965289
bs=bytearray(N+1)
for p in range(2,int(N**.5)+1):
 if not bs[p]: bs[p*p::p]=b'\x01'*((N-p*p)//p+1)
P=[i for i in range(3,N+1,2) if not bs[i]]; ai=P.index(a)
old=[0]*len(rows)
for j in range(1,ai+1):
  c0=(P[j]-P[j-1])//2
  for d in range(min(j,len(rows))):
    y=old[d];old[d]=c0;c0=abs(c0-y)
true=[[(P[ai+j+1]-P[ai+j])//2 for j in range(K)]]
for d in range(len(rows)-1):
 true.append([abs(true[-1][j]-(true[-1][j-1] if j else old[d])) for j in range(K)])
L={}; ds={}; C=[]; names=[]
def vals(m):return [i for i in range(m.bit_length()) if m>>i&1]
def put(t,d,vs):
 ds[t,d]=vs
 if len(vs)==1:
  L[t,d]={vs[0]:'true'};return
 L[t,d]={a:f'x_{t}_{d}_{a}' for a in vs}
 for x in L[t,d].values(): names.append(x)
def row(t,d,a):return L[t,d].get(a,'false')
def neg(a):return ('false' if a=='true' else 'true' if a=='false' else '(not '+a+')')
def emit(*a):
 if 'true' in a:return
 a=tuple(dict.fromkeys(x for x in a if x!='false'))
 C.append('(assert '+(a[0] if len(a)==1 else '(or '+' '.join(a)+')' if a else 'false')+')')
# reconstruct legal D, including independent cap skylines
sky=[-1]*64
for d,v in enumerate(old):
 for h in range(2,v+1):sky[h]=d
assert sky[2]==77 and max(old)==20
for d in range(len(rows)-1):
 vs=[v for v in range(old[d]%2,21,2) if all((q!=d or v>=k) and (d<=q or v<k) for k,q in enumerate(sky) if k>=2)]
 put(0,d,vs)
for d,R in enumerate(rows):
 for t,mask in enumerate(R,1):put(t,d,vals(mask))
for ls in L.values():
 v=list(ls.values())
 if len(v)>1:
  emit(*v)
  for i in range(len(v)):
   for j in range(i):emit(neg(v[i]),neg(v[j]))
for d in range(len(rows)-1):
 for t in range(1,K+1):
  X,Y,Z=(t,d),(t-1,d),(t,d+1)
  for x in ds[X]:
   for y in ds[Y]:
    emit(neg(row(*X,x)),neg(row(*Y,y)),row(*Z,abs(x-y)))
  for z in ds[Z]:
   for x in ds[X]:
    emit(neg(row(*Z,z)),neg(row(*X,x)),row(*Y,x-z),row(*Y,x+z))
   for y in ds[Y]:
    emit(neg(row(*Z,z)),neg(row(*Y,y)),row(*X,y-z),row(*X,y+z))
test=[row(K,d,v) for d in range(len(rows)) for v in ds[K,d] if v!=true[d][-1]]
if len(sys.argv)>2 and sys.argv[2]!='all':
 d=int(sys.argv[2]);test=[row(K,d,v) for v in ds[K,d] if v!=true[d][-1]]
emit(*test)
tmo=int(os.environ.get('Z3_TIMEOUT','120000'))
S=f'(set-option :timeout {tmo})\n'+''.join(f'(declare-const {x} Bool)\n' for x in names)+'\n'.join(C)+'\n'
if mode=='sat':S+='(check-sat-using sat)'
elif mode=='smt':S+='(check-sat)'
else:raise ValueError(mode)
print("model",len(names),len(C),len(test),flush=True)
cfg=LIB.Z3_mk_config();ctx=LIB.Z3_mk_context(cfg);LIB.Z3_del_config(cfg)
ans=LIB.Z3_eval_smtlib2_string(ctx,S.encode()).decode();print(ans,flush=True)
if len(sys.argv)<=2 or sys.argv[2]=='all':
 assert (len(names),len(C),len(test))==(16134,315189,28)
 assert ans.strip()=='unsat', ans
if ans.strip()=='sat':
 out=LIB.Z3_eval_smtlib2_string(ctx,('(get-value ('+' '.join(x for x in names if x.startswith('x_0_'))+'))').encode()).decode()
 selected=[(int(d),int(v)) for d,v in re.findall(r'x_0_(\d+)_(\d+) true',out)]
 print('witness edits',[(d,old[d],v) for d,v in selected if old[d]!=v],flush=True)
LIB.Z3_del_context(ctx)

