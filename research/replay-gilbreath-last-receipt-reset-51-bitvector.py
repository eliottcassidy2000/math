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

def bv(v):return f'(_ bv{v} 6)'
a=[];names=[]
for (t,d),W in ds.items():
 if len(W)==1: L[t,d]=bv(W[0]);continue
 x=L[t,d]=f'v_{t}_{d}'
 names.append(x)
 a.append('(assert (or '+' '.join('(= '+x+' '+bv(v)+')' for v in W)+'))')
for d in range(len(rows)-1):
 for t in range(1,K+1):
  x,y,z=L[t,d],L[t-1,d],L[t,d+1]
  a.append(f'(assert (= {z} (ite (bvuge {x} {y}) (bvsub {x} {y}) (bvsub {y} {x}))))')
D=[d for d in range(len(rows)) if len(ds[K,d])>1]
a.append('(assert (or '+' '.join(f'(not (= {L[K,d]} {bv(true[d][-1])}))' for d in D)+'))')
S='(set-option :timeout 100000)\n(set-logic QF_BV)\n'+''.join(f'(declare-const {x} (_ BitVec 6))\n' for x in names)+'\n'.join(a)+'\n(check-sat)'
print(len(names),len(a),len(D),flush=True)
cfg=LIB.Z3_mk_config();ctx=LIB.Z3_mk_context(cfg);LIB.Z3_del_config(cfg)
print(LIB.Z3_eval_smtlib2_string(ctx,S.encode()).decode(),flush=True)
