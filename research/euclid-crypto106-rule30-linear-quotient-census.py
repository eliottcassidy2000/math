from collections import Counter
def calc(mask,t):
 B=[p for p in range(1<<t) if mask>>p&1]
 ids=[{0:0},{0:1}];n=2
 for l in range(1,t+1):
  p=sorted({v>>(t-l) for v in B});ids.append({a:n+i for i,a in enumerate(p)});n+=len(p)
 def red(v,b):
  for p,a in sorted(b.items(),reverse=True):
   if v>>p&1:v^=a
  return v
 def insert(b,v):
  v=red(v,b)
  if v:b[v.bit_length()-1]=v
 Ms=[{},{}]
 for l in range(2,t+2):
  prev=ids[l-1];cur=ids[l];older=ids[l-2];B0=[];D=[]
  for p in prev:
   if 2*p in cur and 2*p+1 in cur:
    B0.append((1<<cur[2*p])^(1<<cur[2*p+1]));D.append(red(1<<older[p>>1],Ms[l-2]))
  piv={};M={}
  for i,v in enumerate(D):
   q=B0[i]
   while v:
    k=v.bit_length()-1
    if k in piv:
     a,b=piv[k];v^=a;q^=b
    else:piv[k]=(v,q);break
   if not v:insert(M,q)
  Ms.append(M)
 basis=[v for M in Ms for v in M.values()]
 def step(x):
  c=x&1;y=x^(c<<1)
  for l in range(1,t+1):
   for p,j in ids[l+1].items():
    a=c if l==1 else ((x>>ids[l-1][p>>2])&1)^((p>>1)&1)
    b=((x>>ids[l][p>>1])&1)^(p&1);y^=(a|b)<<j
  return y
 x=0;period=0
 while True:
  x=step(x);period+=1
  if all((x&v).bit_count()%2==0 for v in basis):break
  assert period<=1<<(t+2)
 return n,len(basis),period,(1<<(n-len(basis)))*period # use parentheses? fixed below
for t,fn in [(2,'/tmp/rule30q4gauge-fast.out'),(3,'/tmp/rule30q5gauge-fast.out'),(4,'/tmp/rule30q6orbit.out')]:
 R=Counter();fail=[]
 for line in open(fn):
  if t==4 and not line[0].isdigit():continue
  a=line.split();mask=int(a[0]);size=int(a[2] if t<4 else a[1]);h=int(a[4] if t<4 else a[2]);n,k,p,_=calc(mask,t);expected=(1<<(n-k))*p
  if (size,h)!=(expected,p):fail.append((mask,size,h,expected,p,k))
  R[(n-size.bit_length()+1,k-(p.bit_length()-1))]+=1
 print(t,'fail',len(fail),'examples',fail[:10],'codim pairs',R,flush=True)

import random
R={int(x.split()[0]):list(map(int,x.split())) for x in open('/tmp/rule30q6affine-fixed.out')}
def gbasis(rows):
 b={}
 for a in rows:
  while a:
   p=a.bit_length()-1
   if p in b:a^=b[p]
   else:b[p]=a;break
 return b
random.seed(103)
for z in [2**32-1]+[random.getrandbits(32) for _ in range(10000)]:
 par=sum(1<<j for j in range(16) if z>>(2*j)&3);a=R[par];mask,size,h,fbits,rank,arank,ng,nb,*rows=a
 old=[(par>>(2*p))&3 for p in range(8) if (par>>(2*p))&3];sel=sum(w<<(2*j) for j,w in enumerate(old));leaves=[j for j in range(16) if sel>>j&1];actual=[j for j in range(16) if par>>j&1];obs=sum(((z>>(2*k))&3)<<(2*j) for j,k in zip(leaves,actual));K=gbasis([r&obs for r in rows]);Kp=gbasis([r&(obs|(1<<32)) for r in rows]);sz=size<<len(K);hp=h if len(Kp)>len(K) else 2*h
 n,k,p,exp=calc(z,5);assert (sz,hp)==(exp,p)
print('q7 full and 10000 seeded topologies all agree')
