import itertools,collections
def basis(rows):
 b={}
 for a in rows:
  while a:
   p=a.bit_length()-1
   if p in b:a^=b[p]
   else:b[p]=a;break
 return b
def isin(a,b):
 while a:
  p=a.bit_length()-1
  if p not in b:return False
  a^=b[p]
 return True
hist=collections.Counter();same=collections.Counter();agg=collections.Counter();out=[]
for l in open('/tmp/rule30q5basis.out'):
 if not l.startswith('BASIS '):continue
 c,base,h,acc,*rows=map(int,l.split()[1:]);B=[p for p in range(8) if c>>p&1];m=len(B);topbit=1<<(2*m)
 for z in itertools.product((1,2,3),repeat=m):
  selected=sum(w<<(2*j) for j,w in enumerate(z));global_mask=sum(w<<(2*p) for p,w in zip(B,z))
  L=basis([x&selected for x in rows]);Lp=basis([x&(selected|topbit) for x in rows]);rank=len(L);rplus=len(Lp);assert rplus in (rank,rank+1)
  size=base<<rank;period=h if rplus>rank else 2*h;two=not isin(acc&selected,L)
  hist[period]+=1;same[two]+=1;agg[(period,rank)]+=1;out.append((global_mask,size,period,rank,two))
assert len(out)==65535 and len({x[0] for x in out})==65535
print('period histogram',sorted(hist.items()),'marked roots separated',same,'max orbit',max(x[1] for x in out))
print('full',next(x for x in out if x[0]==65535));print('max period',max(x[2] for x in out))
print('total marked orbit vertices with multiplicity',sum(x[1]*(1+x[4]) for x in out))
for x in sorted(out):print(*x)
