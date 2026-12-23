from fractions import Fraction as F
from collections import Counter,defaultdict
q=[F(0) for _ in range(8)];hist=Counter();tot=0
direct={int(x.split()[0]):list(map(int,x.split())) for x in open('/tmp/rule30q6direct.out')}
check={int(x.split()[0]):tuple(map(int,x.split()[1:3])) for x in open('/tmp/rule30q6orbit.out').readlines()[4:]}
for line in open('/tmp/rule30q6affine-fixed.out'):
 mask,size,h,fbits,rank,arank,ng,nb,*rows=map(int,line.split())
 assert (size,h)==check[mask]
 old=[(mask>>(2*p))&3 for p in range(8) if (mask>>(2*p))&3];sel=sum(w<<(2*j) for j,w in enumerate(old));leaves=[j for j in range(16) if sel>>j&1];obs=sum(3<<(2*j) for j in leaves);assert len(leaves)*2==fbits
 out=[];ncount=[]
 for k in (0,1):
  piv={};bad=False
  for r in rows:
   rhs=k*(r>>32);v=r&0xffffffff;assert v&~obs==0
   while v:
    p=v.bit_length()-1
    if p in piv:
     a,b=piv[p];v^=a;rhs^=b
    else:piv[p]=(v,rhs);break
   if not v and rhs:bad=True;break
  if bad:out.append(0);ncount.append(0);continue
  assert len(piv)==rank
  free=[j for j in range(32) if obs>>j&1 and j not in piv]
  pivs=sorted(piv.items());weights=0;cnt=0
  for z in range(1<<len(free)):
   f=sum(((z>>j)&1)<<p for j,p in enumerate(free))
   for p,(v,b) in pivs:
    f|=(b^((f&v).bit_count()&1))<<p
   ww=1
   for j in leaves:ww*=[3,1,1,-1][(f>>(2*j))&3]
   weights+=ww;cnt+=1
  if len(leaves)%2==0:weights=-weights
  out.append(weights);ncount.append(cnt);tot+=cnt
 if mask in direct:
  d=direct[mask];assert out==d[6:8] and ncount==d[8:10],(mask,out,d,ncount)
 hist[(bool(ncount[0]),bool(ncount[1]))]+=1
 for p in range(8):
  if p%h==0:q[p]+=F(2*h,size*4**len(leaves))*(out[0]+out[1]*(-1)**(p//h))
print('gauge mask count',tot,'profile histogram',hist,'limits',q)
