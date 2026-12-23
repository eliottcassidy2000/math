import itertools, collections, sympy as sp
from fractions import Fraction
Pvals=[1,2,3,4,5,6,7,8,9,10,11,16,32,64,128,256]
counts={P:Fraction(0) for P in Pvals}
# events (i,j): d has phase i, e_i has phase j, next column exists
terms=[]
for mask in range(1,16):
 events=[(k//2,k%2) for k in range(4) if mask>>k&1]
 branches=sorted({i for i,j in events});k=len(events);states=list(itertools.product(range(2),repeat=2+len(branches)))
 starts=[i for i,z in enumerate(states) if not any(z[1:])]
 # boundary d and each e_i marked zero at t=0
 for signmask in range(1<<k):
  M=sp.zeros(len(states))
  for i,x in enumerate(states):
   c,d=x[:2]; e=dict(zip(branches,x[2:]))
   for l,y in enumerate(states):
    u,v=y[:2]; ee=dict(zip(branches,y[2:]))
    if any(e[t]^ee[t] != c|(d^t) for t in branches):continue
    for b in (0,1):
     if b<=(c^u) and (b|c)==(d^v):
      g=sum((d^a)|(e[a]^j) for z,(a,j) in enumerate(events) if signmask>>z&1)
      M[i,l]+=2**b*(-1)**g
  w=Fraction((-1)**(k+1),2**k)
  # diagonal at allowed initial states, not unmarked trace
  for P in Pvals:
   A=M**P;n=sum(int(A[i,i]) for i in starts)
   counts[P]+=w*n
  terms.append((mask,signmask,w,tuple(starts),M))
for P in Pvals:
 n=counts[P];assert n.denominator==1
 q=n/(4**P+(-2)**P)
 print(P,n,float(q),flush=True)
x=sp.symbols('x');total={4:Fraction(0),-4:Fraction(0)};edge=collections.Counter()
for mask,sign,w,starts,M in terms:
 assert all(sum(abs(a) for a in M.row(i))<=4 for i in range(M.rows))
 p=sp.Poly(M.charpoly(x).as_expr(),x);d=p.degree()
 rev=sp.Poly(sum(co*16**i*x**(d-i) for (i,),co in p.terms()),x)
 g=sp.gcd(p,rev).monic(); assert g.as_expr() in (1,x-4,x+4)
 edge[str(g.as_expr())]+=1
 for lam in (4,-4):
  if p.eval(lam)==0:
   Q=p.exquo(sp.Poly(x-lam,x));assert Q.eval(lam)!=0
   acc=sp.zeros(M.rows);I=sp.eye(M.rows)
   for coef in Q.all_coeffs():acc=acc*M+coef*I
   val=sum(acc[i,i] for i in starts)/Q.eval(lam)
   total[lam]+=w*Fraction(int(val.p),int(val.q))
print('peripheral_gcd',edge,'contributions',total,'even',sum(total.values()),'odd',total[4]-total[-4])
