from itertools import combinations, permutations
A=[(0,-1,1,k,l) for k,l in [(-7820,-263580),(-10,-20),(0,0)]]
def pointgear(a,p):
 a1,a2,a3,a4,a6=a
 # Complete the square Y = y+(a1*x+a3)/2
 inv=pow(2,-1,p)
 b=(a2+a1*a1*inv*inv)%p
 c=(a4+a1*a3*inv)%p
 d=(a6+a3*a3*inv*inv)%p
 C=(b,c,d)
 D={}
 for y in range(p):D.setdefault(y*y%p,[]).append(y)
 return C,[None]+[(x,y) for x in range(p) for y in D.get((x**3+b*x*x+c*x+d)%p,[])]
def add(P,Q,C,p):
 if P is None:return Q
 if Q is None:return P
 x,y=P;u,v=Q; b,c,d=C
 if x==u and (y+v)%p==0:return None
 s=((v-y)*pow(u-x,-1,p) if x!=u else (3*x*x+2*b*x+c)*pow(2*y,-1,p))%p
 xx=(s*s-b-x-u)%p
 return xx,(s*(x-xx)-y)%p
def mul(k,P,C,p):
 R=None
 while k:
  if k&1:R=add(R,P,C,p)
  P=add(P,P,C,p)
  k//=2
 return R
def triangles(n,mask):
 arcs={(i,j) for i in range(n) for j in range(i)}
 free=[(2,0)] if n==3 else [(3,0),(2,0),(3,1)]
 for k,(a,b) in enumerate(free):
  if mask>>k&1:arcs.remove((a,b));arcs.add((b,a))
 return arcs,{tuple(t) for t in combinations(range(n),3) if all(sum((x,y) in arcs for y in t)==1 for x in t)}

def point_summary(a,p):
 C,ps=pointgear(a,p)
 return len(ps),sum(mul(5,P,C,p) is None for P in ps)

def product(n,power,step=1,mod=11):
 c=[1]+[0]*(n-1)
 for j in range(step,n,step):
  for _ in range(power):
   for k in range(n-1,j-1,-1):
    c[k]=(c[k]-c[k-j])%mod
 return c

def main():
 assert [point_summary(a,31) for a in A]==[(25,5),(25,25),(25,5)]
 assert [point_summary(a,41) for a in A]==[(50,5),(50,25),(50,5)]
 assert [point_summary(a,61) for a in A]==[(50,25),(50,25),(50,5)]
 E4=(0,0,0,-1,0); F4=(0,0,0,4,0)
 E8=(0,-7,0,-144,0); F8=(0,14,0,625,0)
 for p,w in [(3,4),(5,8)]:
  assert len(pointgear(E4,p)[1])==len(pointgear(F4,p)[1])==w
 for p,w in [(7,8),(11,16)]:
  assert len(pointgear(E8,p)[1])==len(pointgear(F8,p)[1])==w
 from fractions import Fraction
 def dx(x,a,b):
  return Fraction((x*x-b)**2,4*x*(x*x+a*x+b))
 assert 60**2==5*(5**2+14*5+625)
 assert dx(5,14,625)==25 and dx(25,14,625)==0
 assert dx(2,0,4)==0 and 4**2==2*(2**2+4)
 a,t=triangles(4,1); b,u=triangles(4,6)
 ss=[s for s in permutations(range(4)) if {(s[i],s[j]) for i,j in a}==b]
 assert ss==[(2,0,3,1)]
 R=lambda v:tuple(sorted(3-i for i in v))
 assert all({R(v) for v in S}==S and all(R(v)!=v for v in S)
            for S in [t,u,triangles(4,7)[1]])
 def lift(s,v):return tuple(sorted(s[i] for i in v))
 s=ss[0]
 assert {lift(s,v) for v in t}==u and all(R(lift(s,v))==lift(s,R(v)) for v in t)
 assert [sum(len(triangles(n,m)[1]) for m in ms) for n,ms in [(3,[0,1]),(4,[0,7]),(4,[1,6])]]==[1,2,4]
 n=100
 x=product(n,2); y=product(n,2,11); z=product(n,24)
 assert [sum(x[k]*y[j-k] for k in range(j+1))%11 for j in range(n)]==z
 print("level-11 5-probes, 2-isogenous order-4/8 pairs, triangle torsors and eta congruence verified")
if __name__=='__main__':
 main()
