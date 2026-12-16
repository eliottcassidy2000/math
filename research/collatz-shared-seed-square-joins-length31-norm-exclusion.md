# The first three shared-seed tape pairs all fail a joint norm test

The two fresh square-marked joins in the [length-30 census](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md) are **impossible through 31 shortcuts at each landing**, for every k≥7 and m≡1 (mod 8). This time the shared ternary guard does not suffice: three tape pairs pass it and the two separate square guards. The new exclusion uses the norm of the *joint* square test.

Let W=8^k m, seed W−5, and landings 3W/2−7 and 9W/4−10. A candidate requires a positive smaller start, a fresh incoming edge, and the sum of that start and its actual landing to be a square. Reverse words are written in order back from the landing, 0 for x→2x and 1 for x→(2x−1)/3. Freshness forces an initial 0, since the seed path arrived by an odd edge at both landings.

## Exact joint veto

For each remaining pair take a common progression W=W0+Qu that includes all admissible seeds, imposing only the joined ternary congruence and divisibility by 4. On it, write the two raw sums as Au+C and Bu+D. True squares x² and y² would satisfy
```
B x² − A y² = N := B C − A D.
```
If p∤AB, AB is a quadratic nonresidue (mod p), and p exactly divides N, reduction modulo p forces x and y both divisible by p. This would make the left side divisible by p², a contradiction. The [joint Pell test](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md) consequently stops before unit orbits on all three pairs. The broadening to W∈4ℤ in this last step is deliberate: it proves the veto uniformly across k.

| Lengths | A | C | B | D | N | Veto prime |
|---|---:|---:|---:|---:|---:|---:|
| 31,21 | 11268536098 | 6717305654 | 15046824627 | 8969587468 | −25632878806 | 41 |
| 31,28 | 11268536098 | 6717305654 | 11265659571 | 6715590924 | −14177660118 | 43 |
| 29,31 | 10194794274 | 3467519780 | 12607836851 | 4288259524 | 23154247204 | 773 |

At length 32 there are 21 pairs at the same intermediate guard. The odd norm veto and finite joint prime-power screens eliminate 16; the remaining five are **not** asserted to be witnesses. This extension says nothing about ordinary (unmarked) joins or eventual Collatz descent.

## Exhaustive replay for 31

The compiler tracks inverse affine maps (aW+b)/d. Integrality forces a ternary congruence: the highest inverse denominator implies all intermediate denominators. For W≥2²¹, the compiler tests that each slope a/d<1 is below the seed at the lower endpoint and hence everywhere above it. It also checks that no noncontracting map is below at that endpoint. For pruning only, replace every remaining inverse operation by the pointwise lesser inverse odd formula; this lower-bounds all completed inverses of the remaining length, and a nonnegative slope difference and lower-endpoint check certify the prune. Shorter completions are covered too: repeated inverse odd iterates decrease whenever the current value stays above −1, and if the final lower bound is at least the positive seed then all its previous values are above it. Negative starts may be left in this necessary filter, which cannot invalidate an exclusion.

For the individual square tests use raw sum (3^j(2^l+3^h)W/2^j+C0)/3^h at landing j, with C0=(b−d z_j)/2^j. When v2(C0)+3≤21−j, W's minimum dyadic valuation makes the valuation and odd unit controlled by C0/3^h; otherwise the compiler does not veto. For odd primes exactly dividing 2^l+3^h to order e, if v_p(C0)<e its leading valuation and unit are immutable on the original seed ray. The Python replay only evaluates these odd vetoes on joined prefixes.

Compile and run the first block as `g++ -O3 replay.cpp -o replay && ./replay 31`, then save the Python block as `replay.py` and run `python replay.py 31` with SymPy installed. File paths are under /tmp.

```cpp
#include <bits/stdc++.h>
using namespace std; using I=__int128_t; using U=unsigned long long;
long long P[60],T[60], iv[60][60]; int L,J; I B0=I(1)<<21; FILE* out; long long nodes,emit;
long long mod(I x,long long p){auto w=(long long)(x%p); return w<0?w+p:w;}
long long inv(long long x,long long p){long long a=p,b=x;I u=0,v=1;while(b){auto q=a/b;auto r=a%b;a=b;b=r;I z=u-q*v;u=v;v=z;}return mod(u,p);}
void dfs(int l,int h,I a,I b,I d,U w){
 ++nodes; auto g=P[min(h,J)]; if(b%g) return;
 if(a<d){
  if(a*B0+b>=(B0-5)*d) abort();
  I c=(b-(J==1?7:10)*d)/T[J], D=d/T[J];int v=0;
  if(c)while(c%2==0){c/=2;++v;}
  if(!c||v+3>21-J||(!(v&1)&&mod(c*D,8)==1)){
   auto R=h>J?mod(-(b/g)*iv[l][h-J],P[h-J]):0;
   // Store b/T[J] indirectly via tape word.
   fprintf(out,"%d %d %llu %lld\n",l,h,w,R);++emit;
  }
 }else{
  if(a*B0+b<(B0-5)*d) abort();
  if(l<L){I D=T[L-l],Q=P[L-l],pa=a*D,pb=D*(b-d)+d*Q,pd=d*Q;
   if(pa>=pd&&pa*B0+pb>=(B0-5)*pd)return;}
 }
 if(l<L){dfs(l+1,h,2*a,2*b,d,w*2);dfs(l+1,h+1,2*a,2*b-d,3*d,w*2+1);}
}
int main(int argc,char**argv){L=atoi(argv[1]);P[0]=T[0]=1;for(int i=1;i<=L;i++){P[i]=3*P[i-1];T[i]=2*T[i-1];}
for(int l=1;l<=L;l++)for(int h=1;h<=L;h++)iv[l][h]=inv(T[l]%P[h],P[h]);
for(J=1;J<=2;J++){string name="/tmp/join"+to_string(L)+"-"+to_string(J);out=fopen(name.c_str(),"w");nodes=emit=0;dfs(1,0,2*P[J],-2*(J==1?7:10)*T[J],T[J],0);fclose(out);cerr<<L<<" "<<J<<" "<<nodes<<" "<<emit<<"\n";}
}

```

```python
import sys
from collections import Counter,defaultdict
from functools import cache
from sympy import factorint
L=int(sys.argv[1])
@cache
def fac(l,h):return factorint(2**l+3**h)
def data(j,row):
 l,h,w,r=row; z=(7,10)[j-1]; d=2**j; b=-2*z*d
 for bit in f'{w:0{l}b}'[1:]:
  if bit=='1': b=2*b-d; d*=3
  else:b*=2
 return 2**l+3**h,(b-z*d)//2**j,3**h
def ok(j,row):
 l,h,w,r=row; A,C,D=data(j,row)
 for p,e in fac(l,h).items():
  v=0;c=C
  while v<e and c%p==0:c//=p;v+=1
  if v<e and (v%2 or pow(c*D%p,(p-1)//2,p)!=1):return False
 return True
def run(limit):
 g=defaultdict(list); ancestors=defaultdict(list)
 def rows(j):
  with open(f'/tmp/join{L}-{j}') as f:
   for line in f:
    row=tuple(map(int,line.split()))
    if row[0]<=limit:yield row
 P=[3**k for k in range(L+1)]
 for b in rows(2):
  d=max(0,b[1]-2);r=b[3];g[d,r].append(b)
  for k in range(d):ancestors[k,r%P[k]].append(b)
 pairs=[]; candidates=0
 for a in rows(1):
  d=max(0,a[1]-1);r=a[3]; tail=ancestors.get((d,r))
  hits=[]
  if tail:hits.extend(tail)
  for k in range(d+1):
   q=g.get((k,r%P[k]))
   if q:hits.extend(q)
  candidates+=len(hits)
  if hits and ok(1,a):
   pairs.extend((a,b) for b in hits if ok(2,b))
 print('limit',limit,'dyadic joined',candidates,'guarded joined',len(pairs),flush=True)
 print(Counter((a[0],b[0],a[3]%3) for a,b in pairs),flush=True)
 return pairs

def shared_forms(a,b):
 n=max(a[1]-1,b[1]-2); q=3**n
 r=a[3] if a[1]-1==n else b[3]
 assert r%3**(a[1]-1)==a[3] and r%3**(b[1]-2)==b[3]
 root=r+q*(-r*pow(q,-1,4)%4)
 out=[]
 for j,row in enumerate((a,b),1):
  N,C,D=data(j,row)
  S=3**j*N
  assert (S*(root//2**j)+C)%D==0 and (S*(4*q//2**j))%D==0
  out.append((S*(4*q//2**j)//D,(S*(root//2**j)+C)//D))
 return root, 4*q, out
bank=run(31)
assert len(bank)==3
seen=[]
for a,b in bank:
 _,_,((A,C),(B,D))=shared_forms(a,b)
 p={(31,21):41,(31,28):43,(29,31):773}[a[0],b[0]]
 N=B*C-A*D
 assert p in factorint(abs(N)) and N%p==0 and N%(p*p)!=0
 assert pow(A*B%p,(p-1)//2,p)==p-1
 seen.append((a[0],b[0],N,p))
assert sorted(seen)==[(29,31,23154247204,773),(31,21,-25632878806,41),(31,28,-14177660118,43)]

```
