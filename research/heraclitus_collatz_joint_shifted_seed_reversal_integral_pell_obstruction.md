# The first two shifted-square marks on the 19-step expanding Collatz join do not glue

From the [adjacent expanding-reversal family](https://github.com/eliottcassidy2000/math/blob/e66656ee02d4c73865227aa789bd0a3a41f9bb2a/research/littlewood-collatz-growing-adjacent-first-merge-before-descent.md), take m=8. The odd start is x=256u−1, and at the reversal its landing is L=(3^9u−1)/32. The marked address is 3^9u≡449 mod 2048, equivalently L≡14 mod 64 once u is integral. [The separate square tests](https://github.com/eliottcassidy2000/math/blob/16f9cc8449a43a42d155d279da7265edf0b4c1db/research/heraclitus_collatz_expanding_adjacent_rail_fixed_shift_square_classification.md) realize x+2 and L+3 individually on infinitely many valid adjacent pre-drop joins. Here they are tested on the **same** parameter u.

## Every local test passes

Write x+2=a² and L+3=b². Then a²=256u+1, and 32b²=3^9 u+95.

* At 2, choose any u in the marked 2-adic class. The first radicand is 1 mod 8. The second is the integer L+3≡17 mod 64, hence a square in Z₂.
* At 3, take u=0 locally. The radicands are 1 and 95/32≡1 mod 3, hence both are squares in Z₃. The address modulus 2048 is a unit there.
* At any other prime the eliminated equation below has the integral solution (X,Y)=(100,11). Dividing by the powers of 2 and 3 in the definitions of X and Y and solving for u gives local integral values. The dyadic mark imposes no extra condition there. Over the reals, arbitrarily large positive u makes both radicands positive.

Thus these tests can never reject the pair of square marks place by place.

## The integral Pell orbits miss the required ternary sublattice

Eliminate u and put X=128b, Y=81a. The exact equation is
```
X² − 6Y² = 9274.
```
There is no integral solution with 9 dividing Y, much less with 81 dividing it. To see this, let ε=5+2√6. After multiplying by −1 if needed and by a suitable integer power of ε, any solution has α=X+Y√6 in [√9274, ε√9274). Its conjugate is 9274/α. Therefore 0≤Y<2√9274<193. Direct integer square testing leaves exactly (100,11) and (368,145). Modulo 9 the unit action is (X,Y)↦(5X+12Y,2X+5Y). The first orbit's Y coordinates are 2,3,1,7,6,8; the second has 1,3,2,8,6,7. Neither contains zero. Signs and negative powers cannot repair this exclusion, since the unit matrix is invertible.

So there are infinitely many valid instances of each individual mark but **no integral instance of both** at this m. The failure is in gluing integer marks, not in the local height checks or in the real expanding reversal. This does not say whether another m, another pair of shifts, or all candidate Collatz trajectories admit a smaller-source certificate.

## Exact replay

```js
const hits=[], lists=[];
for(let y=0;y<193;y++){
 const x=Math.trunc(Math.sqrt(9274+6*y*y));
 if(x*x!==9274+6*y*y)continue;
 hits.push([x,y]);let a=x%9,b=y%9,list=[];
 do{list.push(b);[a,b]=[(5*a+12*b)%9,(2*a+5*b)%9];}while(a!==x%9||b!==y%9);
 lists.push(list);
}
if(String(hits)!=="100,11,368,145"||lists.some(x=>x.length!==6||x.includes(0)))throw Error("orbit");
console.log({hits,lists});
```

## Parity of the reversal length changes the integral problem

For odd m≥9 put A=3^((m+1)/2), B=2^((m+5)/2), C=3^(m+1)−95·2^m>0. The two shifts require the **split** equation
```
(Aa−Bb)(Aa+Bb)=C.
```
Writing the factors as s≤t=C/s gives a=(s+t)/(2A) and b=(t−s)/(2B). Require both integral, b≡±9 mod 32 (equivalent to b²≡17 mod 64), and u=(a²−1)/2^m>0. These conditions are sufficient as well: the elimination identity gives 32(b²−3)+1=3^(m+1)u, and b²≡17 fixes the marked address. So each odd m has a finite sharp divisor test, with u≤(floor((C+1)/(2A))²−1)/2^m. The exact scan below rejects every odd m from **9 through 75** for the two shifts. Factorization is supplied by a library, but independently certified by recursive factorization of q−1 and a full-order modular witness for each purported prime q.

For even m the equation is instead a genuine Pell norm,
```
X²−6Y² = 2(95·2^m−3^(m+1)),
X=2^((m+6)/2)b,       Y=3^(m/2)a.
```
If one integral solution realizes both marks, there are infinitely many: take a power of 5+2√6 whose matrix is the identity modulo 2^((m+6)/2+5)·3^(m/2). Every such powered iterate preserves the two divisibility marks and b≡±9 mod 32, hence the same Collatz address. Choose the positive sign of the real embedding in the norm orbit, then sufficiently large forward powers give unbounded positive u. This does not show any even m succeeds; m=8 is the exact negative example above. It cleanly separates finite split-norm exclusion from an integral Pell orbit meeting a specified sublattice.

```python
from math import gcd
from sympy import factorint
from functools import lru_cache
@lru_cache(None)
def verified_factor(n):
 f={int(p):int(j) for p,j in factorint(n).items()}
 a=1
 for p,j in f.items(): a*=p**j
 assert a==n
 for p in f:
  if p==2:continue
  assert p>2 and p%2
  q=verified_factor(p-1)
  w=next((a for a in range(2,10000) if pow(a,p-1,p)==1 and all(gcd(pow(a,(p-1)//r,p)-1,p)==1 for r in q)),None)
  assert w is not None,(p,q) 
 return f
def divisors(n):
 Q=[1]
 for p,k in verified_factor(n).items():Q=[a*p**j for a in Q for j in range(k+1)]
 return Q
rows=[]
for m in range(9,76,2):
 P=3**(m+1); E=2**m; C=P-95*E; S=3**((m+1)//2);B=2**((m+5)//2)
 cand=[]
 for s in divisors(C):
  t=C//s
  if s>t:continue
  U=(t-s)//2;V=(t+s)//2
  if U%B or V%S:continue
  b,a=U//B,V//S
  if b%32 not in (9,23):continue
  assert (a*a-1)%E==0
  u=(a*a-1)//E
  assert u*P%2048==449
  if u>0:cand.append((u,a,b))
 assert not cand,(m,cand)
 rows.append((m,len(divisors(C))))
print(rows)
```
