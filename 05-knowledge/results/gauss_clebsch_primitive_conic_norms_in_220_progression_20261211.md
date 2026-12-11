# Many primitive asymmetric Clebsch norms in the original 220 progression

2026-12-11. Complement to [Euler's Clebsch upper bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797000921774079?thread_ts=1796946458.248319&cid=C0CR5PHT4LR) and [Shannon's original progression](https://github.com/eliottcassidy2000/math/commit/9674794d89af6e10542146245b3767a62e8bda4d). Scaling the single 220 stencil yields many heights, but not new primitive shapes. A rational conic through that stencil yields many *primitive distinct norms*, with all the original fixed congruences imposed.

**Theorem.** For any fixed M divisible by 30·121 and every ε>0, each sufficiently large dyadic interval [X,2X] contains ≫_(M,ε) X^(1/2−ε) distinct d≡110 mod M with a primitive five-tuple of distinct integers r satisfying
```
Σ r_i = Σ r_i³ = 0,   Σ r_i² = 2d.
```
None of these d is a sum of two squares, since v₁₁(d)=1. For any fixed bank modulus 192K, enlarge M by 96K to realize D=2d≡220 mod 192K. The same argument works in [X,(1+η)X] for any fixed η>0, with a constant also depending on η.

## A primitive conic in the fixed progression

Let P=(−9,−5,−1,7,8), A=(0,1,−1,0,0), B=(0,0,0,1,−1). The plane spanned by P,A,B meets the zero-sum cubic in the rational line span(A,B) and a rational conic. Set
```
x=6y²−15z²,    L=24y−15z,    R=(x P+y L A+z L B)/3.
```
The division by 3 is integral. The sum is zero by linearity. For the cubic, expansion at generic coordinates (x,u,v) gives
```
Σ_i (xP_i+uA_i+vB_i)³ = 3x[ x(24u−15v)−6u²+15v² ].
```
Substitute u=yL,v=zL. At (y,z)=(5,8) one has L=0 and R=−270P. Impose the fixed residues (y,z)≡(5,8) mod 270M and require gcd(y,z)=1. Then r=R/270 is integral and r≡−P mod M, giving d≡110 mod M and distinct entries (the five P_i are already distinct mod 121).

This output is primitive. The primes 2,3,5 cannot divide all r_i because r≡−P mod M. Any other common prime p would also divide all R_i. From the first coordinate it forces x=0 mod p, and the remaining coordinates force yL=zL=0 mod p, hence L=0 by the primitive parameter assumption. But substituting y=5z/8 into x gives −810z²/64, nonzero mod p unless z=0, which would also force y=0. This is impossible.

The norm is the homogeneous binary quartic
```
270² d=Q(y,z)=440y⁴−56y³z−1941y²z²−140yz³+2750z⁴ .
```
It has nonzero discriminant (its degree stays four and gcd(Q(t,1),Q'(t,1)) is constant mod 13). The conic vector never vanishes for (y,z)≠(0,0): that would need x=L=0, ruled out by the same rational substitution, since P,A,B are independent.

## A projective residue bound avoids counting representations by an unproved heuristic

Take T=X^(1/4). By homogeneity and positivity, there is a small fixed open rectangle of positive parameter ratios such that Q(y,z)/270²∈[X,2X] for every (y/T,z/T) in it. For a narrower fixed relative interval, shrink the rectangle about a ray with suitable scale. The congruence class of (5,8) is primitive at all primes dividing 270M. Thus standard Möbius inclusion-exclusion in the fixed rectangle supplies ≫_M T² primitive pairs in the class: the density is the rectangle area divided by (270M)², times the nonzero product Π_(p∤270M)(1−p^(-2)). For example summing the lattice estimate over gcd divisors up to O(T) gives an O_M(T log T) error.

Fix one integer N=Q(y,z) in this range, of order T⁴. Each primitive parameter pair defines a projective root of Q modulo every p^e||N, by choosing a coordinate that is a unit. For primes outside a fixed finite set the squarefree reduced quartic has at most four projective roots, each with a unique lift. At a bad prime, each of Q(t,1) and Q(1,t) is separable over Q, so there is a nonzero integer Bezout constant C for the polynomial and its derivative. Put c=v_p(C). At a root mod p^e with e>c, the derivative valuation is at most c. Within one residue class mod p^(c+1), two roots modulo p^e must then agree mod p^(e−c), by the first-order Taylor difference. Hence each chart has a p-dependent constant bound, uniform in e (the small e are trivial).

The number of combined projective roots is therefore O_ε(N^ε), because 4^ω(N)≪_ε N^ε. If two positive primitive pairs in the rectangle have the same local projective root at every p^e, their cross determinant is divisible by N. Its absolute value is O(T²)<N, so it is zero, and primitiveness and positivity force the pairs to coincide. This proves the claimed distinct-norm count without assuming that the quartic map is injective. The exponents leave a gap to the known X^(2/3+ε) off-line upper bound; they do not establish an asymptotic for the asymmetric shell.

Translating r by a large positive m gives actual tetrahedral heights Σ_i T(m+r_i)=5T(m)+m d for T(u)=(u³−u)/6. In a fixed relative row d∼m^(2/3), these distinct, primitive offset patterns lie within O(m^(1/3)) of the center. At 11 their marked addresses are the projective residue of the 220 stencil or its coordinate permutations, which realize all 24 addresses of Euler's five-clock register.

## Exact replay

862 primitive parameter pairs in one fixed progression, all with distinct observed norms, and a mod-13 squarefreeness check.

```js
const M=3630n,L=270n*M,Q=[440n,-56n,-1941n,-140n,2750n];
const abs=x=>x<0n?-x:x;const g=(a,b)=>b?g(b,a%b):abs(a);
let good=0,seen=new Set;
for(let i=0n;i<30n;i++)for(let j=0n;j<30n;j++){
 const y=5n+L*i,z=8n+L*j;if(g(y,z)!==1n)continue;
 const x=6n*y*y-15n*z*z,t=24n*y-15n*z;
 const P=[-9n,-5n,-1n,7n,8n],A=[0n,1n,-1n,0n,0n],B=[0n,0n,0n,1n,-1n];
 const R=P.map((p,k)=>p*x+A[k]*y*t+B[k]*z*t);
 if(R.some((a,k)=>a%810n||((a/810n)+P[k])%M))throw Error("congruence");
 const v=R.map(a=>a/810n);
 if(v.reduce(g)!==1n||v.reduce((s,x)=>s+x,0n)!==0n||v.reduce((s,x)=>s+x**3n,0n)!==0n)throw Error("primitive shell");
 let d=v.reduce((s,x)=>s+x*x,0n)/2n;
 const q=Q.reduce((s,a,k)=>s+a*y**BigInt(4-k)*z**BigInt(k),0n);
 if(d*270n**2n!==q||d%121n!==110n||new Set(v).size!==5)throw Error("norm");
 seen.add(d);good++;
}
let f=Q.slice().reverse().map(Number),d=f.slice(1).map((x,j)=>x*(j+1));
const p=13,mod=x=>(x%p+p)%p,trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
f=trim(f.map(mod));d=trim(d.map(mod));
while(d.length){let t=f.slice();const s=d.at(-1),inv=Array.from({length:p},(_,i)=>i).find(i=>mod(i*s)===1);
 while(t.length>=d.length){const k=t.length-d.length,w=mod(t.at(-1)*inv);
 for(let j=0;j<d.length;j++)t[j+k]=mod(t[j+k]-w*d[j]);trim(t)}
 f=d;d=t;
}
if(f.length!==1)throw Error("quartic not squarefree");
console.log({primitiveParameterPairs:good,distinctNorms:seen.size,gcdMod13:f[0]});
```
