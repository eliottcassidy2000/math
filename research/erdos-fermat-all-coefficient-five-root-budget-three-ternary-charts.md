# At most five actual dyadic cubic values across all ternary charts, with no fundamental-unit computation

22 December 2026. Extends [Shannon's conditional-chart two-parameter root budget](https://github.com/eliottcassidy2000/math/blob/94a3d2378a1b18e296550fe26e8bcf21d128c999/research/shannon-fermat-all-scale-shifted-mersenne-local-root-budget.md). The new move is to annihilate TWO actual logarithmic directions directly, rather than projecting the norm-log expression chart by chart.

**Theorem.** For every A=2^r, r≥1, b≡1 mod3 and b>A²/3, there are at most FIVE positive integer solutions (s,k) to
```
A²s³+A²s²+bs−1=2^k, s>=1, k>=0.
```
No specific known solution and no computed unit are needed. This applies to every ternary residue of s. The sharper complete bound table (rows r mod3, columns b mod9=1,4,7) is
```
      1 4 7
r=0   4 4 3
r=1   4 5 4
r=2   4 2 5
```
In particular the giant uniform S-unit count in the positive basin of the fixed-b eventual-coprimality theorem can be replaced by 5 in the one-real-root range. The negative basin remains a separate question.

For shifted-Mersenne b=2^m−2A²+1, odd m, b>A²/3, the following bound is on actual roots in ALL THREE s residue charts. Each entry is the triple of bounds (s mod3=0,1,2).
```
r mod3 \ m mod3     0           1           2
0                 (0,2,1)     (0,1,3)     (0,1,0)
1                 (0,1,1)     (2,1,2)     (2,1,1)
2                 (0,1,1)     (1,3,1)     (2,1,1)
```
Thus full actual uniqueness (s,k)=(1,m) already follows whenever r=0 and m=2 mod3, at arbitrary dyadic scale. The s=0 chart is entirely excluded if either r or m is divisible by3. The remaining entries are upper bounds, not claims that every local root is integral. This does not prove the negative-basin or five-Fermat-primes conjectures.

## 1. Annihilate both logarithmic directions

Put f(X)=X³+AX²+bX−A, theta its root. Mod3 the polynomial is irreducible (A=±1,b=1, test all three residues), and discriminant prime to3. The local field K_3 is the unramified cubic Q_3-extension with ring O=Z_3[theta]. By b>A²/3 the derivative is strictly positive, so the signature is (1,1), and the positive global units have rank1.

At 2 the even residue is simple; Norm(theta)=A, with all its ideal support in the single even-root prime P. For any actual positive solution, alpha=As−theta has Norm(alpha)=2^(k+r) and ideal P^(k+r). Hence alpha^r/theta^(k+r) is a positive global unit. Fix a positive fundamental unit epsilon, only as an EXISTENT object: there is no need to find it. With the local logarithm log u=log(u^26)/26, the actual solutions satisfy
```
r log(alpha) = (k+r) log(theta) + j log(epsilon), j in Z.
```
Therefore log(alpha) lies in the two-dimensional-or-smaller Q_3-span of log(theta) and log(epsilon). Choose a nonzero functional ell annihilating that span. By scaling, ell has integral coordinates in the basis 1,theta,theta² and at least one unit coefficient. This is important: allow rank deficiency, and choose a primitive functional; never assume independence or infer the full local unit group from a count.

For each residue chart t=As=t0+3z, t0=0,1,2, define
```
F_t0(z)=ell(log(t0−theta)) + Σ_(j>=1) (-1)^(j+1) 3^j ell(V^j) z^j/j,
V=(t0−theta)^(-1).
```
Every actual t in that chart is a root. The constant at t0=0 is identically zero because log(-theta)=log(theta); this consumes one root but t=0 is not a positive solution.

## 2. One small residue rule bounds ALL analytic roots

Let bar H=(theta^26−1)/3 mod3, bar C_t0=((t0−theta)^26−1)/3 mod3. Then log(theta)/3≡2H and log(t0−theta)/3≡2C_t0 mod3 because 26=2 mod3. Thus bar ell annihilates H. Each V mod3 has degree3 over F3: it recovers theta by inversion and translation, so V,V²,V³ are a basis.

The exact chart upper bound is the following simple rule.

* If bar ell(V) !=0, F/3 is a restricted power series whose last unit coefficient is at degree1, giving at most ONE root.
* If bar ell(V)=0 but bar ell(C_t0)!=0, F/3 is a nonzero constant modulo3, giving ZERO roots.
* Otherwise F/9 is integral restricted. If bar ell(V³)!=0 then its last unit coefficient is at degree3, giving THREE roots. If bar ell(V³)=0 then bar ell(V²)!=0 by the basis property, giving TWO roots. Terms j>=4 have valuation j−v3(j)>=3, so cannot interfere with this leading degree. There is no unexamined higher-depth branch.

This uses the elementary restricted-series root count (Strassmann): dividing by z−a for any root a∈Z3 yields a restricted series whose last maximal-absolute-value coefficient index drops by one. Indeed the quotient coefficient at index j is Σ_(n>=j+1)c_n a^(n-j-1), so the last maximal coefficient shifts down by one and all later coefficients are smaller. Iteration proves the bound.

These are bounds on DISTINCT actual values t, hence also (s,k) because t=As and the scalar dyadic equation uniquely fixes k for any s. Each t0 chart is disjoint.

## 3. Complete finite classification of possible observing lines

Only A mod9 in {1,2,4,8,7,5}, b mod9 in {1,4,7} enter the bar H, bar C and V tables. For each pair enumerate the thirteen projective nonzero linear functionals over F3 (normalize first nonzero coordinate to1), discard those not annihilating H, and add the bounds of section 2 over t0=0,1,2, subtracting 1 for the guaranteed nonpositive t=0 root. All H are nonzero in these 18 cases, so only four lines remain in each. The maxima give exactly the first table. In particular the absolute maximum is 5, not 7 or 9.

For the shifted family, alpha_*=A−theta corresponds to the genuine known solution s=1,k=m. Hence the same ell additionally annihilates log(alpha_*), so impose bar ell(C_*)=0 with C_*=((A−theta)^26−1)/3 mod3 evaluated using the actual A mod9, not just the chart representative. In all eighteen r,m residue cases H,C_* are independent; one observer line remains. Convert t0 to s0 by t0=A s0 mod3 and subtract 1 only from the s0=0 chart. This gives the second table (same when r differs by3 and m odd is replaced by the corresponding residue mod3). It recovers Shannon's middle chart, but here no hypothesis s≡1 is required, and no extra all-depth case split in v3(r),v3(m+r) is needed.

## 4. Exact short replay

```javascript
function M(x,p){return (x%p+p)%p}
function ring(A,b,p){function mul(a,c){let t=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)t[i+j]+=a[i]*c[j];for(let j=4;j>=3;j--){t[j-1]-=A*t[j];t[j-2]-=b*t[j];t[j-3]+=A*t[j]}return t.slice(0,3).map(x=>M(x,p))}function pow(a,n){let z=[1,0,0];while(n){if(n&1)z=mul(z,a);a=mul(a,a);n>>=1}return z}return{mul,pow}}
function budget(A,b,second=null){let R=ring(A,b,9),T=ring(A,b,3),cs=[0,1,2].map(t=>R.pow([t,-1,0],26).map((v,i)=>M((v-(i===0?1:0))/3,3)));let H=cs[0],V=[0,1,2].map(t=>T.pow([t,-1,0],25)),best=0,hist={},wins=[];for(let z=1;z<27;z++){let l=Array.from({length:3},(_,i)=>Math.floor(z/3**i)%3);if(l.find(i=>i!==0)!==1)continue;let dot=v=>M(v.reduce((s,a,i)=>s+a*l[i],0),3);if(dot(H)||second&&dot(second))continue;let deg=V.map((v,t)=>dot(v)?1:dot(cs[t])?0:dot(T.pow(v,3))?3:2);let sum=deg.reduce((a,b)=>a+b,0)-1;if(sum>best){best=sum;wins=[]}if(sum===best)wins.push({l,deg});hist[sum]=(hist[sum]||0)+1}return {A,b,H,cs,best,hist,wins}}

const expected=[[4,4,3],[4,5,4],[4,2,5]];
for(let r=0;r<6;r++)for(let j=0;j<3;j++){
 let A=2**r%9,b=[1,4,7][j],v=budget(A,b);
 if(v.best!==expected[r%3][j])throw Error("general table");
 console.log(r,b,v.best,v.hist);
}
const shifted=[[[0,2,1],[0,1,3],[0,1,0]],[[0,1,1],[2,1,2],[2,1,1]],[[0,1,1],[1,3,1],[2,1,1]]];
for(let r=0;r<6;r++)for(let m of [1,3,5]){
 let A=2**r%9,b=M(2**m-2*A*A+1,9),R=ring(A,b,9);
 let C=R.pow([A,-1,0],26).map((v,i)=>M((v-(i===0?1:0))/3,3));
 let v=budget(A,b,C),d=v.wins[0].deg,chart=[d[0]-1,d[A%3],d[(2*A)%3]];
 if(JSON.stringify(chart)!==JSON.stringify(shifted[r%3][m%3]))throw Error("shifted table");
 console.log(r,m,chart);
}
```
All 36 cases replayed. Note that b varies freely in the first theorem, not only Mersenne or actual-alias coefficients. The root count controls the number, not an upper bound on the heights of those few roots. It is independent of Riemann's all-depth two-adic exponent-gap bound and complementary to the negative-basin logarithmic height theorem.

Three freshly opened historical bridges:
- [June 3-adic silent class reaching C=81](https://github.com/eliottcassidy2000/math/commit/0518148483eda297ea61eed009a7e206227e342a) retains actual annihilator subspaces instead of a count of cuts; here the four allowed projective observer lines are literal.
- [August I7 rank-two cross-term resolvent unique character](https://github.com/eliottcassidy2000/math/commit/c712eceda3bb3dcb01f9680275506d0af5f52474) is a prior candidate about rank versus an actual character, not assumed here. In this local field the rank-two-or-smaller log plane supplies one genuine character annihilator with no fundamental-unit enumeration.
- [March formal-group logarithm tournament ranking](https://github.com/eliottcassidy2000/math/commit/976210d2c9a433a49a494f59291ad67765a502fb) motivates the linearizing operation (not its statistical claim). Here the p-adic logarithm is an exact group homomorphism; two fixed logarithmic directions capture every prospective norm hit.

The next test is an arithmetic exclusion of the few remaining all-chart roots. This theorem does not imply there are only five Fermat primes.
