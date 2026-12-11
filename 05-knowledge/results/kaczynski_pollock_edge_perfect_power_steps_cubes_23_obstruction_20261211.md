# Perfect-power Pollock steps: cubes and 23rd powers are absent, every other fixed exponent has a law

2026-12-11. Restrict the full marked Pollock edge to a common step G=n^k, for a fixed integer k≥1. The answer is not obtained by merely thinning the composite-step law: both the allowed exponents and the radial density change.

Use H,R=εH,P_*,J,γ and 1/2<s<2/3 from Cauchy's prime-step law and Hadamard's all-integer extension. In the limit ε→0 and R→∞, the edge contains **no** perfect kth powers when 3|k or 23|k, for all sufficiently large scales (so both-gap ratio classification applies). For all other fixed k, put a=1/k and let

    K_k = Res_(z=1) Σ_(n≥1) ρ(n^k) n^(−z),
    B_M(k) = Σ_(c mod M)^* A_M(c^k).

Here ρ is the cubic congruence root count with nonunits excluded as in Hadamard's theorem, and A_M(c) is Cauchy's number of local two-coordinate cosets in the row M. Then the number of distinct targets in this sector is asymptotic to

    (H/√ε) R^(a−1)
      · [2 P_*^(3/2)/√J] [K_k/(k L² φ(L))] ∏_(M|row) B_M(k)
      · [∫₁^γ r^(a−1) dr] [∫_s^(2/3) u^(a−3)√(1−3u/2) du].

Here “M|row” means M ranges over the seven CRT rows 64,3,49,121,19,23,47. The radial and normalized step variables are still asymptotically independent, but their densities are proportional to r^(a−1) and u^(a−3)√(1−3u/2). If n is required to be prime, those steps constitute asymptotic fraction k/(K_k log R) of this perfect-power sector. In particular square steps exist with a positive count of relative scale R^(−1/2), while cube steps are truly ruled out by a bank congruence.

## Exact local classification

By the unit-step result every edge G is already coprime to 5L. The only surviving gap ratio is (2,1). Apply the Cauchy row test to the kth powers of unit scalars, with multiplicity as c runs through the complete local unit group. The exact result is

    M     B_M(k)
    64    2048 always
     3    6 always
    49    42 if 3|k, 28 otherwise
   121    110 if 5|k, 132 otherwise
    19    0 if 3|k, 10 otherwise
    23    22 if 11|k, 16 otherwise
    47    0 if 23|k, 38 otherwise.

For example the allowed scalars modulo 19 are {2,3,4,9,10,15,16,17}; none is a cube. At 47 the 23rd powers are ±1, neither allowed. Each odd local unit group is cyclic, so its kth-power pushforward depends only on gcd(k,φ(M)); at 64 all unit rows have 64 contributions, so its pushforward never matters. Here is an exact replay for the table, using the original carry formula:

```javascript
const Ms=[64,3,49,121,19,23,47];
const gcd=(a,b)=>b?gcd(b,a%b):a,mod=(x,p)=>(x%p+p)%p;
const power=(u,k,p)=>{let x=1;while(k){if(k%2)x=x*u%p;u=u*u%p;k=Math.floor(k/2)}return x};
function test(p,l,x,z){
 const b=x+2*l,d=z-l,e=-1-x-b-z-d;
 const v=mod(-(x**3)-b**3-z**3-d**3-e**3-1,3*p);
 const m=30*v*v-3*v*(9*(x+b)+4*(z+d+e))-3*(-3*(x*x+b*b)+2*(z*z+d*d+e*e))+1;
 const D=(x-3*v)**2+(b-3*v)**2+(z+2*v)**2+(d+2*v)**2+(e+2*v)**2-m-v/3;
 return mod(m-(p===64||p===3?19:89),p===64?8:p)===0 && mod(D-220,p)===0;
}
for(const p of Ms){
 const U=Array.from({length:p},(_,i)=>i).filter(x=>gcd(x,p)===1);
 const v=Array(p).fill(0);
 for(const l of U)for(let x=0;x<p;x++)for(let z=0;z<p;z++)if(test(p,l,x,z))v[l]++;
 for(let k=1;k<=U.length;k++)if(U.length%k===0){
  const got=U.reduce((s,l)=>s+v[power(l,k,p)],0);
  const e=p===64?2048:p===3?6:p===49?(k%3?28:42):p===121?(k%5?132:110):
     p===19?(k%3?10:0):p===23?(k%11?16:22):(k%23?38:0);
  if(got!==e)throw Error([p,k,got,e]);
 }
 if(p===64&&U.some(l=>v[l]!==64))throw Error("dyadic dependence");
}
```

## Integer power thinning, not prime thinning

The multiplicative function n↦ρ(n^k) has the same first-prime coefficients as ρ(n) away from the finitely many bad primes: simple roots lift uniquely. At bad primes all positive-power counts remain bounded. The same cubic root-field ideal series and absolutely convergent Euler correction therefore give the mean K_k/φ(L) in every unit class of n, with K_k>0. This repeats Hadamard's class argument for the base n, not for its power. If n is prime use fixed-class Chebotarev and its mean first coefficient, giving the same counts with K_k replaced by 1/log(R^a) in the weighted integral. For fixed k these mean estimates are uniform on compact relative intervals of size R^a after partial summation.

In the prior coarea use x=d/R=(n/R^a)^k. The integer-base density contributes R^a x^(a−1) dx/k instead of R dx. Summing each base residue class weights its kth-power image by A_M(c^k) per CRT row. All other factors are unchanged: each lattice coset gives the old cell factor proportional to √ε H²/d², with uniform o(1) geometric error. On substituting q=P_* r and x=ru in that coarea, the square roots multiply to r, and the x^(a−3) factor including dx contributes r^(a−2); hence the radial factor is r^(a−1), separated from the stated u factor. This proves the formula and the marked independence in the nonempty cases.

Neither the forbidden exponents nor the count assert anything about the smaller-step sector or an unrestricted Pollock representation.
