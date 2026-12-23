# Golden Cantor height phase of the fixed-partner Chan–Pak compiler

23 December 2026. Extends [the Fibonacci address and height-gap obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/bda054b500d00423f8fc021f9cb29fae992ed3dc/frontier/fixed-partner-chan-pak-height-gaps-and-gilbreath-correction.md) and complements [the infinite-partner density obstruction](https://github.com/eliottcassidy2000/math/commit/8cc262f748ec992d225633912e531bac80714193). It gives the phase-dependent *witness* law, an oscillating necessary height budget for modular coverage, and a leading profile for two compiler shores. Witnesses are not distinct counts.

## 1. Two independent marked golden ends

The compiler addresses are precisely the positive binary words p having no adjacent ones:
```
A(p,u)=(2p,u), B(p,u)=(4p+1,u−p);
h=1+2(p+u), l=1+2p; H_110=11+24p+10u.
```
With Q=-u, for digits b_j counted from the low end,
```
Q(p)=sum_(j:b_j=1) floor(p/2^(j+2)),
eta(p)=sum_(j>=0) b_j 2^(-j-1),
Q(p)=p eta(p)/2+O(m+1),  2^m<=p<2^(m+1).
```
The first identity follows by undoing every B suffix 01 and subtracting its earlier prefix. The leading digit contributes zero. The floor error is bounded by the number of digits.

There are exactly F_(m+1) addresses in this band. Let phi=(1+sqrt5)/2, alpha=log_2 phi. Define V on [0,2/3] by the separated two-map IFS: V=V'/2 with probability 1/phi, or V=1/2+V'/4 with probability 1/phi², where V' has the same law. This is the golden Cantor measure, not uniform measure on the ambient interval. Under uniform legal addresses in band m,
```
(p/2^m, eta(p)) -> (1+V_1/2,V_2),
```
where V_1,V_2 are independent copies.

Proof with error: the adjacency matrix T=[[1,1],[1,0]] has eigenvalues phi and -1/phi, Perron vector (phi,1). Conditional transitions at either end are T_ij v_j/(phi v_i), i.e. after 0 choose 0 with probability 1/phi or 1 with probability 1/phi², and after 1 choose 0. The leading bit is 1 followed by 0, hence contributes 1+V_1/2. The low free end's first state distribution is proportional to (phi,1), exactly the transition from an imaginary zero. Fix ell low bits and ell+1 upper bits including the leading bit. The number of intervening bridges is the appropriate entry of T^(m−2ell+1); its spectral decomposition shows that the ratio of the joint probability to its limiting two-end product is 1+O(phi^(-2(m−2ell))) uniformly in legal prefixes. Truncation changes the real registers by O(2^(-ell)).

Any interval of length eps has golden measure O(eps^alpha), since each physical legal ell-bit cylinder has probability O(phi^(-ell)) by telescoping the Perron transitions and each dyadic interval meets at most two cylinders up to zero-mass endpoints. In particular the measure is non-atomic with both extrema in the support.

## 2. Exact one-shore phase law

Let Z=(1+V_1/2)(24−5V_2), G(z)=Pr[Z<=z]. Its support extrema are 62/3 and 32. G is alpha-Hölder by conditioning on V_1; the absolute derivative in V_2 is at least 5. The normalized actual count (H_110−11)/2^m differs from the polynomial in the two real registers by O(m/2^m). Choose ell=floor(2m/5) in §1. The uniform CDF error is O(phi^(-2m/5)), so the number of named addresses in band m below 11+2^m z is
```
F_(m+1) G(z)+O(phi^(3m/5)).
```
By the sharp band envelope, every preceding band is below z=62/3 and no later band contributes below z=124/3. Thus for 62/3<=z<=124/3 the total witness count is
```
W(11+2^m z)=F_(m+2)−1+F_(m+1)G(z)+O(phi^(3m/5)).
```
Dividing by (2^m z)^alpha gives the exact continuous log-periodic profile
```
P(z)=(phi²+phi G(z))/(sqrt5 z^alpha).
```
Its endpoints match (2^alpha=phi), and it is genuinely nonconstant: on [32,124/3] the numerator is constant and the denominator strictly increases. This is a sharp witness-density law before any count deduplication.

## 3. Oscillating necessary modular height budget

Let T(R) be the least height with R named addresses, counting multiplicity. To hit all odd classes mod 2^k necessarily requires max count >=T(2^(k−1)), but this witness budget is not sufficient for residue coverage.

Put B=phi³/sqrt5; the cumulative count through band m is F_(m+3)−1 ~ B phi^m. When R approaches this normalized count from below, the quantile T(R)/2^m tends to 32, provided R is below the actual cumulative count; approaching from above gives 124/3. This follows from (i) the gap and (ii) positive limiting mass in every neighborhood of both support extrema. The rotation log_phi(2) is irrational: 2^q=phi^p for positive integers would contradict quadratic norms (the former has absolute norm 2^(2q), the latter is a unit). Thus for R=2^(k−1) choose subsequences approaching the phase threshold from either side with relative discrepancies larger than the exponentially small Binet error: choose successively smaller nonempty open phase intervals and return at arbitrarily large k. The resulting accumulation values of T(R)/R^(1/alpha) are
```
32/B^(1/alpha),   (124/3)/B^(1/alpha).
```
Their ratio is 31/24. Even the optimistic necessary address-budget coefficient oscillates by this factor. Actual modular representatives may require more height, especially if witnesses collide.

## 4. Both compiler shores: exact leading phase of witness mass

For two compiler addresses the count is H(p,q)=h_p h_q+l_p l_q−1. In dyadic bands m,n, the normalized height converges to
```
Y=(1+V_1/2)(1+V_3/2)[(2−V_2)(2−V_4)+4],
```
with four independent golden Cantor variables. Let F be its CDF. The support extrema are 52/9 and 128/9. Conditioning on one low register gives the same alpha-Hölder estimate (derivative magnitude at least 4/3). The polynomial marks have uniform error O((m+1)/2^m+(n+1)/2^n); the end coupling implies a band CDF error O(phi^(-2m/5)+phi^(-2n/5)). The widths may be unequal, and for bounded width this just says O(1).

For fixed total exponent s=m+n, sum the band masses F_(m+1)F_(n+1)F(X/2^s). The marginal errors and the Binet errors sum geometrically, hence the exact ordered witness contribution at s is
```
(s+1)phi^(s+2)/5 * F(X/2^s) + O(phi^s).
```
The bound H>=(52/9)pq gives a uniform cutoff s<=log2 X. Sum at X=2^M t, 1<=t<2. Replacing s+1 by M costs O(phi^M) because sum_(j<=0)|j|phi^j converges; extending the lower tail of the series does likewise. The exact leading ordered witness law is
```
W_2(X)=X^alpha log_2 X * P_2(t)+O(X^alpha),
P_2(t)=phi²/(5 t^alpha) * sum_(j in Z) phi^j F(t 2^(-j)).
```
The series is uniformly convergent (only finitely many positive j can contribute, and a geometric lower tail). P_2 is continuous, positive, bounded, and periodic in log2 X; no claim of its nonconstancy is necessary. Excluding the algebraic p=1 seed changes only O(X^alpha), and the diagonal p=q is O(X^(alpha/2)); unordered pairs divide the leading coefficient by two. This precisely quantifies the density-zero statement for both guarded shores, compared with the known unrestricted X log X witness law. Neither gives the distinct integer image.

## 5. Replay and historical splices

At m=8,12,16,20,24, the exact band address counts were 34,233,1597,10946,75025, and exact normalized min/max approach 62/3 and 32. Numerical comparisons to independent truncated Markov ends at ell=floor(2m/5) gave CDF errors .12229,.05195,.01078,.00295,.00141. To reproduce:
```js
let phi=(1+Math.sqrt(5))/2;
function pref(L){let v=[{x:0,b:0,w:1}];for(let j=1;j<=L;j++){let w=[];for(let s of v){w.push({x:s.x,b:0,w:s.w*(s.b?1:1/phi)});if(!s.b)w.push({x:s.x+2**(-j),b:1,w:s.w/(phi*phi)})}v=w}return v}
function band(m){let out=[];function go(p,u,k){if(k===m){out.push((24*p+10*u)/2**m);return}go(2*p,u,k+1);if(k+2<=m)go(4*p+1,u-p,k+2)}go(1,0,0);return out.sort((x,y)=>x-y)}
for(let m of [8,12,16,20,24]){
 let x=band(m),v=pref(Math.floor(2*m/5)),y=[];
 for(let a of v)for(let b of v)y.push([(1+a.x/2)*(24-5*b.x),a.w*b.w]);
 y.sort((a,b)=>a[0]-b[0]);let i=0,j=0,f=0,g=0,e=0;
 while(i<x.length||j<y.length){let z=Math.min(x[i]??Infinity,y[j]?.[0]??Infinity);
  while(x[i]===z){i++;f=i/x.length}
  while(y[j]?.[0]===z){g+=y[j][1];j++}e=Math.max(e,Math.abs(f-g))}
 console.log(m,x.length,e,x[0],x.at(-1));
}
```
This numerical comparison supplements the exact combinatorial proof, not substitutes for it.

[Curried reversible Fibonacci short cycles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-reversible-hole-clocks-and-fibonacci-short-cycles.md) distinguishes actual addresses from modular periods; [fixed Berggren twist height sparsity](https://github.com/eliottcassidy2000/math/blob/a377b2d454360da168bc397b128f21812c4750fc/research/berggren-minus-three-orientation-rank-one-and-tree-sparsity.md) separates abundant finite local lifts from global height; [conditioned-discrepancy exact-size witness mass](https://github.com/eliottcassidy2000/math/blob/09849bee0ef55c1b0854ba0ed46bc0ad3d99041f/research/erdos600_discrepancy_blowup_many_clone_sets.md) retains the counting law instead of confusing witnesses with different outputs. The present theorem isolates the precise grammar-induced height bottleneck, not a proof of unrestricted Chan–Pak or Erdős #600.
