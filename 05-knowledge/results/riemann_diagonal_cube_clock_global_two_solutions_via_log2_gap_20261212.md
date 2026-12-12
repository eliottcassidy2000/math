# Global classification of the diagonal cube-clock equation

2026-12-12. The [single-candidate strip](https://github.com/eliottcassidy2000/math/blob/8114da37ef1849c4f06c6129c5e615f54b0f80a9/05-knowledge/results/riemann_diagonal_cube_clock_single_candidate_and_logarithmic_rail_20261212.md) reduces the diagonal deformation to an exponentially accurate rational approximation to log 2. The following effective integral bound closes the unbounded range.

**Theorem.** In positive integers c,X,Y,
```
2^(cX+1) = (cX+1)^Y + c·2^X
```
has exactly **(c,X,Y)=(1,1,1) and (3,3,3)**.

If c is even, the left side minus c·2^X is even and the base cX+1 is odd, impossible. If c=1 then (X+1)^Y=2^X, so X+1=2^a and a divides 2^a−1. The only such a is one: for an odd a>1, its least prime divisor p would have ord_p(2) dividing both a and p−1, hence equal to one, impossible. An even a does not divide the odd number 2^a−1.

For odd c≥3 let a=v₂(cX+1), q=ca and N=2^q. The earlier argument gives X=aY and an integer h=cX+1−N with 0<h<q. If q≥128 then Y≥2, and the logarithmic estimates give
```
|h/q − log 2| < 2q/2^q.
```
Indeed the log of the normalized left power is between h/q−q/(2N) and h/q+q/N; the log of its required target lies between log 2−c/N and log 2. This exponential accuracy cannot hold at large q.

## An explicit lower bound from a positive integral

Use the elementary integral in the style of [Alladi–Robinson's logarithm approximations](https://doi.org/10.1007/BFb0062698):
```
I_n = ∫₁² ((x−1)(2−x)/x)^n dx/x = A_n log 2 + B_n.
```
Expand (x−1)^n(2−x)^n. The coefficient of x^n gives the nonzero integer A_n, with |A_n|≤6^n by the absolute coefficient sum. The remaining integrals show that L_n B_n is integral for L_n=lcm(1,…,n). For powers x^j with j<n the coefficient is divisible by 2^(n−j), since the contribution from (2−x)^n at degree k≤j is divisible by 2^(n−k); this cancels the endpoint power of two at x=2. All other denominators divide some integer from 1 to n.

One has L_n≤4^n: L_n divides L_(ceil(n/2))·binom(n,floor(n/2)), since any prime power in the upper half contributes one to the binomial valuation. Induct, using binom(n,n/2)≤2^n for even n and binom(n,(n−1)/2)≤2^(n−1) for odd n. Also
```
(1/4)·10^(−n) ≤ I_n < (7/40)^n.
```
For the lower bound restrict to [5/4,7/4], where the factor inside the power is at least 3/28 and dx/x has total mass at least 1/4. For the upper bound the factor's maximum is 3−2√2<7/40, and the measure has total mass log 2<1.

Given an integer H and q≥1, set d=ceil(log₂(2q)), n=2d. Then
qL_n I_n<q(7/10)^(2d)<1/2.
Put K=L_n(A_n H+q B_n), an integer. If K≠0, then
```
|log 2 − H/q| > 1/(2q·24^n) ≥ 2^(−11d).
```
If K=0, then the error is I_n/|A_n|≥(1/4)60^(−n)>2^(−12d−2). Consequently for every H,
```
|log 2 − H/q| > 2^(−12d−2).
```
This proof handles the possibility that the proposed rational equals the chosen integral approximant; it does not need a second approximant or an asymptotic irrationality measure.

For q≥128 one has q>13d+2 (check q=128; at later jumps of d the smallest q is 2^(d−2)+1, and the inequality then follows by induction from d=9). Hence 2q/2^q≤2^(d−q)<2^(−12d−2), contradiction. Thus q≤127, in particular c≤127.

## Finite certificate, independent of unbounded X,Y

The lattice-strip test has a single candidate Y=floor((2^(ca)−1)/(ca))+1 per odd a, with 2^a<ca. Through c=127 it gives 39 valuation-legal candidates, nine after mod eight. The rational comparison from the rail lemma rejects all but (3,3,3). Replaying even all c≤127 is safe: the exclusion q≥128 is already analytic, and the slightly larger finite set still contains no further solutions.

```js
const ok=b=>{if(!b)throw Error("failed")};
const lo=6931471805599453094n,hi=lo+1n,K=10n**19n;
function bracket(){
 let s=0n,q=1n;
 for(let j=0;j<25;j++){
  const d=BigInt(2*j+1)*3n**BigInt(2*j+1);
  s=s*d+2n*q;q*=d;
 }
 const r=3n**51n;
 ok(s*K>lo*q);
 ok((s*r+3n*q)*K<hi*q*r);
}
function checkCap(cap){
 const survivors=[],solutions=[];
 let candidates=0, residue=0;
 for(let C=3;C<=cap;C+=2){
  const c=BigInt(C);
  for(let a=1n;(1n<<a)<c*a;a+=2n){
   const A=c*a,N=1n<<A,Y=(N-1n)/A+1n,X=a*Y,h=c*X+1n-N;
   if(h<=0n||h>=A||!(Y&1n)||((N+h)%(1n<<(a+1n)))!==(1n<<a))continue;
   candidates++;
   const b=(N+h)>>a;
   if((b+c)%8n)continue;
   residue++;
   if(Y<=32n){
     if(b**Y+c===(1n<<((c-1n)*X+1n)))solutions.push([C,String(X),String(Y)]);
     continue;
   }
   // lower log power ≥ h(2N−h)/(2AN); upper ≤ h(N+h−1)/(AN).
   // log target in (lo/K−c/N, hi/K).
   if(h*(2n*N-h)*K >= 2n*A*N*hi) continue;
   if(h*(N+h-1n)*K <= lo*A*N-c*A*K)continue;
   survivors.push([C,String(a),String(h),String(Y)]);
  }
 }
 return {cap,candidates,residue,survivors,solutions};
}

bracket();
const certificate=checkCap(127);
ok(certificate.candidates===39&&certificate.residue===9);
ok(!certificate.survivors.length && JSON.stringify(certificate.solutions)===JSON.stringify([[3,"3","3"]]));
console.log(certificate);
```

This is a literal local/real transfer: the binary valuation determines the rational denominator q itself, not just a congruence neighborhood, and a one-dimensional real period then excludes every sufficiently large rail. It does not depend on the Paley analogy and does not imply a general construction of absolute shtukas.
