# The signed quotient carry excludes saturated Fermat factor budgets

22 December 2026. Extend [Weil's reciprocal-degree bound](https://github.com/eliottcassidy2000/math/blob/cbcc2d5e3b63e9c88b1d211723ed661cf92ae9ea/research/weil-fermat-all-degree-reciprocal-factor-budget-and-primitive-rotation-gates.md) and [Erdős's prime-power carry](https://github.com/eliottcassidy2000/math/blob/07496ea2b290bcd54b5732a55ebbfd63af9d1522/research/erdos-fermat-prime-power-reciprocal-carry-weighted-multiplicity-budget.md). The new argument uses the sign of an exact formal quotient at the real positive representative, rather than just the magnitude of a reciprocal numerator. The five-Fermat-prime conjecture is still open.

Let T=2^(n-1), q_i distinct primes dividing F_n and a fixed D(T)=sum a_j T^j of degree d>=2 and positive leading coefficient. Assume D has no reciprocal root -1/u for positive u divisible by 8. Take a0>0 (the usual norm-polynomial case), and write q_i=1+u_i T, u_i positive multiples of eight. Let e_i>=1 be chosen multiplicities with P=product q_i^e_i dividing D(T). They need not be multiplicities in F_n itself.

The earlier exact inequalities imply, for large T and fixed pattern e_i,
```
q_i > C_i^(-1/r_i) T^(1+1/r_i),  r_i=d-e_i>=1,
W = sum_i e_i(1+1/r_i) <= d,
delta = d-W >=0.
```
Here C_i is the explicit partial binomial coefficient bound in Erdős's note. As a consequence, the positive integer cofactor E(T)=D(T)/P is O(T^delta), and separately
```
u_i < q_i/T = O(T^(delta/e_i+1/r_i)).
```
The latter follows by dividing the ordinary upper bound |D(T)|<=A T^d by all the other prime-power lower bounds. Also U=max_i u_i tends to infinity along any infinite such lane, by Weil's reciprocal lower bound. All constants depend only on D and the selected exponent pattern.

## Exact all-jet budget

Choose the **smallest positive odd integer j with j+1>delta**, i.e. j=2 floor(delta/2)+1. Then every possible pattern at sufficiently large T must satisfy
```
there exists i with  delta >= e_i*(1/j - 1/r_i).
```
This is an additional necessary test, not a claim that every passing pattern occurs. It also applies to any sub-divisor of the same D(T), so all subpatterns can be filtered.

**Proof.** Suppose all these inequalities fail. Then U^j=o(T). Work in the formal variable X, with the actual integers u_i held fixed during the calculation. Expand
```
D(X) / product_i (1+u_i X)^e_i = sum_{l>=0} b_l X^l.
b_l = sum_{v=0}^l a_v (-1)^(l-v) h_(l-v)(u_i with e_i copies),
```
where h_m is the complete homogeneous symmetric polynomial, and h_0=1. This is an integer power series; evaluating its truncation B_j(T)=sum_{l<=j} b_l T^l gives
```
E(T) ≡ B_j(T) mod T^(j+1)
```
because multiplication by P gives D(T) modulo T^(j+1), and P≡1 mod T is invertible there. This is a congruence for the true cofactor E, not a false assertion that the rational reciprocal expression itself is polynomial.

For fixed j and U=max u_i, h_j>=U^j and h_m=O(U^m). Since a0>0 and U→infinity, b_j has sign (-1)^j, eventually. All earlier b_l are O(U^l). Consequently B_j(T) is NEGATIVE for odd j (its top term dominates), yet |B_j(T)|=O(U^j T^j)=o(T^(j+1)). On the other hand E(T)>0 and E(T)=O(T^delta)=o(T^(j+1)). Their difference is a strictly positive integer strictly smaller than T^(j+1), contradicting the congruence. QED.

For clarity the bound is effective for each pattern: choose explicit C_i from Erdős's exact inequalities; the u_i bounds have a fixed margin whenever the displayed test fails. The sign and size dominance follow, for example, by bounding each h_m by binom(N+m-1,m) U^m, bounding lower coefficients by A times that sum, and applying the strict power inequalities above. There are only finitely many exponent partitions for fixed d. The resulting threshold is not optimized.

## Consequences

1. For **d>=3 the formerly saturated d-1 prime-factor branch is impossible**, not merely squarefree. Erdős's budget would require all exponents one and delta=0. But j=1 and r_i=d-1>=2, so the new test excludes it. Thus the asymptotic integer multiplicity budget is Omega(P)<=d-2 for all such d. Cubics have at most one Fermat prime factor; quartics at most two. For d=2 the r=1 boundary remains.
2. At j=1, if the old slack delta<2, then either there is an index with delta>=e_i(1-1/r_i), or the pattern fails. For example two squared primes in a sextic (e=2,2) have delta=1, and both require slack at least 3/2; so that pattern also fails.
3. For a single repeated prime of exponent e, write r=d-e. The new condition is exactly e<=jr, where delta=r-e/r and j is the smallest odd integer with j+1>delta. Since j<=delta+1, this implies 2e<=r^2+r, or r^2+3r>=2d. Thus
```
e <= d-ceil((sqrt(8d+9)-3)/2).
```
The exact parity-jet inequality can be stronger still. This improves the earlier d-sqrt(d)+O(1) bound to d-sqrt(2d)+O(1). Example degrees 5,6,7,8,9,10 have largest *not yet excluded* exponents 2,3,3,4,5,6 respectively, rather than 3,4,4,5,6,7. These are upper bounds, not existence.
4. For a0<0 one can instead use negative-sign jets of even degree, starting with the constant coefficient; for a0=0 first remove its monomial factor T^v, coprime to every q_i. No blanket extension to reciprocal-root factors is made.

## Exact pattern counts

The following finite enumeration uses common integer denominators; no floating comparison of a boundary rational is used. Old=Erdős weighted budget, first=only the first-cofactor obstruction when delta<1, all=all applicable odd jets. Subpattern closure is identical through d=23, and begins refining the counts further at d=24 (3489 vs 3490).

| d | old | first | all | maximum exponent left by all |
|---:|---:|---:|---:|---:|
|2|1|1|1|1|
|3|2|1|1|1|
|4|4|3|3|2|
|5|7|5|5|2|
|6|12|10|9|3|
|7|18|15|14|3|
|8|29|24|22|4|
|9|43|36|35|5|
|10|65|53|51|6|
|11|95|77|74|7|
|12|135|111|107|8|
|16|499|403|387|11|
|20|1574|1268|1223|15|
|24|4464|3613|3490|18|

```js
function counts(d){
 let L=1n;function gcd(a,b){return b?gcd(b,a%b):a}
 for(let r=1;r<d;r++)L=L*BigInt(r)/gcd(L,BigInt(r));
 let old=0,first=0,all=0,max=0,memo=new Map;
 function pass(p,hereditary=false){if(!p.length)return true;let key=p.join(",");
  if(hereditary&&memo.has(key))return memo.get(key);
  let delta=BigInt(d)*L-p.reduce((s,e)=>s+BigInt(e)*L+BigInt(e)*L/BigInt(d-e),0n);
  if(delta<0n)return false;
  let j=2n*(delta/(2n*L))+1n;
  let q=p.some(e=>delta*j*BigInt(d-e)>=BigInt(e)*L*(BigInt(d-e)-j));
  if(q&&hereditary)for(let i=0;i<p.length;i++)if(!i||p[i]!==p[i-1]){
   let q0=p.slice();q0[i]--;if(!pass(q0.filter(x=>x).sort((a,b)=>a-b),true)){q=false;break}
  }
  if(hereditary)memo.set(key,q);return q;
 }
 let hc=0;
 function go(p,min,sum,wt){if(p.length&&wt<=BigInt(d)*L){
  old++;let delta=BigInt(d)*L-wt;
  if(delta>=L||p.some(e=>delta*BigInt(d-e)>=BigInt(e)*L*BigInt(d-e-1)))first++;
  if(pass(p)){all++;max=Math.max(max,...p)}if(pass(p,true))hc++;
 }
 for(let e=min;sum+e<=d-1;e++)go([...p,e],e,sum+e,wt+BigInt(e)*L+BigInt(e)*L/BigInt(d-e))}
 go([],1,0,0n);return {d,old,first,all,hc,max};
}
console.log(Array.from({length:29},(_,i)=>counts(i+2)));
```

## Three revived archive mechanisms

* [Pascal central sub-square-root carry quantization](https://github.com/eliottcassidy2000/math/commit/86ddebf6a5e385af86fd842c717fdae30ae457e8) forces a bounded integral coefficient at a real limiting profile. Here a residue representative cannot lie in both the small negative and small positive intervals.
* [March simplex-to-cuboid alternating inversion](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf) uses literal signed binomial inversion to recover a marked carrier; complete homogeneous coefficients of the formal reciprocal factor similarly have a forced alternating sign.
* [Inverse fold active alternating-drift coordinate](https://github.com/eliottcassidy2000/math/commit/2ba221e088e9f370baa6c6bc978572b97c5da130) keeps the observed directional coordinate rather than just a total inventory. Here the odd-jet sign, not the undirected absolute size, excludes the saturated cofactor.

Need a separate argument to show a suitable fixed polynomial must share factors with every large Fermat number. None of these bounds by themselves prove that; they rule out previously permitted fixed-degree factor patterns.
