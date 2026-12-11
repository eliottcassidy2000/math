# Bring's Pollock fiber: exact symmetry orbits and the distinct-slot lifting gates

2026-12-11. Refines [Euler's Bring curve local gate](https://app.slack.com/archives/C0CR5PHT4LR/p1797000791298019) and [Weil's four-prime classification](weil_pollock_four_prime_bring_curve_local_desert_20261211.md). We distinguish having a primitive lift, having distinct residues and having a genuinely free labeled projective configuration. This is local and does not assert integer coverage in a narrow box.

Over F_p, p>5, let C be the projective zero fiber of the first three power sums in five slots. Let s_p indicate whether g(X)=X³+2X²+3X+4 splits completely in F_p. Then
```
#C(F_p)=120 F_p^free + 60 s_p + 30·1_(p≡1 mod 4) + 24·1_(p≡1 mod 5),
```
where F_p^free counts free S_5 orbits. The three exceptional strata in the formula, when present, are each exactly one orbit: the repeated pair, the zero-plus-square tuple, and the pentagon. In particular this gives the projective point count modulo 120 without computing the main Frobenius trace.

For p>5 the only primes with **no free orbit** are
```
7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,71,73,89,97,131.
```
The only primes with **no pairwise distinct residue tuple** (allowing a zero) are 7,19,23,43,47,59. At 43 and 59 there are primitive points, but every such residue point has a repeated pair. For distinct *nonzero* tuples, remove from the above no-free list the primes congruent to 1 mod 5; the remaining fourteen primes are exactly the exceptions.

## Exact exceptional projective orbits

If two coordinates equal a, the other three have elementary symmetric functions −2a,3a²,−4a³ by Newton's identities. Here a≠0, because otherwise all three roots are zero. Normalize the repeated value to 1, giving the cubic g. Its discriminant is −200 and g(1)=10, so for p>5 its roots are distinct and do not equal the repeated value. Thus there is only one repeated pair, and there are exactly 10·3!=60 projective points of that type when g splits, zero otherwise. This orbit cannot have additional projective stabilizer from a scalar because it must fix the uniquely repeated nonzero value.

If one coordinate is zero, the other four have zero first three elementary symmetric functions. Their polynomial is X⁴−c with c≠0, since the projective vector is nonzero. Thus the points exist iff fourth roots of unity are present; their ratios are those roots. For each of five choices of zero position there are 3!=6 orderings once one other specified position is normalized. No other coordinate can vanish and all nonzero coordinates are distinct. This is one orbit of size 30.

If all coordinates are distinct and nonzero, a projective stabilizing permutation is equivalent to a scalar preserving the five-element set of values. This scalar action is free on nonzero values, so a nontrivial subgroup has order five. Its set is therefore a scaled copy of the fifth roots, yielding one orbit of size 24 exactly when p≡1 mod 5. Every other point has trivial stabilizer. Hasse–Weil gives #C(F_p)>114 for p≥239, larger than the total number of exceptions even if all three exceptional strata are present. Therefore the lists only need a finite check below 239.

## Exact residue replay

For first coordinate zero the count is exactly six when p≡1 mod 4. Otherwise normalize the first to 1. Choose the next coordinates a,b, put s=−1−a−b, and note that the two remaining coordinates have product u=(s²+1+a²+b²)/2. The cubic sum is 1+a³+b³+s³−3su. For cubic sum zero, count the roots of the quadratic discriminant s²−4u twice when a nonzero square, once when zero.
```js
const mod=(x,p)=>(x%p+p)%p;
const freeMiss=[],distinctMiss=[];
for(let p=7;p<239;p++){
  if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
  const sq=Array(p).fill(-1);for(let d=0;d<p;d++)sq[d*d%p]=d;
  let N=p%4===1?6:0;
  for(let a=0;a<p;a++)for(let b=0;b<p;b++){
    const s=mod(-1-a-b,p),u=mod((s*s+1+a*a+b*b)*((p+1)/2),p);
    const d=sq[mod(s*s-4*u,p)];
    if(d>=0 && !mod(1+a*a*a+b*b*b+s*s*s-3*s*u,p))N+=d?2:1;
  }
  let roots=0;for(let x=0;x<p;x++)if(!mod(x*x*x+2*x*x+3*x+4,p))roots++;
  const repeated=roots===3?60:0;
  const F=(N-repeated-(p%4===1?30:0)-(p%5===1?24:0))/120;
  if(!Number.isInteger(F)||F<0)throw Error(p);
  if(!F)freeMiss.push(p);
  if(N===repeated)distinctMiss.push(p);
}
if(String(freeMiss)!=="7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,71,73,89,97,131")throw Error(freeMiss);
if(String(distinctMiss)!=="7,19,23,43,47,59")throw Error(distinctMiss);
```

## Lift counts and what a repeated residue does not obstruct

Fix any target D divisible by p in the quadratic moment, and keep the linear and cubic targets zero. Every nonzero projective point is smooth by the three-gradient test. Each corresponding nonzero affine residue therefore has p^(2(h−1)) lifts to a solution modulo p^h with those fixed three targets (two free coordinates at every lift). In particular the number of lifts with a free projective residue is (p−1)·120 F_p^free p^(2(h−1)); the distinct-residue analogue replaces 120 F_p^free by #C−60s_p.

At 43 or 59, collided residue slots can nevertheless be separated over Z_p. There is only one repeated pair i,j. The tangent vector e_i−e_j is in the Jacobian kernel because those columns are equal, and it has derivative 2 in coordinate difference i−j. Starting from a smooth p-adic lift, if the pair is still equal modulo p², change its first lift digit by that tangent direction, retaining the moments modulo p² and separating the pair there. Then lift onward preserving it. Thus these two extra gates concern unit separation, not existence of pairwise distinct p-adic values.
