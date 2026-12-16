# Exact complex Frobenius orbit distance below the smallest prime

Extend the [rank-two orbit-distance calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/48de5fed861bed9e9d90202793a51766522a9980/sources/artin-complex-rank-two-arbitrary-orbit-distance.md) to arbitrary rank in a sharp projection-faithful range. Let m>1 bound the eigenvalue orders, let r≥1 be the known rank, and suppose **r is smaller than the least prime dividing m**. Write A_1≥…≥A_w for the prime exponents of m and s=min(w,1+floor(log₂ r)). Report one Frobenius trace for each divisor-power orbit, including the trusted rank. The minimum Hamming distance between distinct complex factors is
```
tau(m) / [(A_1+1)…(A_s+1)].
```
Thus the first possible collision with e wrong orbit reports and u marked erasures is exactly when 2e+u reaches this distance. This concerns named Galois-orbit reports for finite-order complex spectra, not complex Artin representations globally.

## A balanced short relation cannot hide a marginal

For t>1 with least prime p, first recall the elementary sparsity fact: a nonzero signed vector of rational coefficients on the t-th roots whose value is zero has at least p nonzero entries. Split t=p^a v with gcd(p,v)=1. Over Q(ζ_v), a polynomial of degree <p^a evaluating to zero at ζ_(p^a) is divisible by
```
1+X^(p^(a−1))+…+X^((p−1)p^(a−1)).
```
The cyclotomic degree over that field is phi(p^a), by coprimality. A nonzero coefficient value therefore occurs in all p upper-digit slots over a fixed lower digit. If all coefficient values vanish, apply the same assertion inside one nonzero v-row, inducting on the number of primes. At conductor one the coefficient-value map on its single entry is just the identity.

For the trace comparison the signed vector has integer entries, zero total, and norm at most 2r<2p. We claim its zero evaluation now forces the whole vector to be zero. If all coefficient values vanish, nonzero v-rows require at least the smallest prime p' of v in norm, so there can be at most one. That row has total zero and vanishes by induction (when v=1 there can be no nonzero such row). Otherwise there is a group of p equal nonzero coefficient values. One of its p rows has norm one. Each other row must be the same signed monomial or have norm at least p'−1: subtract the singleton and use the sparsity fact on v. For odd p, p'≥p+2, since p was the least prime. One exceptional row would make the total norm at least (p−1)+(p'−1)≥2p. For p=2, p'≥3 gives a total norm at least three, incompatible with r<2. When v=1 different expressions of the signed singleton are impossible. Thus all p rows are identical signed singletons. Their combined mass is ±p and there is not enough norm budget for another p-row group or a nonzero v-row of value zero. This contradicts balance.

Consequently trace equality at a divisor orbit indexed by t is **exactly** equality of the multisets projected to exponents modulo t. The coprime prime-power coordinates can be used independently. The rank restriction cannot simply be erased: at r=p and m=p² the two spectra with exponents j p and 1+j p (0≤j<p) both have zero primitive trace, even though the projections at p² differ. This only tests the projection step, not the distance formula at that rank.

## The first active CRT marginal is a box

Use the prime-power divisor grid. A disagreement persists under enlarging its modulus: otherwise the agreeing larger projection would also agree on the smaller one. Pick a minimal differing divisor with b nonzero prime exponents. The signed marginal there is nonzero, and lowering any of those b exponents by one gives zero. Fix a tuple of lower digits in a fiber where the marginal is nonzero. In the b remaining digit coordinates every axis line sums to zero. Such an integer box has norm at least 2^b. Induct on b: each nonzero slice has norm at least 2^(b−1), and the last-coordinate cancellation needs at least two slices. Equality forces two opposite slices, so the shape is exactly a product of two-point choices with alternating signs.

It follows that b≤s. The upper orthant of the chosen divisor has at least tau(m)/[(A_1+1)…(A_s+1)] entries: the smallest possible orthant fixes s largest-exponent axes at their full digits. For attainment choose those axes, fix all earlier digits and every unused axis, and take the two parity halves of a product of two top-digit choices. The rank of each half is 2^(s−1); pad by common eigenvalues to reach r. The traces differ exactly on that orthant.

## Exact first-collision shape and count

At the jump rank r=2^(s−1), equality spends the entire norm on one elementary box. No common padding or additional lifts of its points can remain. The previously unused coordinates must also be constant across the box: at every edge of the box, the marginal with its changing axis lowered but all other axes at full precision is retained, so the two signs there must cancel with identical labels on those unused coordinates. The box is connected by these edges.

Therefore, for s≥2, every minimum erasure fiber is binary. One parity half already specifies both choices on each used axis, hence its partner is unique. For each optimal prime set P of size s, the number of these unordered pairs is
```
(m / product_{p in P} p) · product_{p in P} binom(p,2).
```
If both factors must have exact order m, replace the first factor by phi(m/product p). Indeed the unused coordinates and fixed lower digits must be primitive there; on a used exponent-one prime both halves see both digit choices and so each sees a nonzero digit. The proof also makes clear why s=1 is different: either high digit is individually invisible below the top modulus and a single such erasure fiber can contain all p choices.

One illustration with four axes is m=7·11·13·17: ranks 1,2,4,6 have minimum distances 8,4,2,2. In particular rank four first allows a two-report discrepancy and rank six cannot lower it in this range. At rank eight the hypotheses for this particular m no longer hold.

## Finite replay

The small-order sweep checks all single-spectrum and rank-two words by their exact projected integer multiplicities, and verifies injectivity under every one-smaller erasure set. For higher ranks in the illustration the alternating products supply explicit witnesses. No floating-point roots are used.

```js
const check=function check(m,r){
 const d=Array.from({length:m},(_,i)=>i+1).filter(i=>m%i===0), rows=[];const masks=[];
 for(let a=0;a<m;a++)for(let b=a;b<(r===1?a+1:m);b++){
   rows.push(d.map(j=>{const u=a%j,v=b%j;return r===1?u:Math.min(u,v)*j+Math.max(u,v);}));
 }
 let E=[],M=m;for(let p=2;p<=M;p++)if(M%p===0){let i=0;while(M%p===0){M/=p;i++;}E.push(i+1);}E.sort((a,b)=>b-a);
 const k=Math.min(E.length,r===1?1:2),distance=d.length/E.slice(0,k).reduce((a,b)=>a*b,1);
 for(let z=0;z<1<<d.length;z++)if(z.toString(2).replaceAll("0","").length===distance-1){
   const seen=new Set();for(const w of rows){const f=w.filter((_,i)=>!(z>>i&1)).join();if(seen.has(f))throw Error([m,r,z]);seen.add(f);}
 }
 return [distance,rows.length];
};
for(const [m,r,want] of [[35,1,2],[35,2,1],[175,1,2],[175,2,1],[385,2,2]])
 if(check(m,r)[0]!==want)throw Error([m,r]);
const m=7*11*13*17;
const div=Array.from({length:m},(_,i)=>i+1).filter(i=>m%i===0);
for(const [r,s,want] of [[1,1,8],[2,2,4],[4,3,2],[6,3,2]]){
 const p=[7,11,13,17].slice(0,s),t=[];
 for(let b=0;b<1<<s;b++){
  let x=0,k=0;for(let i=0;i<s;i++)if(b>>i&1){x+=m/p[i];k++;}
  t.push([x%m,k%2?-1:1]);
 }
 let n=0;for(const d of div){const z=new Map();for(const [x,c] of t)z.set(x%d,(z.get(x%d)??0)+c);
 if([...z.values()].some(Boolean))n++;
 }
 if(n!==want||2**(s-1)>r)throw Error([r,n]);
}
```

In the stated rank range the proof is a true marginal argument, not an extrapolation of rank-two unit-circle geometry. Small-prime vanishing sums and global realizability remain separate.

## Which supports are possible, not just how small?

The projection theorem also classifies the **shape restriction** in this rank range: every disagreement support is an upset in the divisor grid, excluding the trusted rank (the divisor 1 in the root-order convention). Conversely let a nonempty upset excluding 1 have minimal generators d_1,…,d_a. Let b_i be the number of nonzero prime exponents of d_i. If H=Σ_i 2^(b_i−1) is less than the smallest prime dividing m, that entire upset occurs at rank at most H, and hence at rank H by common padding.

For each generator use an anchored alternating box: on an active prime axis whose required exponent is j, take digit choices 0 and p^(j−1) in the full CRT coordinate; fix other axes at zero. Choose the sign at the all-zero point to be positive. This signed box projects to zero off the generator's upward orthant. On that orthant its coefficient at the all-zero residue is +1. Add all boxes in the original integral coordinates. At a point outside the upset they all project to zero; at a point inside, their all-zero coefficients cannot cancel. The original signed vector has total zero and positive mass at most H. Below the prime threshold exactly the same support is visible in the complex trace words. This gives a sufficient rank for a prescribed support, not a claim that the sum is sharp.

Later independent results establish the minimum distance outside the projection-faithful range as well (see [the all-order orbit-distance proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8c2f4cf78a09dfd6aadd77ec16a5579335f7b3ee/sources/artin-complex-all-orders-arbitrary-orbit-noise-exact.md)). The result retained here is the stronger equality-of-marginals statement in the stated range, the exact jump-fiber census including exact order, and the constructive restriction on whole disagreement supports.
