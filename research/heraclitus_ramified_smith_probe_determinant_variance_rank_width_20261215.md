# Determinant and variance change the ramified Smith-probe threshold

[Fermat's raw ramified threshold](https://github.com/eliottcassidy2000/math/blob/bcc5f6fd52aecd6d82fbe7c7b15cefefefa80438/research/marked-smith-ramified-probe-sharp-rank-and-width.md) gives minimum collision rank A+1 and width s+1 at z=p^(r/s), where A=p^r, r/s is reduced, and p is prime. Supplying the first two moments gives a different answer: with the determinant exponent known the unrestricted cutoff becomes 2A+1, and with variance also known it becomes
```
    3A       if 3 divides s,
    3A+1     otherwise.
```
In the 3|s case the rank-3A collision is unique up to common shift and swapping the two lists, and its width is exactly 7s/3. These are thresholds for spectra at a queried phase, not a source bound on the rank or width of Project 11. Rank throughout counts positive coefficient mass after subtracting the common exponent multiplicities; one may pad a collision to larger ordinary rank.

## Common carry lemma

A nonzero collision difference P, translated into Z[x], factors by x^s−A (irreducible by the denominator of v_p(z)). Write P=(x^s−A)Q. Because A≠1, supplying moments 0 through m−1 says exactly that (x−1)^m divides Q. Its positive and negative exponent multisets have common cardinality T, with matching moments. Newton's identities give T≥m.

Separate Q into residue classes modulo s; within each class split it into contiguous nonzero runs of constant sign. Let R be the total number of runs. On a sign-removed run u₁,…,u_ℓ, the contribution to P has coefficients −A u₁, u₁−A u₂,…,u_(ℓ−1)−A u_ℓ,u_ℓ. Overlapping ends from adjacent opposite-sign runs have the same sign in P, so no further cancellation is possible there. Thus
```
    rank(P) = (A−1)T
            + Σ_runs (u_last + Σ_(j≥2) max(0,u_(j−1)−A u_j)).
```
In particular the contribution after (A−1)T is at least R≥2. Unlike [the unramified sign-run bound](https://github.com/eliottcassidy2000/math/blob/5f0957d0147cfb14c067ff5299c84d469cc8ac16/research/heraclitus_marked_smith_rational_probe_known_moments_sharp_rank_20261215.md), the runs are counted along stride s, not in the globally sorted exponent order: that is why the divisibility of s can matter.

## Determinant: exact frontier over every width cap

Here m=2. For T≥3, rank is at least 3A−1≥2A+1. For T=2, three runs suffice for the desired lower bound. With two runs, rank below 2A+1 would force both ends to have magnitude 1, so both signs are two-point, unit-weight stride-s runs. Equal first moment then makes their starting positions equal, impossible for disjoint signs.

When s≥2 the complete width-cap frontier is:
- W<s+2: no collision at any rank, by divisibility.
- s+2≤W<2s: exactly 2(A+1). Since deg Q<s, there is no overlap between Q and x^sQ. The rank is (A+1)T and Q=(x−1)² attains the minimum.
- W≥2s: exactly 2A+1, attained by Q=1+x^s−x−x^(s−1). For s>2 its two negative sites are separate stride runs; for s=2 they coincide as a weight 2, with the same rank.

For s=1 there is no collision below W=3, W=3 costs 2A+2 by the primitive product, and W≥4 costs 2A+1 by the rational result (or Q=(1−x)(1−x²)). The middle width interval in the s≥2 statement is empty when s=2.

## Variance: a three-way denominator effect

Let m=3. We show there are no ranks ≤3A unless both signs are the opposite weighted stride-s pairs described below.

- **T≥5** gives rank ≥5(A−1)+2≥3A+1. **T=4** can reach ≤3A only if A=2, with exactly two runs, their ends 1 and no downward-charge term. Up to translation the only allowed weight words of mass four are (1,1,1,1), (2,1,1), (1,2,1). Their centered sums of squares, divided by s², are respectively 5, 11/4, 2. Equality therefore forces the same shape, and equality of the first moment forces the same position, impossible.
- **T=3, R≥4** costs at least 3A+1. With **three runs**, rank ≤3A forces ends 1 and zero downward charge. The two-run sign is a pair of unit weights at distance s and a separate singleton; the one-run sign is either (1,1,1) or (2,1). In units of s, center both multisets at 0. The center w of the pair puts the singleton at −2w and the centered squared sum at 6w²+1/2. Matching the one-run squared sum 2 gives w=±1/2, which supplies exactly the same three locations as the one-run list. Matching 2/3 gives w=±1/6, which makes the singleton coincide with a member of the pair. Thus neither is genuinely a three-run collision.
- **T=3, R=2.** The only possible weight words are (3), (1,1,1), (2,1), (1,2), with normalized centered squared sums 0, 2, 2/3, 2/3. Once the first moment is fixed, only the two reversed weighted pairs can differ. With the (2,1) pair at exponents (0,s), the (1,2) pair must sit at (−s/3,2s/3). Hence the exponents are integral iff 3|s, and the two run ends cost 1+2=3, so the rank is 3A. These two disjoint supports give quotient span 4s/3 and difference span 7s/3, with no cancellation at the extreme positions.

When s is not divisible by three, take the old three-point moment stencil on one residue class: Q=1+x^(4s)+x^(5s)−x^s−x^(2s)−x^(6s). It has four unit runs and gives rank 3A+1. For example, at z=2^(1/3), known rank, determinant and variance still allow a rank-six collision of width seven. One can take Q=−1+2x−2x³+x⁴. After a common shift all spectra can be made nonnegative. By [Gauss's fixed-phase realization](https://github.com/eliottcassidy2000/math/blob/28d3cd796e5aa2ecb6a99b8ead6c998bf0359a8b/research/marked-smith-arbitrary-exponent-lists-common-number-field.md), matching sums also allow one-phase realizations in two orders of one number field with a common primitive mark. That does not make the higher-power clocks match.

## Exact replay of the witnesses

```js
function check(A,s,plus,minus,h,r,W=null){
 const shift=-Math.min(...plus,...minus), n=Math.max(...plus,...minus)+shift;
 const q=Array(n+1).fill(0n);
 for(const i of plus)q[i+shift]++;
 for(const i of minus)q[i+shift]--;
 const p=Array.from({length:n+s+1},(_,i)=>(q[i-s]??0n)-BigInt(A)*(q[i]??0n));
 const mass=p.reduce((t,v)=>t+(v>0n?v:0n),0n);
 if(mass!==BigInt(r))throw Error("rank");
 if(W!==null && p.findLastIndex(x=>x!==0n)-p.findIndex(x=>x!==0n)!==W)throw Error("width");
 for(let j=0;j<h;j++)if(p.reduce((t,v,i)=>t+v*BigInt(i)**BigInt(j),0n)!==0n)throw Error("moment");
}
let tests=0;
for(let A=2;A<=12;A++)for(let s=1;s<=12;s++){
 if(s>=2)check(A,s,[0,s],[1,s-1],2,2*A+1,2*s);
 else check(A,s,[0,3],[1,2],2,2*A+1,4);
 if(s%3===0)check(A,s,[0,0,s],[-s/3,2*s/3,2*s/3],3,3*A,7*s/3);
 else check(A,s,[0,4*s,5*s],[s,2*s,6*s],3,3*A+1,7*s);
 tests+=2;
}
console.log(tests);
```
