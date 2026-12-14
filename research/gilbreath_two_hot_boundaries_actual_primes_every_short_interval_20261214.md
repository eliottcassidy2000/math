# Two tall Gilbreath fronts beside a bounded cluster of actual primes

This is an unconditional result on the actual consecutive primes, not a randomized or four-color palette model. It rules out a uniform cap on an entire fixed row, even if the cap is checked only in short physical intervals. It does not contradict or prove the anchored Proth–Gilbreath conjecture.

**Theorem.** Fix r≥1, a residue a coprime to B≥1, 0<δ<5/12, and η>0. There are constants H,k,c>0 such that for every sufficiently large X, in every interval [X,X+Y] with X^(7/12+δ)≤Y≤X there are ≫Y/(log X)^(k+η) distinct blocks of at least r+1 consecutive primes, all congruent to a mod B, contained in an interval of length H. Each block is flanked on both sides by a consecutive-prime gap of length at least T=floor(c log log X). Both flanking gaps belong to the actual prime-gap tape. For every depth t≤r, each flank produces a cell whose height is at least T−tH and whose value is congruent to the corresponding raw flank gap modulo B. The two front positions are distinct for t≤r. Locations are in physical prime coordinates near X, not the left edge of the infinite array. The neighbor beyond a flank need not lie in [X,X+Y].

## Force both shoulders at polylogarithmic modulus cost

Take k from [Maynard, *Dense clusters of primes in subsets*, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3) with at least r+1 prime values and the short-interval margin ε₀=min(δ/4,1/100). Choose k distinct positive primes h₁,…,hₖ, all >k, all ≡a mod B, none dividing B, and all at most H. These are fixed for the entire argument. For B=1 the congruence is vacuous. Existence uses Dirichlet's theorem; no prime tuple is being asserted.

Consider translation offsets j in [−T,H+T]. Set the translation n to be 0 modulo B and modulo all primes ≤H+T except the hᵢ. For large X all prime divisors of B are covered consistently, including their powers from the B constraint. If a nonzero j in the window has any prime divisor outside the finite set {hᵢ}, then n+j is composite: that divisor is at most H+T. The offset j=0 is composite too, via any of the retained small primes. The only remaining offsets are signed {hᵢ}-smooth integers, including ±1. There are O_H((log T)^k) of them, as seen by counting the exponents of the fixed hᵢ. Leave the k offsets hᵢ alone. Assign a distinct prime ℓ_j in [2(H+T),4(H+T)] to each remaining offset and impose n≡−j mod ℓ_j. The prime number theorem guarantees enough such primes, and none divides a nonzero difference hᵢ−j. Hence every non-designated offset in that window is forced composite, without killing any designated offset.

The modulus W has log W=O(T): the small prime product costs O(T) by Chebyshev's bound, and the extra covering costs O_H((log T)^(k+1))=o(T). This is the saving over giving *every* offset a fresh prime. Choose c sufficiently small that W≤(log X)^η and W also meets the coefficient bound below. Let a₀∈[0,W) be the CRT residue. The forms Wm+a₀+hᵢ are admissible. If a prime divides W, none of the constant terms vanishes modulo it. If it does not divide W, then it is >k for large X: only the hᵢ were omitted among small primes. At most k values of m are forbidden modulo this prime.

Use m in a subinterval of length ≍Y/W mapping translations into [X,X+Y/2]. Its starting point is ≍X/W, and its length is at least the starting point to the power 7/12+ε₀ for large X. The common coefficient W is at most the relevant logarithm to the power 1/ε₀ after reducing c if needed; intercepts are O(W+H). Thus Maynard gives ≫Y/(W(log X)^k) translates with at least r+1 of the designated primes, uniformly in the allowed interval. All primes within each window lie at the designated offsets, so the successful block is consecutive and flanked by the required gaps. Distinct translates give distinct blocks because W>H for large X. This is the actual-prime arithmetic input. Compare [Banks–Freiberg–Turnage-Butterbaugh](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/167/3/83188/consecutive-primes-in-tuples) for isolating consecutive primes in tuples: the added ingredients here are both shoulders, the small-prime sieve followed by a smooth-offset cleanup, and the physical interval count. The method does not pin either exterior endpoint's residue.

## Keep the two front colors until they interact

Write the local gap word as (G₋,g₁,…,g_m,G₊), m≥r, with G₋,G₊≥T and ∑gᵢ≤H. Let D be adjacent absolute difference, applied to the finite interior word g. All interior iterates stay in [0,H] and are divisible by B. For t≤m, as soon as T>kH, the left and right ends of the local derived word are exactly

    L_t = G₋ − Σ_(s=0)^(t−1) (D^s g)_1,
    R_t = G₊ − Σ_(s=0)^(t−1) (D^s g)_(m−s).

This follows by induction: the large endpoint remains strictly larger than the neighboring interior value, so the sign of each subtraction is fixed. It gives both the lower bounds and exact B-residue preservation. At time m the resulting length-two word is (L_m,R_m), and the next value is |L_m−R_m|. This last comparison needs a relative arithmetic mark: two arbitrarily high flanks can cancel, and CRT/sieving does not control their exact relative value.

## Replay on actual primes and archive routes

Below is a direct sieve replay through 5,027,000. The consecutive primes 5,020,711, 5,020,781, 5,020,783, 5,020,787, 5,020,793, 5,020,861 have gap word (70,2,4,6,68), with r=3 and H=12. The two front formulas give L₃=66 and R₃=60 and the meeting value 6. The comparison is a finite sanity check, not evidence of a conjecture.

- [March prime quasicrystal gap tools](https://github.com/eliottcassidy2000/math/blob/33be08c15c095050cba1b5268bd27216b8b8928e/05-knowledge/results/quasicrystal_tools_s116k.out) mark local gap frequencies, but a chord score does not certify actual consecutiveness. Here the smooth-offset cleanup is what supplies that certificate.
- [September mod-192 inverse-tree automaton](https://github.com/eliottcassidy2000/math/blob/800aff7c1ba909687fb7e56230d2d97531b7ca78/05-knowledge/results/collatz_procgen_20260924_inverse_tree_mod192.md) separates what a residue class actually determines from side information it loses. Here the two flanks preserve separate residues but their first interaction is a signed subtraction with unknown size and sign.
- [Archived eleven-prime A203069 constellation](https://github.com/eliottcassidy2000/math/blob/eb61436b89b09613b2063d49d139cfd7b9c5af53/research/a203069_double_blind_prime_constellation_20261213/README.md) preserves the consecutive-prime word, not just the union of two local prime witnesses. Here the whole bounded middle word is guaranteed consecutive before it is passed to the color dynamics.

The existing [staircase address/survival atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) suggests tracking the two marked ends rather than filling their entire dependency cones. [Fermat’s prime-ending density obstruction](https://github.com/eliottcassidy2000/math/blob/ae4f131d584d77b84af144ef5b25cf08d046676e/research/fermat_gilbreath_prime_ending_repair_maynard_20261214.md) uses a different Maynard result to constrain parity repair, not the height fronts here. [Chase’s random analogue](https://link.springer.com/article/10.1007/s00208-023-02579-w) does not supply the correlations for an apex anchored at 2. The missing step is not whether hot cells exist far out: they occur in every interval of the stated physical size. It is a quantitative condition that prevents them or their interactions from reaching the actual left diagonal.

```js
const P=[5020711,5020781,5020783,5020787,5020793,5020861];
const n=5027000, c=new Uint8Array(n+1); c[0]=c[1]=1;
for(let i=2;i*i<=n;i++)if(!c[i])for(let j=i*i;j<=n;j+=i)c[j]=1;
const observed=[];for(let j=P[0];j<=P.at(-1);j++)if(!c[j])observed.push(j);
if(observed.join()!==P.join())throw Error("prime packet");
let w=P.slice(1).map((q,i)=>q-P[i]), rows=[w];
while(w.length>1){w=w.slice(1).map((q,i)=>Math.abs(q-w[i]));rows.push(w);}
console.log(rows);
if(rows[3].join()!=="66,60"||rows[4][0]!==6)throw Error("front");
```
