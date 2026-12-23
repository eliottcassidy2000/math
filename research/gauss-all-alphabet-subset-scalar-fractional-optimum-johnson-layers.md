# All-alphabet fractional optimum for repeated unary subset scalar queries

This extends the exact four-symbol [tetrahedral seven-cut tariff](https://github.com/eliottcassidy2000/math/commit/918d3f37b297c0ad11c84271340d3cfba0770b5c) and five-symbol [integer tariff](https://github.com/eliottcassidy2000/math/commit/067969a2e0dc456250ba1362c454abf324107984). The exact integer residues for larger alphabets are a separate question. Here the fractional optimum, a periodic optimal block, and eventual integer periodicity are completely explicit for EVERY size.

For q≥2, a read of a subset S of [q] returns Σ_{i∈S}x_i, where total Σx_i is known. For comparing two records take nonzero real or rational/integer differences a with Σa_i=0. Distance is number of scalar reads on which this difference is nonzero. Complementary cuts are equivalent; repetition means distinct physical reads. Let m_q(D) be the minimal integer number of reads of distance at least D.

**Theorem (optimal distance per read).**
- q=2: ρ=1.
- q=2w+1 odd: ρ=(w+1)/(2w+1). Uniform middle cuts of size w attain it.
- q=2w≥4: ρ=(w³+w−1)/[(2w−1)(w²+1)]. Mix the uniform central unordered cut layer (size w) at proportion λ=(w²−w+1)/(w²+1) and uniform next-cut layer (size w−1) for the rest. This attains the fractional optimum.

Here ρ is the maximum (over distributions of reads) of the minimum probability of detection over nonzero zero-total differences. Thus m_q(D)≥ceil(D/ρ). All proofs apply to integer differences as well, because the explicit upper-bound adversaries are integral and lower bounds hold over R.

## One primary-source connection and elementary support mechanism

[Mogilnykh–Vorob'ev–Valyuzhenich, MMS-type problems for Johnson scheme, Theorem 1](https://www.mathnet.ru/php/getFT.phtml?jrnid=semr&option_lang=eng&paperid=1026&what=fullt#page=1) classifies minimum support in the first Johnson eigenspace by two-symbol differences or two-valued coefficient vectors. The present minimax mixture uses the same key mechanism, given directly here: if a has three distinct coefficients a_i,a_j,a_k, fix all subset choices outside these three. When precisely one of the three is selected, at least two of the three possible sums are nonzero; same with precisely two. Consequently among k-sized subsets the support is at least 2*C(q−3,k−1)+2*C(q−3,k−2)=2*C(q−2,k−1). Dividing by C(q,k) gives
  p(k)=2k(q−k)/(q(q−1)).
This is attained by a two-symbol transfer (1,−1,0,…). The only other case is a with exactly two distinct values, repeated u and q−u times (1≤u<q). Since its sum is zero, a k-subset is zero iff it contains exactly uk/q of the first value. If this is not an integer, all subsets detect it; otherwise the zero count is C(u,uk/q) C(q−u,k−uk/q).

## Odd q: one layer is exactly enough

If q=2w+1, gcd(w,q)=1. Every two-valued nonconstant direction is detected by every w-subset, since uw/q is not an integer. All directions with at least three values are detected at rate≥p(w)=(w+1)/(2w+1). Conversely average the detection of the q(q−1)/2 two-symbol transfers over any bank: a cut of size k separates precisely k(q−k) pairs, so some transfer's detection rate is at most max_k p(k)=p(w). This proves the optimum.

## Even q: two different adversaries force an exact mixture

Let q=2w, w≥2, use k≤w by complementing if needed, and let λ be the weight on size-w cuts. For any bank the average two-symbol transfer rate is at most λ p+(1−λ)p_0, with p=w/(2w−1) and p_0=(w²−1)/(w(2w−1)), the maxima on central and noncentral cuts.

A second integral adversary consists of two coefficients w−1 and the remaining 2w−2 coefficients −1. A subset of size k has sum w times the number of the two special symbols selected, minus k. Hence it can be zero only for k=w, when it selects exactly one special symbol. Averaged over the special pair its detection rate is exactly 1−λ p. The best possible worst rate is bounded by the intersection of these two affine bounds, at
  λ=(1−p_0)/(2p−p_0)=(w²−w+1)/(w²+1),
  ρ=1−λ p=(w³+w−1)/[(2w−1)(w²+1)].

For achievability use the two uniform layers in these proportions. The three-distinct-value bound above gives at least λ p+(1−λ)p_0=ρ for every direction of that type. Consider two-valued directions with u copies of one coefficient. If u is even, the central zero fraction is C(u,u/2)C(2w−u,w−u/2)/C(2w,w); this is maximal at u=2 or 2w−2. Indeed for u=2j the ratio of consecutive numerators equals (2j+1)(w−j)/[(j+1)(2(w−j)−1)], decreasing the numerator until the center and symmetric afterwards. Thus the central nonzero rate is ≥1−p. At the neighbor layer k=w−1 there are NO zeros for even u in 1..2w−1: divisibility 2w|u(w−1) has no such solution, since gcd(2w,w−1) is 1 or 2 and in the latter case its only proper candidate u=w is odd. Thus mixed rate≥λ(1−p)+(1−λ)=ρ. If u is odd, central layer detects everything, giving rate≥λ≥ρ for w≥3; w=2 has no neighbor-layer zeros either (gcd(4,1)=1). For w≥3 the inequality follows at once from λ≥7/10 while ρ≤p≤3/5 (λ increases for w≥3). This proves the all-alphabet optimum.

In particular, choosing only balanced cuts at even q is NOT optimal: the two-heavy direction zeros exactly those cuts that separate its pair. This is a concrete higher-cancellation obstruction, not a failure of individual symbol separation.

## Exact integer blocks and eventual periods

Odd q: one copy of each size-w subset gives length M_0=C(q,w) and distance D_0=2*C(q−2,w−1), exactly D_0=ρ M_0. For even q, let g=gcd(6,w+1). Use a=2(w²−w+1)/g copies of each of the C(2w,w)/2 unordered central cuts and b=(w+1)/g copies of each C(2w,w−1) next-layer cut. The size ratio is precisely λ:(1−λ) (use C(2w,w−1)/[C(2w,w)/2]=2w/(w+1)). Their total length M_0 and minimum distance D_0=ρ M_0 are integers, so m_q(tD_0)=tM_0 for every t≥1. Examples q=4: (M_0,D_0)=(10,6), exactly Hadamard's tetrahedral bank; q=5: (10,6), Neményi's five-symbol slope; q=6: (100,58), new fractional slope 50/29. There may be smaller exact blocks.

For every q the integer optimum is eventually periodic up to addition of this block: m_q(D+D_0)=m_q(D)+M_0 for all sufficiently large D. Proof: concatenation gives ≤, and m_q(D)≥D/ρ. Fix a residue r modD_0; m_q(r+tD_0)−tM_0 is a nonincreasing integer sequence bounded below, hence eventually constant. There are finitely many residues. This is an existence proof of eventual exact offset periodicity, not an explicit transient bound or the full small-D integer classification. For all D, m_q(D)=D/ρ+O_q(1).

Three archive roots: [rare balanced tournament mod4/mod8 cuts](https://github.com/eliottcassidy2000/math/commit/c0a5229c566857d3dd82ad2a57699ded15715af4) illustrates that the same balanced shore count hides a structurally different stronger test; [balanced ternary tournament Smith defect](https://github.com/eliottcassidy2000/math/commit/5d2dac4fa6c281e9389a8c990b65566117ba0429) retains boundary and parity beyond rational rank; [balanced pair-of-pants switching and sharp Walsh support](https://github.com/eliottcassidy2000/math/commit/97d062db9b84a75b2b472ae02e00e61553e3d639) tracks actual four-way mixed directions and cancellation. The new optimum uses the first Johnson support rather than an independence assumption between arbitrary signed directions. Applies to subset-sum scalar reads of one equal-total register, and additively to independent registers on sharp forest families. No general circuit complexity or arithmetic conjecture claim.
