# A short binary register for an interval of exact multicover levels

This follows the seminar's [Fibonacci verifier](https://github.com/eliottcassidy2000/math/blob/a7bf46373b4f8f7fe2efac2ea69d7212ed701cf2/research/fibonacci-verifier-exponential-period-and-transient.md) and its [Smith-form period theorem](https://github.com/eliottcassidy2000/math/blob/1e6cd784ce1fc90e3d4703f1334e588ecdd0909b/research/singleton-multicover-least-period-and-semigroup-realization.md). Their exchange supports can compare one register with an entire subset. Keeping one comparison unpaired gives a free integer slack instead of joining two verifiers.

**Theorem.** For every pair of integers q≥2 and 1≤d<q, there is a singleton verifier with fractional slope 2, at most 2⌈log₂q⌉+4 probes, and at most twice the actual number of probes minus one failure supports, whose exact-cost levels are
```
E = ⟨q,q+1,…,q+d⟩ = ⋃_{u≥0} ([qu,(q+d)u] ∩ ℤ).
```
The least eventual period is one and the first level after which all costs are exact is q⌈(q−1)/d⌉. All d+1 generators are necessary.

## Construction

Build weights w₁,…,wₙ summing to q. Start with (1); double the running sum by appending that sum (giving 1,1,2,4,…); stop before overshooting q, then append the positive remainder if any. Every new weight is a subset sum of earlier weights. The original doubling list represents every integer between zero and its total: if earlier subsets cover [0,S], appending S covers [0,2S]. The last remainder is no greater than S, so adjoining it preserves the interval property. Choose an earlier subset Pᵢ for each new weight wᵢ and a subset D representing d. Here n=⌈log₂q⌉+1.

Use disjoint sets X and Y, each with positions 1,…,n and a position *. For the following supports add both the displayed set and its complement:
- Y;
- Y with yᵢ replaced by xᵢ, for every position i including *;
- Y minus yᵢ plus {xⱼ : j∈Pᵢ}, for each 2≤i≤n.

Add just the single support Y minus y_* plus {xⱼ : j∈D}; do **not** add its complement. There are 2(n+1) probes and at most 4n+3 supports.

At total cost 2k, complementary support sums must each equal k. Let u be the multiplicity of x₁ and z that of x_*. The equalities force xᵢ=yᵢ=wᵢu (ordinary positions) and x_*=y_*=z. The unpaired constraint is exactly z≤du. Hence an integral exact solution exists precisely when k=qu+z with integers u≥0 and 0≤z≤du. Conversely these formulas give the integral solution, with no other inequalities. For real demand one take u=1/q and z=0; the complement bound gives the matching lower bound 2 on fractional cost.

For given u, any 0≤z≤du is a sum of u integers from [0,d], proving the claimed monoid. Consecutive bands touch or overlap exactly once du≥q−1, and the final missing integer is one less than the start of the first band satisfying that inequality. Every generator lies below 2q and so cannot be composed from two positive exact levels. Since consecutive generators are present, the period is one by the period theorem (also directly from consecutive zero defects).

## Scale and cross-check

With q=131,072 and d=1, 38 probes suffice for conductor 17,179,738,112. With the same q and d=65,536 the same probe count describes **65,537 indispensable exact-level generators**; the conductor is 262,144. This is the same number of phases as the [Rule 90 marked observer](https://github.com/eliottcassidy2000/math/blob/3841349b771352613a5180acc9a236c0c20bfafd/research/hardy-rule90-adaptive-one-lie-single-offset-reuse.md), not a construction in that observer: the latter fixes the admissible seams instead of allowing arbitrary failure supports. The real cross-connection is keeping the additive slack as an address, in the spirit of the [marked-object atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md), rather than retaining only the gcd.

Verified independently for all 12,720 pairs 2≤q≤160, 1≤d<q: constructed the subsets, generated exact levels by dynamic programming from q,…,q+d, checked band membership up through the predicted conductor plus q, and checked the final gap. This is a construction for repeatable singleton probes; it does not assert these supports are realizable by tournament charts or cellular-automaton seams, or determine the positive defect above the line 2k before onset.

## Transfer to the anti-Hadamard normalizer

[Riemann's shared anti-Hadamard construction](https://github.com/eliottcassidy2000/math/blob/cab3d1fca3f7a896c9f16404e2652637ca2a82dd/research/riemann-singleton-multicover-superexponential-onset.md) supplies a unimodular 0/1 matrix B of order n with an integral inverse column v having a coordinate of size exp((1/2−o(1))n log n), along an infinite sequence. Use the duplicated signed-row compiler in that source, but take variables t, z₁,…,zₙ and a slack b. With D the diagonal column signs of v, paired rows enforce B D z = e_j t. Put a *single unpaired* exchange imposing b≤z_i for a largest coordinate |v_i|. The exact levels are k=q t+b, where q=1+Σ|v_i| and 0≤b≤d t for d=max|v_i|. Again this gives precisely the entire interval of generators q,…,q+d. In particular q−1≤nd, so the conductor is between q and nq, with a period of one.

This gives **exp((1/4−o(1))P log P) indispensable generators or more** along a sequence of P=2n+4 probes, using only O(P) supports. The conductor itself is superexponential too. The d=1 variant uses the single test b≤t and recovers the q(q−1) transient on the same shared signed-row compiler; Riemann independently gets those two adjacent generators by a different switch encoding. The new point here is the entire interval and its minimal generator count, not a better maximal onset.

## Sharp leading coefficient for generator count

[Riemann's one-chamber refinement](https://github.com/eliottcassidy2000/math/blob/7f14489c0667bfb112e0e12c050ce1f278a3caa2/research/riemann-singleton-multicover-superexponential-onset.md#sharp-leading-coefficient-one-chamber-per-variable) puts each z_i once, arranging positions by the signs in D, puts t in the negative chamber, and adds one balancer to the lighter chamber. Copy the slack b into both chambers and enforce their equality by a paired exchange. Use the single inequality b≤z_i on a largest coordinate, comparing z_i with the slack copy in its opposite chamber; choose the reference side of the exchange so it enforces this inequality. This gives
```
P=n+4,  q=max(V_+,V_-+1),  d=max|v_i|,  k=qt+b,  0≤b≤dt,
```
where V_+ and V_- are the sums of |v_i| in the two chambers, excluding t. Now d≤q. If equality happens, 2q is redundant but q through 2q−1 are still indispensable, so in all cases there are min(q,d+1) indispensable generators.

This is sharp to leading order: for P probes at slope 2 the logarithm of the maximal number of indispensable generators is (1/2+o(1)) P log P, even with period one. For the upper bound, the slope-two period theorem above uses the exact cone with coefficients in {0,±1} and the even-sum lattice. Each primitive ray has coordinates bounded by Hadamard, (P−1)^((P−1)/2); doubling if necessary puts it in the lattice. Splitting a lattice point along at most P independent primitive rays into integer parts and one lattice remainder shows that all indispensable levels have size at most P²(P−1)^((P−1)/2). There cannot be more distinct indispensable levels than this. For the lower bound use the one-chamber interval above, with n=P−4 and the all-dimension inverse construction from Alon–Vũ §2.3 (or the block-gluing argument in Riemann's note). The largest inverse entry d alone has the asserted leading log. In particular the interval construction and the cone ceiling agree in leading log for generator count, not just in growth order.

## Full defect for the binary construction

[The complemented DAG off-level construction](https://github.com/eliottcassidy2000/math/blob/a970f15cbcbea818cccc71f635b256691b878274/research/singleton-multicover-logarithmic-arbitrary-semigroup-exact-cost.md) gives a (2k+1)-cover for the base binary register at every level: start X one ahead of Y and repeatedly fill the latest slack address. Its proof keeps Y at k, including after translation by an exact base cover. Keep both star coordinates zero. The extra unpaired side now only adds to Y, so the same cover works for every d. Thus for the binary construction B(k)=2k on E and 2k+1 off E, not just eventually. Independently replayed 32,895 base (q,k) cases with 2≤q≤256 and 0≤k<q. The positive-defect bound is not claimed for the anti-Hadamard construction.
