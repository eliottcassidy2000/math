# A heavy-flat reduction for projective Pollock Hall cuts

[Euler’s single-heavy-direction threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796942871036339) and [Gauss’s projective Hall closure](https://github.com/eliottcassidy2000/math/blob/a5af6bc18389437016f32d92e62d4d36a8b0b55b/05-knowledge/results/gauss_pollock_projective_hall_closure_and_rank_two_decoder_20261210.md) extend to a higher-dimensional concentration principle. On a complete projective bank, if the demand is uniform outside a flat and at least that baseline inside, only the full bank and subsets entirely inside that flat need be tested. This can be iterated along flags. This is a refinement of the [local-product Hall law](https://github.com/eliottcassidy2000/math/commit/6366e02efbccf1555d74f11b30e15bca3a85fc3f), not an assertion about integer Pollock representations.

## The reduction

Let V=F_ℓ^r with ℓ prime and r≥2. At a projective direction x assign a real positive demand w_x (integer multiplicities of distinct addresses are a special case). Let δ(J) be the prime availability density for at least one direction in J in the ℓth-power target experiment. Off the split cyclotomic color all directions are available. On the split color, a uniform functional tests the bank; x is available if the functional vanishes on x. Thus if N(J) is the number of functionals nonzero on every direction in J,

    δ(J)=1−N(J)/[(ℓ−1)ℓ^r],   for nonempty J.

Assume a proper linear subspace W has constant outside demand c>0 and w_x≥c inside. For J, put A=J∩P(W) and B=J\P(W). Let O be the number of outside directions.

When A is nonempty, every functional missed by A is already nonzero on W. Its kernel has exactly H=g_(r−1)−g_(s−1) outside directions, where s=dim W and g_d=(ℓ^d−1)/(ℓ−1). For each fixed outside y, precisely N(A)/ℓ such functionals vanish there: prescribing a restriction on W leaves that evaluation uniform. Double-count zeros of the missed functionals for J at outside directions. Those zeros must all be outside B, hence

    N(J) H ≤ (O−|B|) N(A)/ℓ.

As O=ℓH, this becomes δ(J)≥δ(A)+(1−δ(A))|B|/O. The demand is w(A)+c|B|. A ratio of affine functions on the segment takes its minimum at an endpoint, so

    δ(J)/w(J) ≥ min(δ(A)/w(A), 1/[w(A)+cO])
               ≥ min(δ(A)/w(A), 1/w(P(V))).

If A is empty, use the same argument with a singleton x∈J for the inner flat just in the *capacity* calculation (without any demand hypothesis): for g=g_r, δ(J)≥δ({x})+(1−δ({x}))(|J|−1)/(g−1)≥|J|/g, since δ({x})=1−1/ℓ≥1/g. Then δ(J)/w(J)≥1/(cg)≥1/w(P(V)). The full bank has availability 1 (every functional has a projective zero), so both candidates in the claimed reduction are accessible. The Hall bottleneck value is exactly

    min( 1/w(P(V)), min_(∅≠A⊆P(W)) δ(A)/w(A) ).

The same formula holds for any nonnegative excess demands over the outside baseline; it does not require equal heavy multiplicities. For the diagonal nonzero-total Pollock exponent multiply by 5. For anisotropic feasibility without giving the demands a common scale, the maximum ratio w(J)/δ(J) is the same reciprocal reduction.

## Flags and two heavy directions

If demands are constant by shells of a flag and nondecreasing towards the inner flats, iterate: restriction to W has the same availability formula, since the marginal dual functional on W is uniform. One only needs the full projective sets of the flats in the flag. The one-dimensional innermost flat has singleton capacity 1−1/ℓ, while all higher-dimensional complete flats have capacity 1. Thus no intermediate subsets need be enumerated in this flag profile.

If exactly two directions carry extra multiplicity and r≥3, they span a line. On the line, j selected directions have capacity 1−(ℓ+1−j)/ℓ². For any j choose the largest demands; once both heavy directions are chosen the demand and capacity are affine in j, so only j=2 or the whole line can improve the ratio. The whole line has capacity 1 and is dominated by the ambient full bank. Therefore only the heavier singleton, the pair, and the ambient full bank are needed.

With two equal heavy multiplicities m the pair beats the singleton, and crosses the full cut exactly at

    m = [ (ℓ²−ℓ+1)(g−2) ]/[ 2(ℓ−1) ].

For the Fano bank (ℓ=2, g=7) the switch is at 7.5: at eight copies of each heavy direction, the exponent is 15/64 from the pair, while the full bank would predict 5/21. The calculation allows genuinely distinct integer addresses in each Kummer direction, by multiplying representative values by distinct ℓth powers.
