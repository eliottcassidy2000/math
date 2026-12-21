# The free bit-length fibre has a local simplex-spline law

[Littlewood](https://github.com/eliottcassidy2000/math/blob/a4bfe15108df81682d5639a80469081698ab0235/research/littlewood-chan-pak-fixed-length-fibre-lower-bound.md) proves that one length carries every overlap for the three-party collar and that the biggest histogram fibre is of order m³. Here is the limiting histogram *at each length*, with the exact leading peak coefficient. The four-party collar has a different overlap geometry: even the most informative length carries only about 60.48% of the possible overlap values.

## Thin-strip law for a histogram fibre

Let d be the number of fixed numerical gate types; on type i let the path registers be positive integers h_i and f_i with max h_i < min f_i. For histogram n_1+…+n_d=m the strong collar count is H=∏ f_i^n_i+∏ h_i^n_i. Put α_i=log₂ f_i, in ascending order, and assume they are distinct. Suppose (α₂−α₁)/(α_d−α₁) is irrational. Then the number B_m(L) of histograms with binary length L obeys, uniformly in the integer L,

    B_m(L) = [m^(d−2)/(d−1)!] g((L−1)/m) + o(m^(d−2)),

where g is the density of Σ α_i Y_i for (Y_i) uniform on the unit simplex. By [Lasserre's simplex-slice formula](https://arxiv.org/abs/1412.4617),

    g(t)=(d−1) Σ_i (α_i−t)_+^(d−2) / ∏_(j≠i)(α_i−α_j).

This local law is stronger than a weak limit on L/m; weak convergence alone could miss the arithmetic of individual length bins.

**Proof.** The logarithmic contribution of the path product is uniformly exponentially small. First count the pure logarithmic slab λ≤Σα_i n_i<λ+1 with λ=L−1. Eliminate n₁ using the total; set u=n_d and v=(n₂,…,n_(d−1)), and write a=α_d−α₁>0. For each fixed v the untruncated interval for u has length 1/a and its left endpoint is (λ−mα₁−Σ(α_i−α₁)v_i)/a. The constraint 0≤u≤m−Σv_i truncates the interval only in fixed-thickness boundary strips; these contain O(m^(d−3)) projected lattice points, by slicing along a nonzero coefficient. The remaining v range over the lattice points of a projected convex polytope (with a uniformly bounded number of faces).

Fix v₃,…,v_(d−1). The possible v₂ form an integer interval. As v₂ varies, the lower endpoint of u moves by an irrational rotation modulo 1. The count of integers in the moving interval has mean 1/a over a rotation period in phase space. Irrational equidistribution gives an error o(m), uniformly in the starting phase, the position of the v₂ interval and its length at most m: for long intervals use uniform discrepancy of a fixed irrational rotation, for short intervals use the trivial bound. Repeat over O(m^(d−3)) lines. Counting v by unit cubes gives its volume up to O(m^(d−3)), uniformly in the slab position. The main term is the projected volume divided by a, which is precisely g(t)/(d−1)! in scaled simplex coordinates. The same argument works for any interval width in a fixed compact range (the discrepancy is uniform over circle intervals), so squeezing between windows enlarged and shrunk by the exponentially small log correction gives the announced result for H.

For the three-party values f=(224,272,320,360,376) the irrationality follows from prime 17 in 272 and prime 47 in 376. For the four-party values f=(288,320,336,352,360,376), use prime 5 in 320 and prime 47 in 376. The biggest fibres are asymptotic to C m^(d−2) with C=max g/(d−1)!; numerically C is about **0.142839** and **0.071350**, respectively. The continuous peak estimates concern the leading asymptotic, not a claim about which integer length wins at finite m. For a histogram-index decoder, worst-case bits with length free are therefore the ceiling of the logarithm of the largest fibre, with the coefficient above inside the logarithm. This statement concerns report precision, not computing a count from private inputs.

## Exact overlap support at each length for the four-party gate

In the [four-party gate](https://github.com/eliottcassidy2000/math/blob/f4d88bd50756c86f50e33903c1c7efe2da52dda7/research/chan-pak-four-party-six-vertex-intersection-gate-and-communication.md), the overlap type is (27,288), strictly below *every* nonoverlap type in both registers. The componentwise smallest and largest other types are (29,320) and (37,376). For fixed overlap k its possible lengths are exactly all integers between the lengths of

    27^k 29^(m−k) + 288^k 320^(m−k),
    27^k 37^(m−k) + 288^k 376^(m−k).

Necessity is monotonicity. Sufficiency follows by changing remaining gates from smallest to largest one at a time: each change multiplies the count by a weighted average of 37/29 and 376/320, strictly between 1 and 2, so no length is skipped. The largest overlap support is therefore an exact interval-stabbing problem on m+1 intervals, not a histogram enumeration. For example at m=65, its exact maximum is **42** overlaps, occurring at length 541 with k from 0 through 41.

In the limit the normalized allowed k/m at normalized length t lies between max(0,(log₂320−t)/log₂(320/288)) and min(1,(log₂376−t)/log₂(376/288)). The widest interval occurs at t=log₂320. Thus the largest overlap support is

    [log(376/320) / log(376/288)] m + O(1) ≈ 0.604842 m + O(1).

The O(1) error follows directly from flooring the endpoint logs and the exponentially small path-product perturbation. This is the four-party contrast to the three-party length carrying all m+1 overlaps. Exact overlap reporting with the length given still takes logarithmic precision in either model. Nothing here is a Chan–Pak coverage proof.
