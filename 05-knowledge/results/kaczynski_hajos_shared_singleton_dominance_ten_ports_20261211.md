# From ten ports onward shared randomness never changes the leading Hall cut

2026-12-11. Euler found a switch from singleton to common-edge cuts as the fraction of copied inventory slots grows at six and eight ports. At **every 2r≥10 ports**, there is no such switch: a singleton versus its full incompatible neighborhood is exponentially more likely than every nonsingleton cut, uniformly in the copied fraction α∈[0,1]. The same formula for the rate then holds at all α, with the singleton cut alone.

Use uniform inventory types, independently in the uncopied slots and identically across the two sides in the copied slots, a fixed floor(α k) copied slots among k. For oriented cut S×T put x=|S|/N, y=|T|/N, i=|S∩T|/N, with x≤y. Its rate for failure is the nonnegative saddle
     
    sup_(z≥1) { log z − (1−α) log[(1+xw)(1+yw)]
                                − α log[1+(x+y)w+iw²] },    w=z−1.

Use Euler's finite-cut large-deviation argument for the inventory event; here the only task is to identify the minimizer. The proof uses [the all-size pair neighborhood lower bound](kaczynski_hajos_uniform_codegree_vanishing_poisson_20261211.md) and the matching-connectivity spectral estimate in [Hadamard's codegree note](hadamard_hajos_nonsingleton_hall_codegree_20261211.md).

## Compare independent and maximally shared rates

Write δ=d/N for the neighbor density, ρ=1/(2r−2) and a=ρ/(1+ρ)=1/(2r−1). For a singleton let x=1/N and y=1−δ. Its copied coefficient i=x is at least xy; hence its rate for any α is at most its independent-slot rate. At α=0 the minimum of the probability generating factor divided by z is

    (sqrt{x(1−y)} + sqrt{y(1−x)})²
      = 1 − (sqrt{δ(1−x)} − sqrt{x(1−δ)})² ≥ 1−δ.

Thus its rate is at most −log(1−δ). All singleton rectangles extend to this one, so smaller singleton cuts cannot be more likely.

For any nonsingleton cut, i≤x. Replacing all slots by the maximal-overlap generating factor 1+(x+y)w+xw² can only decrease its rate, since x≥xy. That factor divided by z has minimum

    y−x + 2 sqrt{x(1−y)}
      = 1 − (sqrt{1−y}−sqrt{x})².

The minimizer satisfies z≥1 because x+y≤1. It is therefore enough to show

    sqrt{1−y}−sqrt{x} > sqrt{δ}.

## Square-root expansion bounds

Let δ'=11δ/8. Both sides have at least two types, so the union of their compatible neighborhoods gives 1−y≥δ'. Centered spectral mixing gives xy≤ρ²(1−x)(1−y) and hence

    1−y ≥ x/[ρ²+(1−ρ²)x],       x≤a.

The two lower bounds for 1−y cross at
     
    x₀=ρ² δ'/[1−δ'+ρ² δ'].

Below x₀, sqrt{δ'}−sqrt{x} decreases; above x₀, the spectral lower bound for the gap is

    h(x)=sqrt{x}([ρ²+(1−ρ²)x]^(-1/2)−1).

This has at most one interior critical point and it is a maximum: the derivative has the sign of ρ²/[ρ²+(1−ρ²)x]^(3/2)−1, a decreasing expression. Hence the gap is at least the smaller of its comparison values at x₀ and a (if x₀ lies beyond the admissible range, the x₀ bound alone suffices). Those values are

    sqrt{δ'} [1 − ρ/sqrt{1−δ'+ρ²δ'}],
    sqrt{1−a} − sqrt{a}.

For r≥6, ρ≤1/10, a≤1/11 and δ≤δ₆=3840/10395<37/100. In particular δ'<51/100, so the first value is at least sqrt{11δ/8}·6/7 > sqrt{δ}. The second is at least (sqrt{10}−1)/sqrt{11} > sqrt{37/100} > sqrt{δ}. Both comparisons are strict uniformly in α. This proves the dominance of singleton cuts irrespective of how much sharing is used.

## Ten ports: the stronger finite overlap bound closes the last case

Here N=945, d=384 and ρ=1/8. The [exact pair table](kaczynski_hajos_common_port_contraction_overlap_20261211.md) implies the stronger δ'=3δ/2=64/105, hence x₀=1/42. The feasible x interval ends at a=1/9. Let s₀,s₁ denote the singleton saddle values after exponentiating the negative rate at α=0 and α=1. Direct substitution at x=1/945, y=561/945 gives s₀>31/50 and s₁=(560+2sqrt(384))/945>17/27. The singleton rate at any α is at most the linear interpolation of its two endpoint rates, since the supremum of affine functions of α is convex.

For nonsingleton cuts with x≤1/16, the same gap argument restricted at x=1/16 gives a lower bound by the smaller of

    sqrt(64/105)−sqrt(1/42),     sqrt(64/79)−1/4.

Both exceed 5/8. Thus the maximally shared saddle value is at most 39/64<31/50<s₀, proving strict dominance for this range.

For 1/16≤x≤1/9 use the single tilt z=3 with y bounded above by g(x)=(1−x)/(1+63x). The two upper generating values divided by z are

    A(x)=(1+2x)(1+2g(x))/3,
    C(x)=(1+6x+2g(x))/3.

Both are convex: apart from an affine function their only term is a positive constant times 1/(1+63x). Check the two endpoints: A(x)<13/25<31/50 and C(x)≤17/27. Therefore at this one tilt the lower bound for the nonsingleton rate strictly exceeds the linear interpolation of the singleton endpoint rates, for every α. This finishes ten ports and gives the stated all-size threshold.

This concerns fixed-size packet inventories, not the existence of Hajós decompositions into valid local packets.
