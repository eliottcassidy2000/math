# A period-six Euclidean phase doubles logarithmic Gilbreath sign depth

The [rounded-envelope collar](https://github.com/eliottcassidy2000/math/blob/daf5085e102f7cfa944cd248e67bc77bd0ac3187/research/gilbreath-log-depth-collars-round-after-multiplication.md) preserves logarithmically many strict signed comparison layers at the same leading integer height. Its generic phase word has amplitude O(poly(r)2^r) for r layers. An explicit six-site phase needs amplitude only O(r). This improves the depth to **any r=floor(c log₂ m) with c<1/4**, at common endpoint (1+o(1))2^(m+2) for the rank-one order-m Pascal packet. As before, neither apex nor primality is prescribed.

## A bounded phase from an exact Euclidean clock

Take K=r+2 and repeat the triple y=(1,K,K+1). Its cyclic absolute-difference iterates, as unordered triples, are
    {1,K−j,K−j+1}
for j from zero until the second entry reaches one. Indeed the three differences of a three-site cyclic word are the three unordered pairwise distances. Thus every needed entry through depth r−1 is a positive integer. Integrate it with alternating signs:
    v_(i+1)−v_i = (−1)^(i+1) y_i.
The signed sum over six sites is zero (the second triple cancels the first), so v is six-periodic. Each even v_i is higher than its odd neighbors. Rotate it by an even shift and translate vertically so a global minimum sits at i=−1 and equals zero. Such a minimum is necessarily at an odd index because each even index has smaller neighbors. All remaining v_i are nonnegative and V=max v_i≤4(K+1). The marked gap-1 boundary is modeled by this same v_(−1)=0; it needs no exceptional tie test. The first absolute difference row of v is y, so every needed comparison is strict with unit margin. This replaces a large generic finite read by a literal period-three difference orbit and its period-six primitive.

## Price the envelope at this smaller amplitude

Use a_i=binom(m+1,i) and the geometric envelope D_i from the rounded-envelope proof, with a cushion Σ_{j≤r+2} exp(−|i−j|/H)a_j for the initial gap 1. Put
    H=2^(r+12) V(r+2),      λ=2^(r+12)(r+2),
    P_i=2+2 ceil(λ D_i v_i/2).
The added 2 ensures positive even gaps even at other minima of the phase word. The common pinned gap is 1; the two sets of other gaps are 2a_i+P_i and 2a_i+2(−1)^i a_i+P_i, with equal total. On each window freeze a,D at the named site. With frozen a, their first difference rows differ by the constant 4a, because even sites are higher in the phase word. Higher frozen comparisons therefore have identical signs and magnitude at least λD. Near the pinned gap compare both to λD v with the original v_(−1)=0, absorbing the gap 1 and boundary Pascal heights in the cushion.

The sup-norm errors before differencing are less than 4 from rounding plus positivity, O(λD·V(r+2)/H) from freezing the envelope, and O((r+2)D) from freezing or removing the Pascal part. Multiplication by at most 2^r for the comparison still leaves each error below the frozen margin in aggregate, using the displayed constants. Thus exact signs persist, not merely parity or weak inequalities.

Now λ V H = poly(r)·4^r. Geometric summation gives total overhead O(poly(r)·4^r [M+(m+2)^(r+3)] + poly(r)·2^r m), where M=max a_i=Θ(2^m/sqrt m). At r=floor(c log₂ m), the first term with M is o(2^m) if 2c<1/2, and the boundary and linear terms are subexponential. The first-layer lower bound gives the matching leading cost.

Archive connection: the [periodic clock and named comparison seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) now has an explicit Euclidean state, and the [guarded low-bit pairing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) is the alternating integration over an odd-length period. The tight leading height still says nothing about the full consecutive-prime wall.
