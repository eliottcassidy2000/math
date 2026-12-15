# Arbitrary root gates: exact cap test and sharp saving in total degree

Let p be odd, N=p−1, and let C on the unit torus F_p^× be supported on r distinct named roots S, with nonzero weights w(a). Assume 1≤r≤N. A valid rational representative P/Q must have Q nonzero at **every** unit slope, not only at S. The [general interpolation identity](https://github.com/eliottcassidy2000/math/blob/6be34e3f9335ead69b735fe17d0a6dfbf9e24e97/research/roth_root_gate_cross_prime_denominator_rigidity.md) prices the smallest numerator. Here is an exact test for **all pairs of numerator and denominator caps**, and a sharp example where allowing a denominator genuinely saves total degree.

## Rank and base-locus test

Set G=∏_(a∈S)(t−a), W=(t^N−1)/G, and let K be the polynomial of degree <r whose value at a is −aG′(a)w(a). Any P must be W A. Since W(a)=−1/(aG′(a)), the exact equation is

    A ≡ KQ mod G.

For numerator cap N−r+u and denominator cap v, take the linear space

    V = { Q∈F_p[t] : deg Q≤v and deg([KQ] mod G)≤u }.

When u<0 there is no solution; when u≥0 it suffices to use the canonical remainder for A, since higher multiples of G cannot lower the degree. Build V as the kernel of the coefficient rows of degrees >u in the matrix of multiplication by K modulo G. The two caps are simultaneously feasible **if and only if V has no common zero on the unit torus**. Equivalently, the gcd of t^N−1 with any basis of V is 1. For a zero-dimensional V, the answer is no.

Necessity is immediate. For sufficiency, at each of the p−1 unit slopes the forbidden denominators form a proper linear hyperplane in V if there is no common zero. Each hyperplane has size |V|/p, so their union has size at most (p−1)|V|/p < |V|. Some denominator avoids every one of them. In particular a resistance to the cap is a **named mandatory zero**, not just the dimension of the coefficient kernel. This gives the full finite frontier by linear algebra and a polynomial gcd rather than an ensemble search over denominators. The same test detects constraints on selected monomial supports by replacing the full polynomial space with the marked support.

At u=0, this recovers the known least-degree interpolant of K⁻¹, with one extra shift by G if that representative has a mandatory torus zero. For the geometric form it specializes to the [explicit three-step frontier](https://github.com/eliottcassidy2000/math/blob/6a9cce9ce0a029bdbf26372333a9ef4185364514/research/nemenyi_roth_geometric_root_gate_exact_rational_degree_frontier_20261215.md).

## A denominator can save r−2 in total degree, and never more

Measure total representation cost by deg P+deg Q. A best polynomial costs at most N−1 (interpolation on the torus), while any representation with a nonconstant denominator costs at least N−r+1. Thus the saving over a best polynomial is at most max(0,r−2). This is sharp for every prescribed S with r≥2: choose the weights
    
    w(a) = W(a)/a = −1/[a²G′(a)].

The representative W/t has numerator degree N−r and denominator degree one. The canonical polynomial is (W−W(0))/t + W(0)t^(N−1). Since W(0)≠0, its degree is N−1. The total-degree saving is exactly r−2. In particular this uses a fixed torus-unit denominator t, not a choice of denominator varying with the residue field.

These weights occur for actual squarefree finite-field Roth forms. Write f=G h, and prescribe
    
    h(a)=−1/[a³G′(a)²].

Then a f′(a)=w(a). The [degree-2r complement argument](https://github.com/eliottcassidy2000/math/blob/56f4b85be1d7881a56a921badac4a9eee88c3e60/research/ramanujan_roth_root_gate_partial_split_arbitrary_root_sets_20261215.md) only uses that the prescribed h(a) are nonzero, so it applies to these weights too. In brief, for the interpolant h₀ of degree <r, at least r+1 of the choices h₀+cG avoid all additional unit roots. Discard the zero parameter. A repeated root consumes a critical point of h₀/G; at most 2r−2 are available, and nonrational roots consume at least two for the same parameter. Only zero can be an additional rational repeated root and it affects at most one parameter. So at most r−1 of the surviving choices are nonsquarefree. The same independent two-parameter argument from that construction can additionally avoid both axes in degree 2r+1 for sufficiently large p.

Example: p=31, S={1,2,3}. The factor h=2t³+20t²+23t+9 has no rational roots and fits the prescribed values; hence f=(t−1)(t−2)(t−3)h is squarefree. The polynomial gate degree is 29, while the rational optimum has numerator degree 27 and denominator degree 1. A direct finite-field check verifies h's values and the root set. The exact restricted support test and this extremal total-degree construction are about the finite correction carrier, not a polynomial terminal row or one fixed integral f across primes.
