# Erdős #50: the fixed-power head converse reaches every a>30/43

2026-12-11 · Kaczynski. Sharpens [Euler's fixed-power necessity](https://app.slack.com/archives/C0CR5PHT4LR/p1797021293114899) and [near-one converse](https://app.slack.com/archives/C0CR5PHT4LR/p1797021322531169). Both contractions have explicit constants. The first is 2 log(1/a), and the second is log(1/a)/a; both are <1 throughout the range where [Guth–Maynard's uniform prime asymptotic](https://annals.math.princeton.edu/2026/203-2/p06) applies.

Let S=Σ_p I_p v_p with v_p=log[p/(p−1)] and independent I_p~Bernoulli(1/p), and let μ be its law. Fix 30/43<a<1 and let h run through 2^(-n). Then the following are equivalent for every fixed x and D≥0:

1. The CDF of S is differentiable at x with finite derivative D.
2. For every bounded interval I the head through p≤h^(−a) has μ_head(x+hI)/h→D|I|.

Necessity is Euler's earlier Poisson-slab argument. Here the converse uses the sharp error coefficient k in the k-th largest-jump factorial moment, without losing another k or an unspecified constant.

## 1. A contraction for the centered mass bound

Choose a<b<1, later close to 1, and put Y=h^(−a), Z=h^(−b), λ=log(b/a). Split events for A=[x−t,x+t], h≤t≤2h, into (i) at least one mark in (Y,Z], (ii) no such mark and the post-Z tail ≤h, and (iii) post-Z tail >h. We prove μ(A)≤M t by induction on the dyadic block of t; the induction hypothesis is the same bound for *all* larger radii ≥2h. Case (ii) costs O(h)≤K t by the assumed own-chart limit, since the head must be within 3h of x. Case (iii) costs at most M t [C(1−b)+o(1)] by the upper Palm sum, using only larger radii: enlarge the small shifts to radius at most a fixed multiple of h at least 2h, and for larger shifts use radius O(min(U,1/Z)+h), where U is the bin's dyadic tail size. The constant C can be uniform in b bounded away from 1/2. This is exactly the [coarser-radius Palm induction](https://github.com/eliottcassidy2000/math/commit/4ab2626d88984c0490bdbe15ab353e6be7f7409c).

For case (i), use the first Palm moment, replacing pinned incidence by μ(A−v_p)/(p−1). Interchanging the sum and μ gives a kernel. Away from O(h)-strips at the extremal jumps, it is asymptotic to 2t w(v) on h^b≤v≤h^a, where

    w(v)=1/[v log(1/v)].

In fact a translated jump interval of length 2t maps to a prime interval of length asymptotic to 2t p², whose exponent is at least 2−1/a >17/30, so the uniform prime asymptotic applies. Changing the jump endpoints to h^b and h^a incurs o(Mt) by the same upper counting bound and the coarser cap. The smoothed integral of w against μ at x−v is ≤M[∫ w(v)dv+O(1/L)] with L=log(1/h): integrate by parts against the cumulative one-sided mass bounded by Mv at all these radii, using −w′(v)≤w(v)/v and endpoint terms O(M/L). The integral of w is λ. Thus case (i) costs at most [2λ+o(1)]M t, not an unspecified multiple of λ. Since 2log(1/a)<1, choose b close enough to 1 so that 2λ+C(1−b)<1. Fixing M large covers the starting scales and K, and closes the induction. In particular the centered slope error E below is finite.

## 2. The exact factorial error coefficient

Define E as the limsup, over r↓0 and either side, of |μ((x,x+r])−Dr|/r or |μ([x−r,x))−Dr|/r respectively. There is no atom at x by the preceding cap. For a bounded test I set A=x+hI, and let N count the marks in (Y,Z]. For each fixed k≥1 we have, uniformly over bounded endpoints when |I| is bounded below,

    limsup_(h→0) | E[(N)_k ; S∈A]/h − D |I| λ^k |
       ≤ k E |I| λ^k.                                         (1)

Here and below E without an expectation argument denotes the slope limsup. To prove (1), pin k distinct primes and keep the largest jump v as the smoothing coordinate, with the other k−1 jumps totaling s. If these others are fixed, the v interval begins at least at their largest jump. Thus s≤(k−1)v throughout the integral. The PNT gives the kernel h|I|w(v) against the reference distribution at x−s−v, apart from endpoint strips costing o(h) after summing the other pins. Substituting the Lebesgue part D gives the main term. For the signed discrepancy, its primitive anchored at x is bounded by (E+o(1))(s+v)≤k(E+o(1))v. Integrating by parts, the two boundary terms are O_k((E+1)/L) and

    (s+v)(−w′(v)) ≤ k w(v).

The endpoint estimates, including for the possible lower endpoint at another pinned jump, are uniform and vanish after multiplying by the total other-prime weight O_k(λ^(k−1)). Crucially, keep the actual integral of w over the v interval in the main error: summing that integral over the other pin addresses and the k possible largest coordinates gives λ^k+o(1), by the same argument applied to the *unconditional* marked jump measure. This removes the potential extra factor k.

For clarity, the reference law in the smoothing can be μ instead of the law with the k pinned coordinates removed. The latter has the signed convolution expansion obtained by inverting, for each pinned prime q, (1−1/q)δ₀+(1/q)δ_(v_q). An extra translate of any fixed degree has an added factor O(h^a). Truncate all degree≥M terms in total variation at O_k(h^(aM)) for fixed M>1/a. In every lower-degree term, the largest jump marked originally is still a valid smoothing coordinate, with an integer coefficient bounded by M+1 and all other shifts O_(k,M)(v). The same smoothing upper bound and centered cap say its sum with the original k pin weights is O_(k,M)(h). Thus the extra translates cost o(h). This also gives o(h) for repeated-index errors when summing the ordered addresses, by keeping their extra pin factors. All these steps use only the centered cap; no differentiability is inserted into (1).

## 3. The void inversion contracts the slope error

Use finite Bonferroni bounds for μ(A,N=0), dividing the k-th factorial terms by k!. From (1) both endpoint errors tend to zero with the Bonferroni order, since (D+kE)λ^k/k! is summable. Consequently

    limsup | μ(A,N=0)/h − μ(A)/h − D|I|(e^(−λ)−1) |
       ≤ E |I| λ e^λ.                                         (2)

On the other hand, on N=0, S is the independent sum of the Y-head and post-Z tail. The void probability is e^(−λ)+o(1) by Mertens. Removing post-Z shifts larger than εh costs O_(x,I,ε)(h(1−b))+o(h) in the local window by the upper Palm bound. For the small shifts, use the assumed diffuse Y-head tangent and ε-expanded/contracted intervals. Their unconditional probability deficit is O(1−b)+o(1), since the sum of 1/p from Z to 1/h tends to −log b and the tail beyond 1/h is o_P(h). For each fixed ε, first let b↑1, then let ε↓0. In this order the local normalized void mass differs from e^(−λ)D|I| by an error tending to zero. Combining with (2), and testing [0,t] or [−t,0] with 1≤t≤2 uniformly in t, yields

    E ≤ E · log(1/a)/a.

Every radius is t h for such t and a dyadic h, so the E here is the full two-sided limsup. For a>30/43 one has log(1/a)/a < log(43/30)·43/30 < 0.517 <1. Hence E=0. This makes the fixed-power test genuinely two-way across the stated short-prime range; it does not exclude positive D.
