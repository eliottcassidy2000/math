# First nonperturbative corrections to the terminal-Pascal density

[Hardy's one-cylinder criterion](https://github.com/eliottcassidy2000/math/blob/c78ab2411615eeed6e567ff4f8836a7b9a201b5b/research/hardy-witt-terminal-pascal-single-cylinders-and-density.md) gives the failure density D as the disjoint union of the maximal cylinders indexed by d≥1: cylinder d has radius measure p^(−Jd−1−v_p(d)) and address d for the variable N+1. This pins down not just an arbitrary number of leading density terms but the first overlap scales.

Let q=p^(−J), T=p^(J+1), U=p^(2J+1+v_p(2)), and define the sum before de-duplication

    B = (1/p) Σ_(d≥1) q^d p^(−v_p(d))
      = (1/p) Σ_(v≥0) p^(−v) [q^(p^v)/(1−q^(p^v)) − q^(p^(v+1))/(1−q^(p^(v+1)))].

The first omitted index is **T+1**. After removing the *entire* first overlap family the first further omission is **U+2**, with a binary exponent different from the odd-prime one. More precisely:

    B − D = q^(T+1)/[p(1−q^T)]
          + q^(U+2)/[p^(1+v_p(2))(1−q^U)] + R,
    0 ≤ R ≤ q^(V+3)/[p(1−q)],
    V = min_(e≥3) p^(Je+1+v_p(e)).

For the remainder bound one may simply use V≥p^(3J+1). In particular all ordinary fixed-order terms coincide with the Lambert-series terms as J grows, but the first double-counting correction is at an index itself exponential in J.

Proof: a cylinder at d discarded by an earlier e has d=e+j p^(Je+1+v_p(e)), j≥1. Conversely every such index lies inside cylinder e; the valuation of d equals that of e. For e=1,2 the two arithmetic families are disjoint (their residues are distinct mod T, which divides U); neither initial e is discarded. Summing the weights of their descendants gives the displayed geometric-series terms. Every other discarded index is at least V+3, so its contribution is bounded by dropping the valuation factor and summing the geometric tail. Since for e≥3 the modulus is at least p^(3J+1)≥U (including p=2,J=1), no other family starts as early as U+2. Both of the first two overlap scales are exact.

For instance at p=2,J=1, naive summation first double-counts index 5; the entire first family is 5,9,13,17,… . The first omitted index not in that family is 18, from the cylinder at 2. This distinction concerns prevalence of a terminal-row test in the supplied two-jet model, not any source-side derivative recovery.
