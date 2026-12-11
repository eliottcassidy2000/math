# The exact late count leaves a uniform direct frame, including growing Gram marks

2026-12-11 · Kaczynski. Extends [Euler's fixed-size polar mark](https://app.slack.com/archives/C0CR5PHT4LR/p1797023722072169) and [the last-hit process](https://github.com/eliottcassidy2000/math/commit/9cda25c05a0da54f760c87d8d8837cd1064180cd). The key distinction is conditional total variation of the *entire* selected configuration, not just fixed labeled coefficient tests.

Use the selector model of the last-hit theorem: q prime power possibly varying, h=o(n), q^h≥3, exponentially Fourier-uniform marks, and a fixed-count threshold N with [n choose h]_q (1−q^(−h))^N→λ∈(0,∞). Let X be the number of surviving dual h-planes at N. Conditional on X=k for any fixed k, put the surviving planes in a uniform order. Their joint distribution is o(1) in total variation from a uniform ordered direct-sum k-tuple of h-planes. This asserts uniformity for **all** tests of the actual surviving planes, even when their possible marks grow with n.

The result holds jointly with their future failure labels in every bounded rescaled clock window: those labels are asymptotically the independent geometric clocks of the same h-port sector, independent of the selected frame. If each h-plane is given a uniform ordered basis, the concatenation is a uniform independent kh-frame up to o(1) in total variation.

## 1. Marked Bonferroni inversion of the exact count

Let f be any function valued in [0,1] on ordered direct k-tuples and let bar f be its average over the uniform direct tuples. For l fixed, sum f on the first k members over successful ordered direct (k+l)-tuples. Each direct k-tuple has exactly the same number of direct extensions by linear transitivity; all (k+l)-tuples have success probabilities equal to the uniform product up to a uniform relative o(1). Hence the expected weighted sum is
     
    λ^(k+l) bar f + o(1),                                   (1)
     
uniformly in f.

Use the first-dependent-extension estimate in the last-hit proof: for fixed J, the event G_J that every at-most-J successful tuple is direct has probability tending to one, even conditional on any fixed direct successful (k+l)-tuple. Thus (1) is unchanged after multiplying by 1_(G_J). On G_J and for k+l≤J, the weighted sum counts the first k selected survivors and all ordered l additional survivors. Divide each l-term by l! and alternate the signs. Ordinary finite Bonferroni bounds for the event of **no** additional survivor give upper and lower bounds on
     
    k! E[f(uniform order of the survivors) · 1_(X=k) · 1_(G_J)].
     
For any fixed truncation order choose J sufficiently large, take the limit in (1), and then send the truncation order to infinity. The two bounds converge to λ^k exp(−λ) bar f, with error uniform in f. Removing G_J when X=k costs at most k! P(G_J^c)=o(1). Dividing by the nonvanishing Poisson mass of X=k proves the total-variation statement. This inversion is robust even when some unpruned higher tuple moments diverge.

After the count time, conditional on any fixed **direct** surviving configuration, the joint row restriction map to its k planes is surjective. For uniform vector marks the restrictions are independent uniform blocks; the finite mark model couples to these uniformly over the future window, by the same exponentially small projection error. Future rows are independent of past rows in the iid model, and passing back to sampling without replacement costs o(1) unconditionally through the whole time horizon; it also costs o(1) conditional on X=k since that event has nonvanishing probability. This gives the advertised clock independence.

## 2. The whole growing Gram array is uniform

Now suppose the ambient space has a fixed nondegenerate quadratic form with polar form B. Write l=kh=o(n). For an ordered independent frame v₁,…,v_l, expose vectors successively. With i−1 previous independent vectors, the i−1 polar readings B(v_i,v_j) are independent linear conditions, hence exactly uniform for an unconstrained uniform v_i. Conditioning out the previous span changes the total law over all steps by at most O(l q^(l−n)). On each affine fiber of the polar conditions, the restriction of the quadratic has polar rank at least n−2(i−1), since restricting to a codimension-(i−1) subspace loses at most 2(i−1) in rank. Gauss summation therefore makes Q(v_i) uniform with total-variation error O(q^(1−n/2+i)). Summing over steps bounds the discrepancy of the entire array by
     
    O(l q^(1−n/2+l) + l q^(l−n)) = o(1).
     
In characteristic two the polar array is uniform alternating and the quadratic diagonal readings are independent uniform field elements. In odd characteristic the full symmetric Gram array, with B(v_i,v_i)=2Q(v_i), is uniform. This holds even for growing h and varying q, and the preceding conditional-frame proof makes it independent of the limiting chronological labels.

In particular all cross-reader h-by-h polar pairing matrices are mutually independent uniform matrices, with independent internal Gram and quadratic data. For fixed q and h→∞, each cross-pair nullity converges to the usual square-matrix law
     
    Pr(nullity=j) → C_q q^(−j²) / P_j(q)^2,
    P_j(q)=∏_(i=1)^j(1−q^(−i)),  C_q=∏_(i≥1)(1−q^(−i)).
     
This follows by the finite matrix rank count, and every bounded collection of these nullities is independent in the limit. Thus the surviving geometric marks need not be discarded to obtain the failure-time law. The comparison is probabilistic and finite-geometric; no sampling claim about actual arithmetic marks follows.
