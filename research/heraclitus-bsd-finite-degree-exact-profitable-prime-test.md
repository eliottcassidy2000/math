# Finite auxiliary degree: an exact yes/no test for including a prime

The [finite-degree lemma of Kaczynski](https://github.com/eliottcassidy2000/math/blob/30d7f43ffa16657977fdd260c545753e892a33fe/research/bsd-finite-auxiliary-degree-prime-cutoff.md) proves the sharp leading order of the bank and gives a necessary cutoff from just the valuation-zero row. Both outer axes together decide exactly whether the prime's contribution can be strictly positive, **within the uniform termwise all-powers staircase model**.

Fix auxiliary degree h, coefficient precision x>0, jet threshold y>0, and local credit fraction t (t=0.98 in the manuscript). Write D=q+1, let L be the integer block length, and set

    L0 = ceil(2h(x+y)).

Require the full-page degree condition stated in that model. A prime q can have positive credit for some allowed staircase and some L **if and only if**

    D ≤ h  and  D L0 < 2h(h+1)t x.

At equality the best attainable sign is zero, not positive. This is stronger than testing the first row alone. It is not a formula for the maximum positive credit: a bigger, more anisotropic staircase can give a larger surplus inside that window.

## Both named axes give the necessary bound

Write U and V for the smallest admitted exponents of the two pure-axis markers q^U and Phi_q^V. They are positive; no unit clears the kernel. The degree assumption is D V≤h, so every charged page has D coefficient directions in the integral division basis. Let S be the number of omitted exponent cells. The Smith calculation charges D S valuation digits. The two axis segments of omitted cells both start at the origin, so S≥max(U,V) (in fact S≥U+V−1).

For some very large power K, vary the proportions of the two **admitted** pure terms q^U and Phi_q^V. To certify every term up to the required powers, it is necessary that

    L/(2h) ≥ x/U+y/V.

Otherwise the segment of normalized achievable exponents (lambda U,(1−lambda)V) has an open part strictly below both budgets in a power of length LK/(2h). A rational proportion in that part is realized when the internal scale follows a suitable cofinal subsequence. This is a necessary termwise test, not a claim about cancellations in one chosen auxiliary form. It applies to the serial kernel and also to the fused kernel's formal model by taking no q from any substituted Phi factor. It follows that L S≥2h(x+y), hence L S≥L0 by integrality.

The signed contribution after deleting the common factor log(q) is t x/L−D S/[2h(h+1)]. For positivity this requires D L0≤D L S<2h(h+1)t x, and D≤h follows from V≥1.

## The unit simplex is the exact witness for the sign

Use the smallest simplex (q,Phi_q) at block length L0. It omits just the origin, so S=1 and V=1, and the degree cap is exactly D≤h. Since the total exponent in the block is at least (x+y)K, a term below both coordinate budgets cannot survive. In the fused version, substituting first does not change the total number of factors: the reduction factor q and the bracket/diagonal factors are tested against a single pair of budgets. When integer marker powers impose a strict convention, use cofinal K with integral powers and the strict inequalities for a surviving term as in Lemma 15.7. Hence this staircase realizes the displayed positivity test and realizes zero on its boundary.

In the [separate kernel](https://github.com/eliottcassidy2000/math/blob/30d7f43ffa16657977fdd260c545753e892a33fe/research/bsd-finite-auxiliary-degree-prime-cutoff.md), y=n/20 and the exact large-h edge of the profitable interval is t x(h+1)/(x+n/20), rather than the row-only t x(h+1)/(n/20). In the [fused ordinary kernel](https://github.com/eliottcassidy2000/math/blob/3f8404ae8776997c73e590646f8fd8e5e6090128/research/heraclitus-bsd-ch15-fused-anisotropic-slope-optimum.md), one may take y=0.03n+e_n+e_(qn)/q. This second application requires the conditional direct-block transfer discussed there.

For example h=100000, n=1000, x=0.00008, t=0.98 yield in the separate model exactly L0=10,000,016; the row-only and two-axis real cutoffs are approximately 0.1568, so neither allows a prime. To see an actual band edge at similar ratios, take h=100000000 instead: the cutoffs are approximately 156.8; 151 is profitable and 157 is not. The finite theorem is about the sign and is independent of how the later bank inequality spends the positive margin on fixed overhead.

The [Ferrers divisor staircase](https://github.com/eliottcassidy2000/math/commit/e78173e3e7bcbc625bf643de4c8f9dbb74a32a78) is useful here literally: the two marked outer segments can be jointly necessary even when the total-area optimum is not the witness that prices the sign. No statement is made about correlated nonmonomial auxiliary lattices, fixed-power parity exceptions, special cancellations, or the independent truth of BSD.
