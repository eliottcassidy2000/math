# Keep the halving word on a Collatz gap chain

Extends the [shared dyadic gap budget](https://github.com/eliottcassidy2000/math/blob/9673692c1b680ae1bc8c866469b97e7b798bfd25/research/collatz-banthia-dyadic-gap-convex-budget-447-periods.md). Replaying Banthia's candidate period list gives **at least 42,172,130,168,344 distinct odd sites at or above twice the minimum** on every listed candidate, compared with the previous width-only lower bound 41,405,578,313,616. This uses the stated trajectory inputs for the candidate list and does not eliminate any listed period.

## Exact integral transport

On a good gap chain of t vertices, write d_j for the j-th positive gap, and a_i≥1 for the common halving exponent on good move i. Put A_j=a_1+...+a_j, and A=A_(t−1). Then all even integral solutions of 2^{a_i}d_i=3d_(i−1) are exactly

    d_j = 2c · 3^j · 2^{A−A_j},  c an integer.

The final equation forces 2^A | d_0/2, since d_(t−1)/2 is integral and 3 is odd. This both proves necessity and constructs the solution with c=1. The primitive vector without the factor 2 has gcd one, since its endpoints are 2^A and 3^{t−1}. In fact the comparison rows in the divided-gap coordinates are saturated: deleting the first or last column gives maximal minors 2^A and ±3^{t−1}. Therefore reductions modulo arbitrary prime powers have precisely the reductions of the one-parameter integral solution family. This is a marked-lift statement about one chain, not about arbitrary choices independently at each prime.

In particular, the least actual width of that word is 2Σ_j 3^j 2^{A−A_j}. Its minimum over all a_i≥1 is C(t)=2(3^t−2^t). The minimum here is in the chain model; it need not be attained by a Collatz cycle. If the number of 2-exponents is known and all exponents are 1 or 2, the width is minimized by placing all 2-exponents first: swapping (1,2) to (2,1) leaves every term but the intermediate term unchanged and halves that term.

## Shared band budget

For k odd sites, s outside [m,2m), there are g=k−s−1 in-band gaps when the band is nonempty. By the [rank graph](https://github.com/eliottcassidy2000/math/blob/35ea5ed9f011535640032cead5f6d21c355ccb27/research/collatz-ordered-gap-graph-dyadic-band-exclusion.md), they form at most B=3s+1 directed chains. Their widths add to less than m. The integer differences C(t+1)−C(t)=4·3^t−2·2^t are strictly increasing. Pad with empty chains and equalize lengths to minimize the width. With g=Bq+r, necessity is

    (B−r) C(q) + r C(q+1) < m < k/[3(h log 2−k log 3)].

The right bound follows from the cycle product and log(1+x)<x. The left side is nonincreasing as s increases: fewer gaps and more available chains only improve the optimum. Replaying all 447 rows of [the source CSV](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv) gives the stated bound; the minimum occurs in the first row.

## Source-side reconstruction analogy

The Lean distance identity [w559687](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M06609.lean) compares two monotone outputs pointwise over one input law. Here the marked endpoint pair plays the role of the common input, and the affine translation cancels only when both endpoints use the same chart. The difference vector then transports on the whole chain. This gives a clean exact test for any proposed tournament dictionary: preserve the *primitive integer solution vector*, not just its rational direction or per-place dimensions, and charge the real width of that same vector. This does not construct a Frobenius comparison or transfer the arithmetic height theorem.
