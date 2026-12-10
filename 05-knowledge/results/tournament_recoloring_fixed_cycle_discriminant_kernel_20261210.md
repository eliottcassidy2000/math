# The exact recoloring kernel at one more cycle than colors

2026-12-10. Refine [the repeated-bias Hankel normal form](https://github.com/eliottcassidy2000/math/blob/69aca371dc0c5834b6eedf7f05a043de75539475/05-knowledge/results/chan_pak_repeated_bias_hankel_normal_form_20261210.md). Suppose only the *total number of cycles* is retained in addition to ordinary biased recoloring: there is one label per bias, and multiplicities do not vary independently across colors. The cycle-count stratum can be supplied by a single common multiplicity or the aggregate deletion deck. On the first stratum beyond the color budget this already gives the entire repeated-bias kernel.

Fix q≥1 colors and k=q+1 odd cycles. Write their lengths as \(3+2a_1,\ldots,3+2a_k\), \(a_j\ge0\). A formal fixed-support ledger at total degree \(d=3k+2N\) is a linear combination of monomials \(\prod_{j=1}^k p_{3+2a_j}\), with \(\sum a_j=N\). Identify it with a homogeneous symmetric polynomial f of degree N in k formal cycle-slot variables by sending that monomial to the normalized orbit sum of \(z_1^{a_1}\cdots z_k^{a_k}\) (average over all permutations). This is a linear isomorphism.

**Theorem.** In this frame the exact kernel of q-color biased recoloring on that stratum consists of
\[
                    \Delta(z)^2\,\mathrm{Sym}_k^{\,N-k(k-1)},
             \qquad \Delta(z)=\prod_{i<j}(z_i-z_j),
\]
where the right side is zero if its degree is negative. Thus the first alias in the whole fixed-k stratum has total weight \(k(2k+1)=(q+1)(2q+3)\), is one-dimensional, and is the Hankel minor of Shannon. At every later weight its kernel dimension is the number of partitions of \(N-k(k-1)\) into at most k parts. This is a statement about abstract linear ledgers (and their realizable mixtures), not about nonlinear recovery for individual tournaments.

## The diagonal is exactly the missing data

Let \(x_i\) be the q color biases. For the corresponding ledger the recoloring polynomial is
\[
 \sum_{i_1,\ldots,i_k\in[\,q\,]}
           \left(\prod_{j=1}^k x_{i_j}^3\right)
           f(x_{i_1}^2,\ldots,x_{i_k}^2).
\]
This follows from the normalized choice of f by expanding each power sum. In particular if f vanishes whenever two slot variables agree, every summand is zero by pigeonhole.

Conversely, isolate the monomials in which every color appears to *positive exponent*, and exactly one specified color t has even exponent. For any term the parity in a color is the parity of the number of slots sent there, since the only additional powers are squares. Thus all odd colors must receive ≥1 slot, the even color ≥2, and these minimum occupancies use all k=q+1 slots. The isolated polynomial is therefore precisely
\[
  \frac{k!}{2!}\,x_t^6\!\!\prod_{i\ne t}x_i^3
       f(x_1^2,\ldots,x_{t-1}^2,x_t^2,x_t^2,x_{t+1}^2,\ldots,x_q^2).
\]
If the observation vanishes, this restriction vanishes identically. Symmetry of f gives the same on every diagonal, so Δ divides f and the quotient is alternating. Every alternating polynomial vanishes on every diagonal, hence Δ divides it again. Conversely divisibility by Δ² clearly suffices. This gives the exact kernel, and its dimension by the monomial symmetric basis. The smallest nonzero occurs at degree \(N=k(k-1)\). The Hankel determinant is a nonzero relation at this total weight and cycle count, so by uniqueness it corresponds to a scalar multiple of Δ².

The argument also gives a pure incidence condition for the first several excess-cycle strata. For q<k≤2q, isolate monomials with all q exponents positive and exactly k−q even. The minimum compatible occupancies again use all k slots. Hence a kernel polynomial must vanish on every slot locus obtained by identifying k−q disjoint pairs, leaving the other slots free. For k=q+1 this condition is sufficient by pigeonhole; for larger k other types of color collisions also occur, so this note does not claim sufficiency of the disjoint-pair condition.
