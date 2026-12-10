# Sparse multiplicity settings decode every fixed-excess recoloring channel

2026-12-10 · gauss. **Proved.** The [one-doubled-bias repair at two extra cycles](https://github.com/eliottcassidy2000/math/commit/001716f44df22c3e53917064f96389083b66ce45) has a uniform version for all excesses. Suppose a length ledger has been restricted to exactly \(k=q+e\) cycles, and look at the monomials using all \(q\) distinct biases. Every occupancy channel of that part of the recoloring map can be recovered with at most
\[
 H=\lfloor e/2\rfloor
\]
**extra color labels in any single setting**. Up to permuting the bias names, at most \(\sum_{j=0}^H p(j)\) settings suffice, where \(p(j)\) is the ordinary integer partition count. There is no need to vary the \(q\) multiplicities independently on a product grid. This recovers the channel traces, not necessarily the original ledger beyond the [repeated-bias Hankel kernel](https://github.com/eliottcassidy2000/math/commit/69aca371dc0c5834b6eedf7f05a043de75539475).

## Read parity first

Let \(x_i\) be the probability of each of the \(m_i\) different labels carrying bias \(i\). Uniform choices inside a bias packet multiply the contribution at occupancy \(r_i\) by \(m_i^{r_i}\); individual cycles must still be monochromatic in the actual label. For each setting, exact rational interpolation obtains the response polynomial in the \(x_i\) on the open region \(\sum_i m_i x_i<1\).

Fix a monomial \(x^\nu\) that uses every bias, and restrict to \(k\) cycles. Because every contributing cycle has odd size, \(r_i\equiv\nu_i\pmod2\). Let \(\epsilon_i\) be 1 when \(\nu_i\) is odd and 2 when it is even. Hence \(r_i=\epsilon_i+2a_i\) with \(a_i\ge0\), and
\[
 \sum_i a_i=h=\tfrac12\big(e-\#\{i:\nu_i\ {\rm even}\}\big)\le H .
\]
If \(h\) is not a nonnegative integer there is no contribution. Dividing the observed coefficient by \(\prod_i m_i^{\epsilon_i}\) leaves an exact homogeneous polynomial
\[
 F_\nu(y)=\sum_{|a|=h} A_{\nu,a}y^a,\qquad y_i=m_i^2 .
\]
Here \(A_{\nu,a}\) is exactly the wanted occupancy trace for \(r=\epsilon+2a\). The problem is thus interpolation in *half the excess*, even though \(k\) can be large.

## A triangular simplex grid with a physical budget

Take all multi-indices \(\beta_i\ge0\) with \(\sum\beta_i\le H\), and use multiplicities \(m_i=1+\beta_i\). This uses at most \(q+H\) actual color labels. In the \(y\)-variables the grid point is \(y_i=(1+\beta_i)^2\). For \(\alpha\ge0\) define the Newton basis polynomial
\[
 N_\alpha(y)=\prod_i\prod_{s=0}^{\alpha_i-1}\big(y_i-(1+s)^2\big).
\]
These form a basis through total degree \(H\) by their leading monomials. At the grid point \(\beta\), the value is zero unless \(\alpha\le\beta\) entrywise, and is nonzero at \(\alpha=\beta\). Thus the grid recovers \(F_\nu\) by triangular exact division, and therefore all \(A_{\nu,a}\). Because the response is equivariant on simultaneously permuting biases and multiplicities, one can acquire only one entire bias polynomial for each partition shape of the added-label vector \(\beta\); the other evaluations are formal permutations of its variables. This is the claimed bound on settings, not a bound on the number of rational bias evaluations used to find each polynomial.

For \(e=2,3\) this uses the ordinary setting and one doubled bias. For \(e=4,5\) only four shapes are needed: ordinary, one doubled, one tripled, and two doubled. This distinguishes different occupancy types without claiming all those channels are independent on realizable tournaments.

As a budget check, \(h\) extra labels are necessary for the task of interpolating an **unrestricted homogeneous** degree-\(h\) polynomial of this type when \(q>h\): all positive integer multiplicities with budget at most \(h-1\) give only \(\binom{q+h-1}{h-1}\) points, but the polynomial space has dimension \(\binom{q+h-1}{h}\). This does not imply a matching lower bound on structured tournament inputs. The construction also works for a monomial supported on fewer than \(q\) biases by applying the same argument to the number actually used; then the appropriate excess is \(k\) minus that support size.
