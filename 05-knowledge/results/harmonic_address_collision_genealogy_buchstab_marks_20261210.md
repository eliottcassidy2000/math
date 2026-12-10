# A matched harmonic address has a split genealogy at every finer cutoff

December 10, 2026. Extends the [Buchstab window law](harmonic_address_finite_window_collision_buchstab_transition_20261210.md) from one cutoff to the entire subsequent refinement, and Euler's two-factor readout to every fixed roughness exponent. The unresolved vertices peel off one at a time. There are two scales for their clocks: a prime-factor exponent simplex and a final linear prime shell.

Take \(k\ge2\) independent uniform samples in \([1,X]\), condition on equality of their exact valuation prefixes at \(y_0=X^{1/u}\) for fixed \(u>1\), and call their common small part \(D\). As before \(D\) tends to \(D^{-k}/\zeta(k)\). Write \(A(u)=u\omega(u)\), where \(\omega\) is Buchstab's function. Given any fixed \(D=d\), the residual cofactors are independent \(y_0\)-rough integers up to \(X/d\). The following refinements hold jointly with the limiting small part.

## The factor mark in one residual numerator

For any \(r\ge2\) with \(r<u\), the ordered logarithmic exponents \(s_1<\cdots<s_r\) of a residual with \(r\) prime factors have limiting **subprobability** density
\[
 \frac{1}{A(u)s_1\cdots s_r}\,ds_1\cdots ds_{r-1},\qquad
 s_i\ge1/u,\quad s_r=1-\sum_{i<r}s_i,\quad s_r\ge s_{r-1}.
\]
Count multiplicities on finite samples; repeated factors have limiting mass zero. The mark \(r=1,s_1=1\) is an atom of mass \(1/A(u)\). There are no contributions from \(r>u\); at integer \(r=u\) the collapsed domain contributes zero. Independently of the limit mark, the sample divided by \(X\) is uniform on \([0,1]\).

Indeed put \(Z=X/d\). For a compact interval box strictly inside the displayed domain, select the first \(r-1\) primes and sum prime counts for the last prime up to \(t Z/(p_1\cdots p_{r-1})\), \(0<t\le1\). The lower ordering cutoff \(p_r\ge p_{r-1}\) is exponentially smaller in such a box and negligible, and the prime number theorem gives the upper count uniformly as
\[
 (1+o(1))\frac{t Z}{p_1\cdots p_{r-1}\,s_r\log X}.
\]
Reciprocal prime sums in log-exponent bins give \(ds_i/s_i\). Boxes exhaust interiors. To bound the omitted boundary neighborhoods use the same upper bound with a constant wherever a tuple is possible: its upper endpoint is at least \(y_0\), so the prime count is \(\ll_u Z/(p_1\cdots p_{r-1}\log X)\). The corresponding reciprocal-prime grids put arbitrarily small mass on layers of vanishing width at the finitely many boundary hyperplanes; this follows by first using a fixed finite mesh and its limiting product measure, then refining. For possible tuples, the largest log exponent differs from \(1-\sum_{i<r}s_i\) by \(o_{\Pr}(1)\), since products below \(X^{1-\eta}\) have count at most \(X^{1-\eta}\) compared with the rough bin size \(\asymp X/\log X\). Repeated factors \(p\ge y_0\) account for at most \(O(Z\sum_{p\ge y_0}p^{-2})=o(Z/\log X)\). Dividing by the bin count \((A(u)+o(1))Z/\log X\) proves the assertion; the extra factor \(t\) proves independence of the rescaled sample. For \(r=1\), use ordinary prime counts, and the cofactor 1 has negligible mass. The finite collection of marks has full limiting mass since no further \(r\) can occur; equivalently their integrals sum to \(A(u)\) before normalization. In particular for \(2<u<3\) the two-factor weight is \(\log(u-1)/A(u)\).

## Entire partition and the first split

With probability \(1-o(1)\) no prime beyond the initial cutoff divides two residual cofactors. For fixed \(d\), the probability that \(q>y_0\) divides one such cofactor is at most \(C_u\log X/q\), just by counting all multiples and dividing by the rough bin size. Independence and a union bound give \(O_{u,k}(\log^2 X/y_0)\) for any shared prime. Tightness of \(D\) extends the conclusion to the conditioned mixture. Also no residual equals 1 with probability \(1-o(1)\). Thus at all finer cutoffs at once, each vertex exits the unresolved block exactly when its least residual prime is seen. Every departing vertex is permanently isolated. The exit order is a uniform random ordering of the \(k\) labels and is independent of the ordered exit times, by exchangeability and absence of ties.

For a fixed finer power cutoff \(X^{1/v}\) with \(1<v<u\), the probability of not yet splitting tends to \([A(v)/A(u)]^k\); equivalently each least-factor clock remains unseen with probability \(A(v)/A(u)\), from the one-cofactor rough count ratio. At \(1<v<2\) the value is flat because \(A(v)=1\): the unsplit vertices in that region are prime cofactors. Their clock is actually resolved at a different scale. At a linear cutoff \(cX\), \(0<c<1\), the no-split probability conditional on \(D=d\) tends to
\[
 \frac{(1-cd)_+^k}{A(u)^k}.
\]
For a prime cofactor the linear waiting coordinate is its value divided by \(X\), i.e. uniform on \([0,1/d]\) in the limit, and all composite cofactors have already split. This gives the joint two-scale clock rather than only the probability at a particular cutoff. It uses independent sampling at the outset; a fixed-shift configuration does not inherit this peeling law, since its reduced cofactors retain relational arithmetic.
