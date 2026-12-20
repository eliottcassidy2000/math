# Admissible mask entropy extracts a globally admissible full-union subbank

The [joint-wheel witness lemma](https://github.com/eliottcassidy2000/math/commit/c15315cab988c7797ad9e9cf0059af4a00fe8710) guarantees common holes up to a cutoff. A choice of cutoff proportional to the mask entropy turns this into **all-prime** admissibility after thinning once more.

Let a binary bank have \(A\) globally admissible masks and at most \(m\) sites in the union of each named guard's two options, with \(m\) fixed. As \(A\to\infty\), there is a subbank of at least
\[
 \left(\frac{\log 2}{1+m\log 2}-o(1)\right)\log_2 A
\]
guards whose full union is globally admissible. No span or disjointness assumption is needed for extraction. If the original guards are disjoint, the subbank is disjoint and lies in the same span. This is extraction of the free **guards**, not a promise that all their options extend to globally admissible masks in the original bank.

**Proof.** Write \(L=\log_2 A\). For each admissible original mask pick its lexicographically first omitted residue at every prime up to \(z\). That supplies at most \(\prod_{p\le z}p\) joint witnesses. Some witness is taken by at least \(2^{L-\vartheta(z)/\log 2}\) masks. The entire fiber of masks that omit that witness is a subcube, so at least \(L-\vartheta(z)/\log 2\) of its guards are free. Take any
\[
 k=\min\big(\lfloor z/m\rfloor,\ \lceil L-\vartheta(z)/\log 2\rceil\big)
\]
of those free guards whenever this is positive. Their full union omits the witness at all \(p\le z\). For \(p>z\), it has fewer than \(p\) sites and cannot cover the wheel, regardless of how its residues are arranged. By the prime number theorem \(\vartheta(z)=z+o(z)\); choosing \(z=m(\log 2)L/(1+m\log 2)\) balances the two constraints and proves the bound. An elementary \(\Omega_m(L)\) form needs only Chebyshev's bound \(\vartheta(z)=O(z)\).

For strict five-gap patches \(m\le8\), this retains \((0.10590\ldots-o(1))L\) guards (the exact factor is \(1/(8+1/\log 2)\)). Thus the mask-capacity theorem can equivalently be viewed as a constant-factor comparison between two quantities at fixed span: logarithm of mask count, and largest size of a full-union admissible subbank. The small-prime witnesses are a compression of shared compatibility; the large primes are settled by counting physical sites. Neither part gives consecutive-prime realization.
