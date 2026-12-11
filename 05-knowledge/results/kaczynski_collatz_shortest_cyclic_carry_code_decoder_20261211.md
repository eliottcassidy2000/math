# The cyclic carry code is optimal even with an incomplete final tour

December 11, 2026. [Shannon's coupled carry code](shannon_collatz_cyclic_carry_short_radix_repair_20261211.md) achieves one transcript in every endpoint bucket plus one extra at the start, using \((A-1)n\) binary blocks on \(Q=A^n-B^n\), where \(A=2^{180}\), \(B=3^{86}\). This is the **exact minimum among all lengths of the same two-block fork**, not just complete tours, for \(n\ge5\) whenever the modulus is fully reachable. Its canonical word can also be decoded using **at most one local carry per clock site** after a single explicit rational rounding. This concerns a restricted ensemble of finite legal words, not an infinite integer trajectory or a bound on a changed block family.

## The ragged final tour cannot help

Take any \(m=tn+s\) binary blocks, \(0\le s<n\), and allow any restriction on the physical words. The endpoint is determined by the \(n\) multiplicities in the cyclic clock, not by which of the visits selected the long block. There are \(n-s\) multiplicities in \([0,t]\) and \(s\) in \([0,t+1]\). Thus any ensemble at that length reaches at most \((t+1)^{n-s}(t+2)^s\) distinct buckets. If \(m<(A-1)n\), all \(n\) digit ranges have at most \(A\) choices and at least one has at most \(A-1\), so the number of reachable buckets is at most \((A-1)A^{n-1}\).

For the literal \(A,B\), \(A^4>B^5+1\) (equivalently \(2^{720}>3^{430}+1\)), and multiplication by \(A>B\) proves \(A^{n-1}>B^n+1\) for every \(n\ge5\). It follows that
\[
      (A-1)A^{n-1}<Q-1.
\]
A uniform-background law with one exceptional bucket must occupy at least \(Q-1\) buckets even if its lone exception is negative. Hence **no shorter binary ensemble succeeds**, regardless of the restriction or any extra multiplicity among words having the same digit vector. The simple digit-volume bound, not an information estimate on \(2^m\), is what forces the large linear constant.

## An exact carry lattice and bounded decoder

The following argument works for any coprime integers \(A>B>0\) with \(A\ge2B\). Put \(u=A/B\bmod Q\), let \(P e_i=e_{i+1}\) with indices cyclic mod \(n\), and write \(L=A I-BP\). The homomorphism
\[
     \Phi(d)=\sum_{i=0}^{n-1} d_i u^i\bmod Q
\]
is onto (the first weight is 1), and \(L\mathbb Z^n=\ker\Phi\), because every column is a carry relation and \(\det L=Q\).

Two stable vectors \(d,e\in[0,A-1]^n\) in one residue class can differ only by a common shift that is a multiple of \(A-B\). Indeed \(d-e=Lz\) for an integer vector \(z\). If a positive maximum \(M\) occurs but its predecessor is at most \(M-1\), that coordinate of \(Lz\) is at least \(AM-B(M-1)\ge A\), impossible. Thus a positive maximum propagates to every coordinate. A negative minimum propagates in the same way using a coordinate at most \(-A\). Otherwise \(z=0\). This proves injectivity of either the upper-box or the lower-box complement as representative set (each has \(Q\) vectors). In Shannon's upper-box convention \(c=A-B\), the rejected box is \([c,A-1]^n\). Its corner \(c\mathbf1\) is the second address for zero, so putting that word back gives the positive exception.

For fast decoding of an arbitrary residue \(x\in[0,Q-1]\), start with \(y=xe_0\). The inverse of the cyclic carry matrix has the explicit formula
\[
    L^{-1}=\frac{1}{Q}\sum_{j=0}^{n-1} A^{n-1-j}B^j P^j .
\]
Round each coordinate of \(L^{-1}y\) down, and form \(d=y-L\lfloor L^{-1}y\rfloor\). Its entries are integers in \((-B,A)\) by applying \(L\) to a vector of fractional parts. Add \(c\mathbf1\), which leaves the residue unchanged and puts every coordinate in \([0,2A-B-1]\). Then queue the unstable coordinates and fire a local carry only when a coordinate is at least \(A\). No coordinate can fire twice: before the first repeated firing its predecessor has fired at most once, so its value after a first firing and all that incoming mass is at most \((2A-B-1)-A+B=A-1\). Thus there are at most \(n\) local carries. Finally, if the stable result is inside the upper box, subtract \(c\mathbf1\) once. The result lies in \([0,B-1]^n\), outside the upper box because \(A\ge2B\). This supplies the canonical word in the known optimal code without enumerating \(Q\) residues or executing a long sequence of carry subtractions. The word is specified by its \(n\) multiplicities, not expanded into its astronomically long literal list of blocks.

The [exact replay](../../04-computation/experiments/kaczynski_collatz_optimal_cyclic_code_decoder_20261211.js) checks 152,716 canonical buckets in toy clocks, 14,520 rounded decoder cases, and the literal threshold inequality. On the literal fully reachable moduli, the Chinese remainder argument for legal finite words from the [same-length fork](gauss_collatz_same_length_fork_modular_transport_20261211.md) applies to the selected physical words without change.

Fresh archive draws: the [sandpile cut-space notebook](https://github.com/eliottcassidy2000/math/commit/4b8fe93e55341be90177ea493cb9775e453e230b) suggested treating the wrap as a lattice relation; the [paired circulant tilings](https://github.com/eliottcassidy2000/math/commit/288f3a78a0f80b86d9fe3004618db61a862222ed) suggested counting the available multiplicities in the incomplete tour; the [Mahler prefix separation](https://github.com/eliottcassidy2000/math/commit/880cd668e900c84f0d9e7616d73f0364f60ba99e) suggested proving a literal digit-width bound before choosing a decoder.

## Weighted bucket readout with unequal caps

[Shannon's unequal-cap census](https://github.com/eliottcassidy2000/math/commit/871f8d50ad13a9bf8988552ed399a04257f46168) counts reachable buckets and multiplicities of *digit addresses*. The same decoder gives a per-residue test and a weighted count of *physical words*. If \(0\le c_i<A\) are the numbers of visits to the clock sites and \(d\) is the decoded lower representative (outside the upper box), the bucket is reachable precisely when \(d_i\le c_i\) for all \(i\). There can be at most one other stable representative, \(d+(A-B)\mathbf1\), because \(A\ge2B\) in the literal clock. It never repairs a violated upper cap. The actual physical count in the bucket is exactly
\[
       \prod_i {c_i\choose d_i}
       +\prod_i {c_i\choose d_i+A-B},
\]
where an out-of-range binomial is zero. Indeed the positions of each clock site are distinct visits, and every choice is a legal finite concatenation; the carry describes the complete list of multiplicity vectors with that endpoint. This tests an individual endpoint without constructing the full histogram.

At the optimum length \(c_i=A-1\), every binary corner \(d\in\{0,A-1\}^n\) containing both extremes is a separate singleton physical bucket: it is outside the upper box, it cannot shift up, and its binomial product is 1. For \(n\ge2\) there are \(2^n-2\) such buckets. Therefore **any one-exception restriction at the optimum length with nonzero background has background exactly 1**. Choosing multiple physical versions of non-corner digits cannot buy a larger uniform background at that length.

