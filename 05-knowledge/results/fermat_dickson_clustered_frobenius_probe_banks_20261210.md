# Dickson's conjecture for clustered arithmetic conductor probes

The [earlier sparse probe construction](fermat_conductor_frobenius_optimal_sparse_probes_20261210.md) chooses its primes one by one by Chebotarev. This note isolates a stronger *bounded-diameter* problem for the same arithmetic marks, connected to the open [Dickson target on Conjectures.io](https://conjectures.io/problems/dickson-dickson-conjecture). It proves the exact local diameter bound and a conditional realization, not Dickson's conjecture or a property of the Habiro scalar image.

Let \(L/\mathbf Q\) be finite abelian with conductor dividing \(M_0\), and prescribe \(r\) labeled Frobenius values \(\sigma_i\in\operatorname{Gal}(L/\mathbf Q)\), together with exact depths \(v_p(q_i-1)=d_i\) if desired. For each \(i\) these conditions are compatible iff some unit residue \(a_i\) modulo
\[
 M_1=\operatorname{lcm}(M_0,p^{1+\max_i d_i})
\]
restricts to \(\sigma_i\) in \(L\) and has the prescribed depth (omit the \(p\)-part enlargement if no depths are specified). This follows from the cyclotomic description of the Artin map over \(\mathbf Q\). Enlarge \(M_1\) to a multiple \(M\) of every prime at most \(r\); lift the residues to units modulo \(M\), using the CRT for new primes.

For **distinct fixed** unit residues \(a_i\bmod M\), let \(g\) be their largest cyclic gap. Every collection of integer representatives has diameter at least \(M-g\). Conditional on Dickson, infinitely many prime collections have diameter **exactly \(M-g\)** and all prescribed marks. Without requiring the chosen classes to be distinct, one can still choose distinct offsets of diameter \(<rM\), and Dickson gives infinitely many corresponding prime collections.

## Why the local bound is exact under Dickson

Any interval of representatives of length \(<M\) misses a cyclic gap of size at least \(M\) minus its length. Conversely cut after a largest gap and use the representatives along the retained arc; their span is exactly \(M-g\). A span \(\ge M\) cannot improve this. For repeated residues simply place the \(r\) offsets in successive intervals of length \(M\), retaining their residues.

Take the linear forms \(M n+b_i\) for these distinct offsets \(b_i\). For a prime \(\ell\mid M\), every \(b_i\) is a unit at \(\ell\). For \(\ell\nmid M\), there are at most \(r\) forbidden values of \(n\bmod\ell\), and \(\ell>r\) by construction. Thus the forms are admissible, including when prescribed depths differ. Dickson's conjecture would produce infinitely many common prime values. Translation by \(Mn\) preserves their diameter and every residue mark. This is a fixed finite-bank statement; the diameter may grow with the bank or its depth.

## Two concrete checks

For the two order-three cyclotomic characters of conductors 7 and 13, take mod-three discrete logs with generators 3 and 2 respectively. Restrict to probe primes \(q>3\) with \(q\equiv2\pmod3\), hence \(q\equiv5\pmod6\). Taking offsets \(5,11,17,29\) modulo \(546=6\cdot7\cdot13\) gives the projective rows \((1,0),(1,1),(1,2),(0,1)\) in that order. The exact minimum width for the four projective directions is **24**. Indeed a smaller span would have to be exactly 18, forcing four consecutive \(5\bmod6\) representatives; the following finite residue test rules that out (it requires no primality test):
\[
 x=5,11,\ldots,545,\qquad
 \#\{[\chi_7(x+6j),\chi_{13}(x+6j)]:0\le j<4\}<4 .
\]
In this replay ignore residues not units mod 91 and the zero vector; compute each nonzero row by trying powers of 3 mod 7 and 2 mod 13. The four offsets themselves are primes; another exact bank is \(14747,14753,14759,14771\), from \(n=27\). The conditional content is infinitude of width-24 banks, not their existence.

For mixed depths alone, \(54n+31\) and \(54n+37\) are admissible because the offsets are units mod 54, and have exact \(3\)-depths 1 and 2 respectively. The width is 6, optimal for a pair of distinct odd primes that are both \(1\bmod3\). This illustrates how a fixed diameter can retain two different exact conductor depths. No external submission or resolution of the catalog problem is asserted.
