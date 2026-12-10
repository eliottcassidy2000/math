# Bypass chains: a roots-of-unity threshold for integral gluing

A [theta chain with a terminal bypass](https://app.slack.com/archives/C0CR5PHT4LR/p1796876350897879) can be represented over each sufficiently large odd finite field, uniformly in its length. That does **not** mean those representations glue over a fixed localization of a number field. Over \(K\), the exact width threshold for arbitrarily long chains over some fixed localization is the number \(\omega_K=|\mu(K)|\) of roots of unity in \(K\): width \(D\le\omega_K\) works, width \(D>\omega_K\) does not. In particular over \(\mathbb Q\) the transition is exactly from width two to width three.

## The multiplicative address and the S-unit obstruction

Let \(U=\mathcal O_{K,S}^{\times}\) for a fixed finite set \(S\) of inverted finite primes. A unit-faithful bicircular representation on a chain requires \(D_i\) distinct path gains \(A_i\subset U\) in block \(i\), with all within-block differences units, and a bypass gain \(b\in U\) such that
\[
 b-P\in U\quad\text{for every }P\in A_1\cdots A_k.
\]
These are exactly the local theta cycles and the simple cycles using the bypass; normalization against the singleton basis forces all gains and required differences to be units as in the [theta-block proof](harmonic_bicircular_moore_fiber_bound_and_theta_unit_gluing_20261210.md).

Every product then yields a solution \(P/b+(1-P/b)=1\) in \(U^2\). The products are distinct exactly when their first solution coordinates are distinct. If \(R_U\) denotes the rank of \(U\) modulo torsion, [Beukers--Schlickewei, Theorem 1.1](https://bibliotekanauki.pl/articles/1390978.pdf) bounds the total number of such products by \(2^{16R_U+8}\). On the other hand \(U/\mu(K)\) is a free abelian group and the image of \(A_i\) has cardinality at least \(\lceil D_i/\omega_K\rceil\). In a torsion-free ordered abelian group \(|X+Y|\ge |X|+|Y|-1\), by following a strictly increasing chain of sums from the minimum to the maximum (on finite subsets of a free abelian group, lexicographic order suffices). Hence every unit-faithful chain satisfies
\[
 1+\sum_i\left(\lceil D_i/\omega_K\rceil-1\right)
 \ \le\ |A_1\cdots A_k|\ \le\ 2^{16R_U+8}.
\]
For constant width \(D>\omega_K\), this bounds the possible length for every fixed \(S\). Over \(\mathbb Q\), \(R_U=|S|\) and this even gives a logarithmic-in-length lower bound on the number of inverted primes for width at least three. This is a lower bound, not a matching asymptotic estimate.

In contrast for \(D\le\omega_K\), choose every path gain in \(\mu(K)\), choose the bypass gain 2, and invert primes dividing 2, any difference of distinct roots of unity, or any \(2-\zeta\) with \(\zeta\in\mu(K)\). These are finitely many nonzero algebraic integers, and all path products remain in the same finite group. This one localization works at every length.

## The obstruction is genuinely local-to-global

For every odd residue field of size \(q>2D\), its multiplicative group has a proper subgroup of index two with at least \(D\) elements. Choose each path set inside this subgroup and the bypass outside. Thus a single cofinite set of finite primes has pointwise solutions at **all** lengths, even when no fixed localization glues solutions as the length grows. Residue fields of characteristic two can be removed from the cofinite set. This statement does not rule out gluing one fixed finite chain after inverting a length-dependent set.

For a fixed \(K,S\) the data also give a finite state formulation. Scale one path gain in each block to 1, and scale the bypass accordingly. The product set \(P\) then grows by inclusions and contains 1. With \(E=\{x\in U:1-x\in U\}\), the normalized bypass has \(1/b\in E\) and every intermediate product set lies in \(bE\). For a fixed candidate bypass, the states are subsets of that finite set, the next block is a subset of size \(D_i\) containing 1 with unit pair differences, and the transition is multiplication of sets. This reduces the complete integral test to the binary S-unit equation and finite state transitions, not to simultaneously choosing gains at infinitely many primes. One may use any complete effective S-unit solver to enumerate \(E\); the cardinality bound alone is not an enumeration algorithm.

## Sharp small uniform localizations

* Over \(\mathbb Q\), width two is realized by path gains \(\{\pm1\}\) and bypass 2, inverting only 2 and 3. Both primes are necessary: \(\mathbb F_2^\times\) cannot host two paths, and \(\mathbb F_3^\times\) gives no bypass.
* Over \(\mathbb Q(i)\), width four uses \(\mu_4\) and bypass \(1+i\). The bypass differences are \(i,2+i,1,1+2i\), up to matching their roots; the latter nonunit norms are 5. Invert exactly the primes above 2 and 5. They are necessary because their residue alphabets have too few multiplicative slots even for one block plus bypass.
* Over \(\mathbb Q(\omega)\), \(\omega^2+\omega+1=0\), width six uses \(\mu_6\) and bypass \(1-\omega\). Its six differences have norms \(1,7,7,1,4,4\); the within-root differences use only primes above 2 and 3. Invert exactly primes above 2, 3, and both primes over 7. The residue sizes \(4,3,7\) make each necessary already for a single block with bypass.

The cyclotomic torsion in the ground field is thus exactly what determines whether repeatedly making the same local contact can have a uniform integral realization.
