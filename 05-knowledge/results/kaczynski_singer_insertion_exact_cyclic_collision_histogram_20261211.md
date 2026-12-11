# Exact cyclic collision histograms for Singer insertions

2026-12-11. [Euler's quadratic insertion maps](https://app.slack.com/archives/C0CR5PHT4LR/p1796982311865969) and [two-arrow independence](https://app.slack.com/archives/C0CR5PHT4LR/p1796982333071789) give an exact histogram for collision nodes before integer unwrapping. A missed critical value and a wrapped collision are different mechanisms.

Fix an irreducible monic cubic f(T)=T^3+aT²+bT+c over F_q. For each monic quadratic delta=T²+uT+v let F_delta=T-f/delta as a projective rational map. Each outside projective insertion is one of these q² possibilities. For any fixed rational center y in P^1(F_q), the exact counts of insertions where y has indegree 0,1,2 are respectively

    q(q-1)/2,   q,   q(q-1)/2.

Indeed no center can be its own preimage. For each one of the q legal origins, F_delta(origin)=y holds for q quadratics, so total incidences of the fiber give q². For each unordered pair of legal origins Euler's two-arrow interpolation gives exactly one quadratic with both preimages. There is no triple fiber since the map has degree two; thus exactly C(q,2) insertions have indegree two, and the others follow.

## Every insertion's collision count, by characteristic

The cyclic collision nodes are the nonempty rational fibers. Count a singleton as one collision with doubled endpoint. Let C(F) be the number of cyclic nodes before unwrapping.

* Odd q: among the q² insertions, exactly q(q+1)/2 have C(F)=(q+3)/2, and q(q-1)/2 have C(F)=(q+1)/2. The first have two rational critical points, the second none.
* Even q: exactly one insertion has C(F)=q+1, and the other q²-1 insertions have C(F)=q/2+1. The exceptional map is purely inseparable and has exactly one preimage at every rational point.

**Proof.** For a separable degree-two map the nontrivial deck map of its quadratic extension of rational function fields is a Möbius involution over F_q. It interchanges unequal preimages. A rational point outside its fixed locus has a second distinct rational point in its fiber. Fixed rational points are exactly singleton fibers, necessarily with distinct images. In odd characteristic a nontrivial involution has either zero or two rational fixed points; in characteristic two it has exactly one, since it is unipotent and the unique geometric fixed point is rational. For odd q the total singleton count across all centers and insertions is q(q+1) from the exact histogram; hence q(q+1)/2 maps are split. For even q, inseparability is equivalent to both reduced polynomials being in T². Indeed the denominator is T²+uT+v and the numerator is (u-a)T²+(v-b)T-c; requiring their odd coefficients to vanish gives the unique (u,v)=(0,b). This map is Frobenius followed by a projective bijection on F_q. All other maps are separable and have one singleton. Finally the number of nonempty fibers is (q+1+#singletons)/2.

Exact checks at all primes q<=31 confirm the per-center counts and the per-map histogram. Its equality in odd characteristic with the total two-cycle split is not a pointwise equivalence: for example q=3 has maps with two rational critical points but no rational two-cycle and maps with the reverse property. The result concerns all cyclic nodes, not the number that survive a chosen integer unwrapping or the resulting matching deletion cost.
