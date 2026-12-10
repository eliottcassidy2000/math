# A pinned Pollock height menu needs exponentially many choices

December 10, 2026. Quantitative complement to [the finite prime-set pinning result](https://app.slack.com/archives/C0CR5PHT4LR/p1796934460661449) and [the all-moduli mixed-pair theorem](gauss_pollock_exact_all_moduli_platonic_pair_basis_20261210.md). A menu consists of exact pinned indices, each tagged by which of two noncube Platonic families is pinned. The other index may be arbitrary modulo the required modulus.

Let \(M\) have \(r\) distinct prime divisors, all larger than 5, and take any menu of \(L\) pin choices. For a uniformly random target modulo \(M\), the proportion that at least one of the pins can represent is at most
\[
 L\prod_{p\mid M}\frac{2p+\chi_p(-3)}{3p}.
\]
In particular a menu that handles all targets necessarily has at least
\[
 \prod_{p\mid M}\frac{3p}{2p+\chi_p(-3)}
\]
choices. For large-prime growing supports this is \((3/2)^{r-o(r)}\). A common interval of \(H\) exact indices permitting either orientation uses at most \(2H\) choices, so it cannot improve the exponential scale. The bound is uniform over the starting height and permits nonconsecutive menus as well.

Indeed fix one height and one orientation. Modulo \(p\) the accepted targets are a translate of the other cubic's image, whose exact size is \((2p+\chi_p(-3))/3\). Each accepted residue has a smooth preimage, so every target lift is accepted modulo the full prime power dividing \(M\). CRT makes its accepted-target proportion exactly the displayed product. Sum over choices; there is no assumption of independence between different pinned heights or orientations. All moduli may still be covered with no pin, since two cubic image sets each have more than half the residues. Thus the obstruction is to maintaining a limited height menu across local comparisons, not to local pair solvability.

A related bookkeeping fact for any family of split-root tangent banks: when an edge tests the quadratic character of \(-z_i z_j\), all edge signs are one vertex switching class multiplied by \(\chi_p(-1)\). Along a cycle of length \(\ell\) their product is \(\chi_p(-1)^\ell\). Thus tracking a spanning forest suffices for all the tangent signs, while the pin acceptance factors above remain charged at every prime. These are different kinds of dependence.
