# The full Smith spectrum of an ordinary phase-order overlap

This upgrades [the phase-order pooling and overlap length](https://github.com/eliottcassidy2000/math/blob/6ca92d1f8a8563a72d65acc9cec03aa3aafb8d72/research/hadamard-bsd-phase-order-pooling-mixed-gluing-defect.md) from a total to every precision, including the named graded annihilator. The theorem is for an ordinary scalar regular jet, not the mixed-family transfer in the BSD preprint.

Let D be the full divided-power order of width t over an unramified DVR O of residue characteristic p. For a nonempty set S of distinct residue nodes, let L(S) be the span of X^a exp(αX), a≥0, where α lifts a node in S. Lifts do not affect the span since exp(pβX) is an integral polynomial in X. For subspace S this is its phase order, but module pooling allows arbitrary node sets. Write P_S(T)=∏_(s∈S)(T−s) over the residue field. Fix e≥0, and let k be the *least* integer with v_p(k!)>e.

For two named sets S,T whose union is U, the number of Smith exponents ≤e for the inclusion L(S)∩L(T) in D is exactly

    min(t,k|S|) + min(t,k|T|) − min(t,k|U|).

Equivalently the Smith spectrum of the intersection is the multiset sum of the separate spectra **minus the spectrum of the pooled module**. Equivalently at precision p^D_0, its missing digits are the separate missing digits minus the pooled missing digits, with each individual exponent clipped at D_0. The generated algebra is different, and for subspaces sees their sum instead of the union.

## Why the intersection is strict at every precision

For a lattice L in D put G_e(L)=(p^(−e)(L∩p^eD)+pD)/pD, viewed in D/pD. Under the coefficient pairing with polynomials of degree <t, the [Hermite diagonal basis](https://github.com/eliottcassidy2000/math/blob/28b5416418b5003dea928f7f96c4c20fe14f5fa5/research/bsd-phase-bank-hermite-factorial-smith-spectrum.md) shows that
```
G_e(L(S))^⊥ = { polynomials of degree <t divisible by P_S^k }.
```
Indeed a block T^b P_S^m represents derivative order m and has pivot valuation v_p(m!); the blocks with m≥k generate precisely that monic polynomial ideal in the truncated polynomial space, without reducing the product modulo a further polynomial. This keeps the actual residue nodes, not just their counts.

Now the annihilator of G_e(L(S))+G_e(L(T)) is the intersection of the two spaces of truncated multiples above. Its divisibility condition is by lcm(P_S^k,P_T^k)=P_U^k. Thus this graded sum is exactly G_e(L(U)). In particular the dimension of the intersection of the graded subspaces is the stated rank formula. We always have
```
G_e(L(S)∩L(T)) ⊆ G_e(L(S)) ∩ G_e(L(T)).
```
There can be no strict inclusion at even one e: the sum over e of codimensions for any lattice is its finite index length, and the exact sequence for intersection and sum, with L(S)+L(T)=L(U), gives exactly the sum of the candidate codimensions. Each inclusion gives a nonnegative error, so all errors vanish. This also identifies the **named** annihilator of the overlap at grade e: it is the sum of the two degree-<t spaces of multiples of P_S^k and P_T^k. Pulling grades through intersections without the strict-sum and total-length checks would not be justified for arbitrary lattices.

For two distinct binary phase lines at width seven, the separate orders each have exponents (0,0,0,0,1,1,1), the pooled order has (0,0,0,0,0,0,1), and the actual intersection has (0,0,1,1,1,1,1). The common fixed node alone has exponents (0,0,1,1,3,3,4), so the overlap contains seven extra digits beyond the common-node lattice. The first precision clip shows no difference; the cumulative advantage at precisions 2, 4, 8 and 16 is 0, 3, 6 and 7 digits respectively. This distinction parallels the [named endpoint rather than merely total-length test](https://github.com/eliottcassidy2000/math/blob/015fd0aa0d8593fab130e4bee2bb619949fb58c2/research/cauchy-bsd-three-divisor-last-power-two-corner-smith.md), but neither the spectrum nor the named ordinary annihilator asserts that the BSD manuscript uses this particular module.
