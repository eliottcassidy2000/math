# How many local digits repair the first Roth carry chart?

The [Roth first-carry projective chart](https://github.com/eliottcassidy2000/math/blob/ec8c4d652c2c4fc1090858aae2e91c238cdb8c05/research/absolute_shtuka_roth_first_witt_carry_projective_slope_exact_locus_20261215.md) identifies the generic degree-p extension and locates exactly where the carry changes from an integral coordinate to a lossy one. The determinant gives the sum of Smith losses. The conductor below gives the **last** loss and an exact repair, even at multiple zeros of the derivative.

## Purely inseparable monogenic change of coordinate

Let A be a domain of characteristic p, B=A[t]/(t^p-a) a domain, and u=H(t), with H' nonzero in B. Put C=A[u] inside B. Over Frac(A), u generates the degree-p extension: u is not in Frac(A) because the Frac(A)-derivation d/dt sees H'. Both B and C are free of rank p over A with their respective monomial bases.

Write L_t and L_u for extraction of the top coefficient in those two bases, extended to the fraction field. Each induces a perfect multiplication pairing on its own order: for a basis variable v with v^p in A, the pairing matrix is identically 1 on the antidiagonal and 0 elsewhere. The exact change of functional is

    L_u(b) = L_t( H'(t)^(1-p) b ).

To prove it, extend scalars to Frac(B) and introduce the second copy of t as t+ε, ε^p=0. The functional L_t then reads the coefficient of ε^(p−1), since the translation has unit diagonal. For 0≤j<p−1, the top coefficient of H(t+ε)^j H'(t+ε) is zero: it is the derivative of H(t+ε)^(j+1)/(j+1), and differentiation in the ε basis has no top coefficient. For j=p−1, replace H(t+ε) by H(t+ε)−H(t), as lower powers contribute zero. The top coefficient is then H'(t)^p. That pth power belongs to A and gives the formula.

Now let I={b∈B : bB⊆C}, the conductor. Because C is self-dual under L_u, the condition bB⊆C is equivalent to L_u(bBC)⊆A. Since BC=B, and B is self-dual under L_t, this is equivalent to H'^(1−p)b∈B. Thus

    I = H'(t)^(p−1) B.

In particular, in the Roth chart A=Fp[S]_(S−s₀), B=Fp[t]_(t−t₀), S=t^p, t₀^p=s₀ with rational center, write m=ord_(t−t₀) H'. The smallest r with (S−s₀)^r B⊆C is exactly ceil((p−1)m/p). Necessity and sufficiency follow because (S−s₀)^r lies in the conductor iff pr≥(p−1)m. This is the largest Smith exponent of the marked inclusion, rather than a bound on the determinant alone. Equivalently the unrestricted base scalar needed to make *all* slope addresses readable has exactly that local exponent.

For H=t^e, 1≤e<p, one can see every Smith entry: the u^j columns are the permutation of t-residues j e mod p with diagonal powers of S of exponents floor(je/p), 0≤j<p. Their maximum is e−1, precisely the conductor prediction m=e−1. For the Roth example F=X²+Y² at p=3, H'=t(1−t²): each of the three bad rational centers has largest Smith loss one, and multiplication by S(1−S²) clears the entire cokernel over F3[S]. The top-coefficient identity simplifies to the literal Newton coefficient read after the named shift.

## What this gives the source translation

At the first higher digit in [M75506:30–36](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L30-L36), subtract the named derivative terms; the remaining carry is H(t) up to a unit on the chart Y≠0. At each marked prime-field center the conductor says exactly what power of its base parameter suffices to transport the **whole** slope module. This is complement to the [filtered Newton code transport](https://github.com/eliottcassidy2000/math/blob/bffa35cedf6642089dc587391198da4392948a47/research/witt_fiber_affine_returns_exact_mixed_newton_code_criterion_20261215.md), which asks whether transport preserves a restricted set of tests, and to the [first higher Witt axis-torsion calculation](https://github.com/eliottcassidy2000/math/blob/605c974487b1d9083f288b23bc402831c6ab1dd9/research/roth_first_higher_witt_graph_exact_vertical_torsion_20261215.md), which takes a different quotient and studies weights. This conductor cannot be used as a unit at its own zeros; multiplying a witness by it may kill the marked evaluation. No claim is made that the released terminal witness is expressible in the first higher chart.

Archive path: [Residue-tree Smith precision](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) → [filtered affine-grid translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md) → [height/comparison problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka); the [5 ledger](https://github.com/eliottcassidy2000/numerology/tree/main/5) was a search cue for the F5 chart example, not evidence. The earlier [first Witt conormal determinant](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3178-squarefree-resultant-tangent-cone-and-first-witt-norm.md) motivated using a top-coefficient functional in a nonreduced tensor square rather than replacing the order by its generic field.
