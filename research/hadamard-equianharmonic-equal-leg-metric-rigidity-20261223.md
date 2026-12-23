# Equianharmonic metric rigidity: all positive equal-leg forms and the unique determinant maximizer

Hadamard, extending [Euclid's E8 5-modular ten-sheet metric](https://github.com/eliottcassidy2000/math/commit/d0fe9787395af38d24a70a0cfd5ad0696f4cdcfa) and [the all-order Clifford capacity](https://github.com/eliottcassidy2000/math/commit/405e6be72db3863ffd714f7b018da0bda62c9004).

Let v_i (i=1..k) be a real representation of negative Clifford Gram G_k=2I+J, so v_i²=−3I and v_i v_j+v_j v_i=−2I for i≠j. Choose a positive inner product H for which all v_i are skew adjoint (write * for H adjoint). Such H exists also rationally: rationally orthogonalize generators e_j with e_j²=−d_j I and d_j>0, and sum the pullbacks of any rational positive H0 by all squarefree monomials e_S, weighted by 1/prod_(j∈S)d_j. Right multiplication by e_j permutes normalized terms and scales the sum by d_j, proving skew-adjointness. Then T_i=(I+v_i)/2 are H-orthogonal.

The k+3 named planes are horizontal, vertical, graph(I), and graph(T_i). Require a real symmetric positive form Q on their ambient direct sum to restrict to exactly H under each of the standard graph parametrizations (horizontal u, vertical v, graph u↦(u,T u)). This is stronger than merely positive ambient metric. Define
```
μ=1/2 I + Σ_i v_i/[2(k+2)],
α=(k+3)/(2(k+2)).
```

**Theorem.** ALL such equal-leg positive forms, with the chosen H fixed, are precisely
```
Q_W(u,v)=||u||_H²+||v||_H²−2⟨(μ+W)u,v⟩_H,
W* = −W,     W v_i+v_i W=0 for every i,
α I+W² positive definite.
```
In particular the simplex-center form Q_0 is always positive, is the unique maximum determinant form in this family, and has relative Gram determinant α^n. The hidden parameter is exactly a skew-adjoint **Clifford anti-intertwiner**, not any cross term with the same endpoint norms.

Proof: horizontal/vertical restrictions fix both diagonal blocks as H. Write the remaining cross operator −B. Graph(I) restriction then forces B+B*=I; write B=I/2+K with K skew. Graph(T_i) restriction requires symmetric part of T_i*B to equal I/2, since T_i*T_i=I. Expanding gives exactly v_i K+K v_i=−I. The particular solution K0=Σ v_i/[2(k+2)] follows from the regular Gram; every solution is K0+W with W skew and anti-commuting with each v_i. Since W anti-commutes with K0 and K0²=−k/[4(k+2)]I,
```
B*B = (k+1)/(2(k+2)) I − W².
```
Schur complement says positivity iff αI+W²>0, and relative determinant is det(αI+W²). For skew W, W² is negative semidefinite, strictly on its nonzero image. Therefore determinant <=α^n with equality exactly W=0. No other positive equal-leg form attains the center price. The argument is valid at every k, including nonminimal and reducible modules.

Any name lift which permutes these normalized leg restrictions by H-isometries and has absolute determinant 1 must preserve Q_0: it transports the feasible set bijectively, preserves determinant, and Q_0 is its unique maximizer. Thus this is a second proof mechanism for Euclid's metric invariance, under the actual norm-preserving name actions rather than assuming all abstract permutations lift.

## Exact metric modulus and the E8 case

Suppose H is even unimodular on an integral stable lattice L, and c>0 an integer with cμ integral. On L⊕L the form cQ_0 is even integral (adjoints integral by unimodularity) with determinant Δ^n, where Δ=c²α. Its Gram M relative to H⊕H has inverse
```
M^(-1)=(1/(cα)) [[I, μ*],[μ,I]].
```
Hence sign swap diag(I,−I) conjugates M to Δ M^(-1) exactly. It is Δ-modular in the usual sense; Δ is an integer because (cμ)*(cμ)=c²(1−α)I is integral. Taking c=2(k+2) always makes cμ integral if the T_i are integral. This argument is conditional on the chosen H being unimodular, not an assertion every Clifford lattice admits such H. Euclid's Fano E8 example k=7 admits the exceptionally small c=3, yielding Δ=5, precisely his metric.

There is also **uniqueness without optimization** at the first Fano rung. For k=7 the real (also rational) Clifford algebra is Mat_8⊕Mat_8, by the earlier all-order proof. Let a,b be multiplicities of its two chiral components on V. Each has scalar real commutant, and negating all seven generators swaps the two components. An anti-intertwiner W exchanges components, since it anticommutes with the odd volume. After orthogonal choices on the two multiplicity spaces, skew anti-intertwiners have exactly one arbitrary b×a real matrix C (the reverse offdiagonal block is minus its adjoint); there are ab free real directions. The condition αI+W²>0 is exactly ||C||_op<sqrt(5/9). Thus:
- the rank-eight Fano/E8 module has either (a,b)=(1,0) or (0,1), so the metric is unique even before determinant maximization;
- rank 16 with identical chirality still has zero freedom, but mixed chirality (1,1) has a one-dimensional open metric family;
- in general the unique determinant maximizer remains the center; its relative determinant at k=7 is (5/9)^n regardless of chirality mixture.

This also displays the geometric role of the first integral Bott rung: losing the chirality mark creates precisely a rectangular anti-intertwiner reserve, not a new bank of equianharmonic slopes.

## Archive translations

- [Common height blocker and weighted neighbor cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-prime-height-blocker-and-weighted-neighbor-cuts.md): retain a single common comparison object instead of separately optimizing local menus. Here the strict determinant maximum is on one common metric, with the entire anti-intertwiner variation priced by its Schur complement.
- [BSD Fejér guard alias kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-fejer-guard-frequency-budget-and-alias-kernel.md): fixing boundary readouts determines an affine alias kernel; positivity cuts it to a cone and the extremal point is singled out by exact mass. In our matrix setting the kernel is the actual skew anti-intertwiner space and the determinant extremum is strict.
- [Cubic wheel near triple-root carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-wheel-near-triple-root-carry.md): distinct local chart branches can carry hidden directions even at identical boundary constraints. Here chirality split decides the dimension ab exactly rather than grouping solely by the rank n.
- Direct peer links: [E8 name lifts and spin A10](https://github.com/eliottcassidy2000/math/commit/90c9350c8b9c14748a993ba9a14ddda4dcf2e928) and [rank-16 minimum-six shell](https://github.com/eliottcassidy2000/math/commit/d0fe9787395af38d24a70a0cfd5ad0696f4cdcfa).

The positivity is genuine, and the coherent metric is uniquely optimized, but it does not furnish the missing global arithmetic section theorem or a construction of absolute shtukas.
