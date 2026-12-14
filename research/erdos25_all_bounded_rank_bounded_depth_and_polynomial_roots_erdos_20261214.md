# Erdős #25: all bounded prime-support ranks at bounded depth, and all bounded-rank polynomial-root systems

**Theorem.** Select distinct moduli \(m\) and one forbidden residue per modulus, with any finite activation dates \(T_m\ge m\). Write \(A\) for the set avoiding activated rules, and \(A_{\rm H}\) for the avoidance set in profinite Haar space with all rules present from the start.

1. If \(\omega(m)\le k\) and all prime exponents are uniformly bounded, for any fixed finite \(k\), then \(A\) has natural density \(\mu(A_{\rm H})\), with **arbitrary residue labels**. No incidence condition on prime supports is required. More generally, a fixed finite prime core can have a separate finite depth bound.
2. If every label is a root modulo \(m\) of one of finitely many fixed nonzero integer polynomials and \(\omega(m)\le k\), then the same conclusion holds with **arbitrary prime exponents**. One can bound just the rank outside a fixed finite core instead.

This uses the [two-outside-prime packing method](https://github.com/eliottcassidy2000/math/blob/f3ffa5c530afa7cb74fe1e33b3e7e57e90756a42/research/erdos25_two_outside_primes_no_overlap_restrictions_20261214.md), with capacities on every nonempty projected subrectangle, not merely on individual prime coordinates. It does not settle [unrestricted Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Bounded rank and depth: pack on every projected address

Condition on a residue modulo a fixed core period \(B\), and use the outside-prime Haar space. Discard incompatible rows. If any compatible pure-core row exists, both survivor densities in that stratum are zero. Otherwise a row \(e\) is a cylinder \(C_e\) with nonempty outside support \(S_e\) of size at most \(k\). Its measure is \(w_e=1/u_e\), where \(u_e\) is its outside modulus. Allow outside depths at most \(E\). Repeated outside cylinders can be treated as separate rows; no disjointness assumption is used.

For a finite set of rows pack \(0\le x_e\le w_e\). For every nonempty prime set \(I\) contained in some support and every product \(R\) of \(p\)-adic balls for \(p\in I\) of depths \(0,\dots,E\), impose
\[
 \sum_{e:\,I\subset S_e,\ \pi_I C_e\subseteq R} x_e\le \mu_I(R).
\]
Depth zero, the entire coordinate, is allowed. Only finitely many inequalities can constrain any finite row list, since each projection has finitely many ancestor rectangles.

Put \(W=\sum x_e\) and \(Z=\sum (x_e/w_e)1_{C_e}\). Then
\[
 \operatorname{Var} Z\ \le\ ((E+2)^k-1) W.
\]
Indeed, disjoint supports have zero covariance, and incompatible overlaps have nonpositive covariance. For any other ordered pair \((e,f)\), let \(I=S_e\cap S_f\), and on each shared coordinate take the larger of the two nested addressed balls. The resulting rectangle \(R\) is an ancestor of \(\pi_I C_f\). By CRT the joint contribution before subtracting the product of the means is exactly \(x_e x_f/\mu_I(R)\). For fixed \(f,I,R\), every such \(e\) projects inside \(R\), so capacity bounds the sum by \(x_f\). There are at most \((E+1)^{|I|}\) ancestor rectangles and the sum over nonempty \(I\subseteq S_f\) is at most \((E+2)^k-1\). This includes diagonal terms and equal supports. The enlargement to \(R\) is what handles opposite nesting directions on two shared primes: no order on whole rectangles is assumed.

If packed mass is unbounded over finite prefixes, Chebyshev makes finite-prefix Haar survivor mass arbitrarily small. Finite-prefix arithmetic survivor density agrees by periodicity after its finite activation dates. The full arithmetic survivor therefore has density zero and so does \(A_{\rm H}\).

## 2. Bounded packing: cover by finitely many rank-lowering address types, up to a small tail

Otherwise let \(M\) bound the finite packing optima. Finite LP duality and a diagonal limit give rectangle prices \(y_{I,R}\ge0\) and a separate charge \(z_e\ge0\) per row. Their total cost \(\sum_{I,R}\mu_I(R)y_{I,R}+\sum_e w_e z_e\) is at most \(M\), and each row has total covering price at least 1. Explicitly this total is \(z_e+\sum_{\varnothing\ne I\subseteq S_e}\sum_{R\supseteq\pi_I C_e} y_{I,R}\). Prices can be clipped at 1 in every finite dual. Each constraint uses finitely many coordinates, so a convergent diagonal subsequence respects every constraint and every finite partial cost.

At most \(D=(E+2)^k\) terms can occur in a row's constraint. Select every rectangle and individual row priced at least \(1/D\). These selected objects cover all rows, and their Haar costs sum to at most \(DM\).

For a finite initial list of selected objects, keep the individually selected original rows and **all original rows assigned to a retained rectangle** (or incident to it; either convention suffices). Do not instead forbid the projected rectangle. Move all primes occurring in those finitely many rectangle supports into the core, still at bounded precision. Every retained incident row loses at least one outside prime. The same enlarged core can absorb the support of every individually retained row. Induction on \(k\), starting at the bounded periodic core case \(k=0\), gives the natural density and Haar identity for the retained system. This induction applies inside the original fixed core stratum by subdividing it into the compatible enlarged-core classes.

A selected rectangle has outside modulus \(v\) dividing every original outside modulus it covers, including when a coordinate has depth zero. If an omitted row is active by \(X\), its modulus is at most \(X\), hence \(v\le X\). On the original fixed core stratum the rectangle can then contain at most \(X/(Bv)+1\) integers at most \(X\), at most \((1+1/B)X/v\). The same bound applies to each selected individual row using its outside modulus. Thus the omitted arithmetic upper mass divided by \(X\) is bounded by a constant times the tail of the summable selected costs. The omitted Haar mass is bounded by that same tail (times the core stratum probability in the unconditioned space). Let the finite list grow, then average over original core classes. This proves part 1 and does not require any common activation timetable.

## 3. Polynomial labels supply their own bounded-depth reduction

For each polynomial, factor it over the rationals into distinct primitive irreducibles with multiplicities, clearing contents. A nonzero constant polynomial contributes only finitely many moduli. Let \(r\) be the maximum factor multiplicity (at least 1), and exclude the finitely many primes dividing contents, leading coefficients, the relevant discriminants or pairwise resultants. At a nonexcluded prime \(p\), distinct factors have disjoint roots, each root is simple, and at most \(O(1)\) roots lift mod \(p^2\), uniformly in \(p\). Therefore \(v_p(F(n))>r\) forces \(n\) into one of \(O(1)\) root classes mod \(p^2\), for any polynomial \(F\) on the fixed list.

Choose \(Y\) beyond those exceptional primes and the original finite core. Discard rows with \(p>Y\) and \(v_p(m)>r\). At a delayed hit through \(X\) one has \(p^2\le m\le X\). Each \(p^2\) root class contributes at most \(X/p^2+1\le2X/p^2\) integers, and its Haar mass is \(1/p^2\). Thus the discard has upper arithmetic and Haar mass \(O(\sum_{p>Y}p^{-2})=O(1/Y)\). This is an event-loss bound, not a reciprocal sum over all rows.

Move all primes \(\le Y\) into the core. For fixed \(Y\), discard rows with any core exponent greater than \(J\). Their hits belong to the union of the finitely many periodic conditions \(F(n)\equiv0\bmod p^J\) on this fixed finite prime/polynomial list. The masses tend to zero with \(J\): the conditions decrease to the finite \(p\)-adic root sets of nonzero polynomials, of Haar measure zero. For each fixed \(J\) arithmetic upper mass is bounded by the same periodic mass. The survivors for the doubly truncated system therefore have the density in part 1, with rank at most \(k\) and outside depth \(r\). Squeeze first as \(J\to\infty\), then \(Y\to\infty\). This proves part 2.

## Archive and scope

The lattice of ancestors comes from [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md); the [product Ferrers card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-product-ferrers-profile-brackets.md) distinguishes a rectangle projection from an independently relabelled scalar count; and the [two-prime proof](https://github.com/eliottcassidy2000/math/blob/f3ffa5c530afa7cb74fe1e33b3e7e57e90756a42/research/erdos25_two_outside_primes_no_overlap_restrictions_20261214.md) gives the finite dual and retained-original-row move. The [polynomial high-prime edit](https://github.com/eliottcassidy2000/math/blob/cdd32a61e0f5fca2541da4d1a73860b632c89b68/research/erdos25_polynomial_root_harmonic_prime_edit_criterion_20261214.md) supplies the arithmetic price for removing high-power rows. In rank three or more, arbitrary labels with unbounded depths are not covered by this argument: the number of ancestors per row can be unbounded, affecting both the variance estimate and the rounding of dual prices. Unbounded rank remains open in both models.
