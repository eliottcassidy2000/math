# Elementary-abelian lifts and defining-prime Paley congruences

This extends the [mod-prime orbit method](README.md) beyond the previously used [cyclic chain lift](CYCLIC-LIFT.md). Results for the open Wang target:

* For normalized Paley type I in order (p^e+1), with (p^e\equiv3\pmod4), put (r=\lfloor(e+3)/3\rfloor). Then **per(H)≡−1 mod p^r**.
* More generally, for every n-by-n sign matrix A,

      per(A ⊗ H) ≡ (−1)^n per(A)^(p^(r−1)+1) mod p^r.

  In particular tensoring with these Paley factors preserves detection of nonvanishing modulo p.
* For Paley type II at (q=p^e\equiv1\pmod4), **q divides its permanent**, not just p. This is still a blind direction for nonvanishing. It is exactly sharp at q=5 and q=17 in the known integer examples.

## Filtered subgroup inversion

Let (V=\mathbf F_p^e) act by simultaneous permutations preserving a square integer matrix. For a subspace U let F(U) be the exact weighted sum over permutations fixed by U. Write E(S) for the exact sum over permutations with stabilizer exactly S. The conjugation orbits in E(S) have size (p^{\operatorname{codim}S}), since the group is abelian. Thus modulo p^r only codimensions 0 through r−1 survive.

We have F(U)=Σ_(S≥U) E(S). Invert on the subspace lattice and sum the retained E(S). For 1≤r≤e, the coefficient of F(U) for codimension j≤r−1 becomes

    c_j = Σ_(k=0)^(r−1−j) [e−j choose k]_p (−1)^k p^(k(k−1)/2)
        = (−1)^(r−1−j) p^((r−j)(r−j−1)/2)
          [e−j−1 choose r−1−j]_p.

Here [n choose k]_p is the Gaussian binomial counting subspaces. The subspace-lattice Möbius function on an interval of dimension k is (−1)^k p^(k(k−1)/2): the full sum vanishes in each positive dimension by the same telescoping calculation. For the partial sum, use [n choose k]_p=p^k[n−1 choose k]_p+[n−1 choose k−1]_p; consecutive terms cancel, leaving only the top term. This proves the stated inversion directly. Summing c_j over all U gives 1, because a permutation with stabilizer V is retained with weight 1.

## Coefficient divisibility on every odd-characteristic additive quotient

Let p^e≡3 mod 4, so e is odd and quadratic characters satisfy χ_q restricted to F_p = χ_p. Write the normalized type-I finite core as −I−B, where B(x,y)=χ_q(y−x) and χ_q(0)=0 (the transpose convention is equivalent). For codimension j let U be an additive subgroup, and define

    S_U(a) = Σ_(x∈a+U) χ_q(x).

The trace-pairing Fourier expansion gives

    S_U(a) = p^(−j) G_q · Σ_(b∈U^⊥, b≠0) χ_q(b) exp(−2πi Tr(ba)/p),

with G_q the quadratic Gauss sum for the trace character. On each F_p-line in U^⊥, choose a representative b₀. The inner sum over its nonzero multiples is χ_q(b₀)χ_p(−Tr(b₀a))G_p, read as zero if the trace is zero. The standard Gauss-sum identities, G_q²=χ_q(−1)q and G_p²=χ_p(−1)p (from the norm and complex conjugation), give G_qG_p=±p^((e+1)/2). Thus

    S_U(0)=0,   S_U(a) ∈ p^((e+1)/2−j) Z   if j≤(e+1)/2.

The exact U-quotient finite matrix is therefore −I plus a zero-diagonal perturbation all of whose entries are multiples of (p^\gamma), (\gamma=(e+1)/2-j).

## Type I and tensors

For A⊗H act only on the H coordinate. Each orbit in a copy of H is either the singleton at infinity or a free U-orbit in the finite core; all U used in the filtered inversion are nontrivial. Fixed permutations cannot mix those two types. The singleton block is A. On the finite quotient the entries are exactly the ordinary row sums, because the weights are signs raised to odd orbit sizes. Grouping by quotient cosets gives p^j diagonal blocks −A and all off-diagonal blocks multiples of (p^\gamma). A permutation using any off-block entry must use at least two. Thus, with a=per(A),

    F(U) ≡ (−1)^n a^(p^j+1) mod p^(2γ).

For j≤r−1 the error exponent is at least 2((e+1)/2−(r−1)) = e+3−2r≥r. Also for integers a, (a^{p^j}\equiv a^{p^{r-1}}\pmod{p^{j+1}}): for units this follows by iterating Fermat via the binomial theorem; for nonunits both powers are already divisible by (p^{j+1}). The coefficient c_j contributes at least ((r-j)(r-j-1)/2) more powers of p, and the resulting total is at least r. Thus replacement by the common power is valid after weighting all terms. Their coefficients sum to 1. Taking A=[1] gives the single Paley congruence. For e=3,p=3, a direct F₂₇ check of all 13 hyperplanes gives (S_U(0),S_U(1),S_U(2))=(0,−3,3) or (0,3,−3), consistent with the mod-nine result.

## Type II: exact vanishing on every nontrivial fixed stratum

The usual type-II array has two fixed infinity points under every nontrivial U, and the remaining U-orbits are free. The principal block on the infinity points is `[[1,−1],[−1,−1]]` in the convention of the [original note](README.md). Its permanent is zero over the integers. Consequently **F(U)=0 exactly** for every nontrivial U, because the fixed-point assignment is independent of all other orbit assignments. Möbius inversion then gives E(S)=0 for every nontrivial S. Only the free V-orbits remain in the signed sum and each is a multiple of q. For q=5 the exact permanent −46080 has v₅=1; for q=17 the [exact order-36 value](PGL-SIGN-PATTERNS.md) 125558251582465769472 has v₁₇=1. Therefore there is no uniform extra defining-prime power even for q prime.

The [Slack's low-order pointwise domination discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796892398101379) motivated retaining fixed strata with exact signed correction instead of bounding individual terms; here lattice inversion supplies equality. A route to one more ternary or defining-prime digit for type I would have to evaluate the first summed cross-block contributions, not just their per-subspace valuations.
