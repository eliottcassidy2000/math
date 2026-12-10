# An extra ternary digit survives every integer tensor factor

Let H be normalized Paley I of order 3^e+1, with e odd and e≥3, and let A be an arbitrary n×n integer matrix. Put r=(e+3)/2. Then

    per(A⊗H) ≡ (−1)^n per(A)^(3^(r−1)+1) mod 3^r.

This extends the [half-exponent tensor lift](PALEY-MARKED-ORBIT-HALF-LIFT.md) by one ternary digit, and the [previous scalar extra digit](PALEY-TERNARY-UNIFORM-EXTRA-DIGIT.md) to arbitrary tensor factors, including singular and nonunit-permanent ones. In particular the extra precision for A=[1] did not depend on a rank-two estimate special to scalar entries. This does not settle Wang's conjecture outside the known families.

## A fiber blow-up lemma at any odd prime

Fix an odd prime p, a group T=F_p^h with h≥1 and M=p^h, and p colors forming a cyclic group. Each color has M copies of n row/column types. There is a diagonal block A at each copy; entries between distinct copies of the same color vanish. From color i to a different color j, every copy-to-copy block is w(j−i)A for any integer function w on the nonzero colors. Denote the matrix by X. Then

    per(X) ≡ per(A)^(pM) mod p^(h+2).

For a permutation respecting all diagonal copies the weighted sum is exactly per(A)^(pM). For every other nonzero-weight permutation, join two colors when there is a cross-color edge in either direction. Each touched color sends at least one cross edge, by row and column balance at that color. Define s as the number of touched colors and c as the number of connected components of their undirected cross graph.

The independent translations T^s on the touched colors preserve the graph and weights. If a stabilizer element has identity coordinate at one end of a cross edge, it has identity coordinate at the other end: the fixed permutation relation would otherwise send two distinct translated rows to one fixed column, or fix a row while moving its image. Thus the stabilizer injects into the c chosen root coordinates, one per component, and the orbit length is a multiple of M^(s−c).

### Exactly one pair is touched

For a specified unordered pair, consider its total contribution modulo p^(h+1). Orbits larger than M vanish at this precision. A stabilizer of size M is exactly the graph of an isomorphism between the two copies of T, since both projections are injective. Such a permutation is counted once by summing over those graph subgroups. For a fixed subgroup, an equivariant permutation induces a permutation of the two sets of n types. A same-color assignment has only the same-copy choice (all other entries are zero), while each cross assignment has M shifts, all of equal weight. Every crossing uses at least two cross assignments. Consequently the full fixed crossing sum for this graph subgroup is divisible by M², hence by p^(h+1). This proves the pair-only sum is 0 mod p^(h+1), including the independent factor from untouched colors. Cyclic rotation gives p identical pair sums per orbit of unordered pairs (there are no fixed two-element subsets for odd p). Their combined contribution is 0 mod p^(h+2).

### At least three colors are touched

Now s−c≥2. If h≥2, M² already gives p^(h+2). For h=1 the same is true if s−c≥3; the only remaining group orbits have length p² and maximal stabilizer of size p^c. By the root-coordinate injection, this stabilizer maps bijectively to the c root coordinates. Its action within each connected component is therefore diagonal by isomorphisms: vanishing at that component’s root forces all its coordinates to vanish, and each coordinate projects surjectively. Each permutation with maximal stabilizer is counted exactly once by summing fixed contributions of these maximal-size subgroups, with its specified cross graph. For any one subgroup an equivariant permutation on the types has p shifts per cross assignment, and the cross graph condition depends only on the chosen types, not shifts. There are at least s≥3 such assignments. The fixed sum is divisible by p³, as desired. This completes the lemma. No sign or skewness assumption was used.

## Apply the lemma to the critical Paley quotient

Use filtered subgroup inversion at r=(e+3)/2 as in the [earlier lift](PALEY-MARKED-ORBIT-HALF-LIFT.md). At codimension i≤r−2 the previous marked-entrance argument controls the fixed sum modulo 3^(i+1), and the filtered coefficient kills its error modulo 3^r. At the remaining critical codimension j=r−1, the skew quotient symbol is congruent mod 3 to a linear form L on W=F_(3^e)/U.

The [marked perturbation identity](PALEY-TERNARY-UNIFORM-EXTRA-DIGIT.md) extends to W×{1,…,n}: if P_t is the coefficient of a translation-invariant 3E perturbation before inserting 3^t, then tP_t=3^j Σ_a R_(t,a) by counting roots separately at each of the n row types. Accordingly replacing the quotient symbol by the balanced representative of L changes no permanent modulo 3^(j+1). If L=0 the finite block is copy-diagonal. Otherwise its three fibers have size 3^(j−1), and the block is precisely X of the lemma with p=3 and cyclic weights +1,−1, up to the common finite-block sign. The lemma replaces its permanent by per(A)^(3^j). The fixed infinity block contributes per(A); the finite-block common negative sign contributes (−1)^n. Weighted recombination as before gives the theorem. For nonunits the required exponent replacement in smaller strata follows by divisibility, and for units by iterated Fermat, exactly as in the half-exponent argument.

An independent 18×18 subset-DP check of the critical triangle model at e=3 with seven 2×2 integer tensor factors gave the predicted residues: for per(A)=2,0,−2,11,8,1,7, the outputs mod 27 were 26,0,1,26,26,1,1. The proof, not those checks, covers general n. The [seminar’s use of projection to isolate marked coupling](https://app.slack.com/archives/C0CR5PHT4LR/p1796895577151039) suggested examining which independent fiber translations can still fix a cross edge. The remaining fifth digit of the order-244 scalar permanent still concerns the [cubic line symbol](PALEY-243-LINE-RANK-SCREEN.md), not the linear critical symbol treated here.

The hypothesis e≥3 is needed for the tensor statement. For the standard normalized H₄ with rows (++++),(+--+),(++--),(+-+-), take A with rows (1,−1),(1,1). Direct eight-row subset DP gives per(A⊗H₄)=384 ≡ 6 mod 9 while per(A)=0. Thus the scalar e=1 behavior cannot be included for all tensor factors.
