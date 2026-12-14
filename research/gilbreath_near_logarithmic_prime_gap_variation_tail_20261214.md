# A near-logarithmic growing-window sieve for actual prime-gap variation

**PROVED.** This concerns starting primes on the consecutive-prime tape, not just local admissibility. It neither rules out every long exceptional window nor settles Gilbreath's wall.

Write L=log X and l=log log X. Starting at a prime P∈[X,2X], let g_0,…,g_j be the next j+1 full prime gaps, and set V=sum_(i=1)^j |g_i−g_(i−1)|. There are j+2 prime labels.

1. For fixed 0<θ<1 and 0≤γ<1−θ, put j=floor(L^θ). The number of starts with V≤j L^γ is at most

       X exp(−((1−θ−γ)/2 − o(1)) L^θ l).

   In particular, for **exact step-two runs**, use γ=0 in the same proof with the budget V≤2j. Its menu still has log size O(j).
2. Put j=floor(L/(10000 l)). The number of starts with V≤2j is O(X exp(−j/2)). No a priori gap cap is assumed, and single changes may exceed two.

The preceding [growing-window CRT result](https://github.com/eliottcassidy2000/abstract-structures/blob/ac3f3d2cd064af17f8b759418440bfd66c2abbdf/abstract-concepts/gilbreath-uniform-cold-run-stretched-exponential-prime-tail.md) charged actual pair collisions to the discriminant, but paid for the product of every sieving prime. Keep the same collision charge and replace the full product by an **even-order Bonferroni truncation**. Then each counted intersection pays for only a bounded number of prime wheels; the cutoff on the primes can be much larger. No uniform fixed-dimensional Selberg constants or refined sign-word bounds are needed. [Weil independently used the same Bonferroni move for exact step-two words](https://github.com/eliottcassidy2000/math/blob/5e6264d6c2e431a4697a263da5cc6b9a4a6d5fd6/research/weil_gilbreath_near_logarithmic_cold_run_uniform_tail_20261214.md); the extra outputs here are the total-variation menu and the shallow two-valued inverse menu.

## Counting lemma, with a uniform error

For k distinct nonnegative offsets h_0,…,h_(k−1) with h_0=0, use primes z<p≤y<X and let ν_p be the number of distinct offsets modulo p. Let μ=sum ν_p/p and let r≥2 be even. Among integers P∈[X,2X], the number avoiding all the forbidden classes is at most

       X exp(−μ) + X (e μ/(r+1))^(r+1) + O((r+1)(k y)^r).

Indeed even-order Bonferroni is an upper bound on the indicator of avoiding all events. For a subset of t primes, the Chinese remainder theorem gives exactly product ν_p forbidden classes in its modulus; counting on [X,2X] incurs error O(product ν_p) there, at most O(k^t). Sum these errors for t≤r using at most y^t prime subsets of size t. For the main term, run the same truncated formula on independent Bernoulli variables with probabilities ν_p/p. The truncated even sum is at most the exact product plus the next elementary symmetric term, by the two consecutive Bonferroni inequalities. Bound the product by exp(−μ) and the next term by μ^(r+1)/(r+1)!. This is a union bound on intersections, not a probabilistic model for primes.

Let D=product_(a<b)(h_b−h_a). For a class of s offsets, the loss of s−1 classes is at most its binom(s,2) colliding pairs. Hence

       0≤k sum_(z<p≤y) 1/p − μ
         ≤ sum_(p>z) v_p(D)/p ≤ log D/(z log z).

All actual prime labels in our count exceed y, so their primality implies avoidance of these residue classes.

## Word menu and the large first gap

First gaps g_0>G give O(X/G+1) starts: consecutive-prime intervals are disjoint and at most one crosses 2X. Once g_0≤G and the signed differences d_i=g_i−g_(i−1) are known, the offsets are determined by two prefix sums. Discard lists that are not strictly increasing. If V≤M, all offsets are at most k(G+M) and log D≤binom(k,2) log(k(G+M)). There are at most 2^j binom(M+j,j) signed words for integer M: take a weak composition of at most M into the j absolute values, and choose the signs (overcount zeros). This is a volume bound on the raw, marked variation, not a claim of independence among wheels.

## Budget A: j=⌊L^θ⌋

Take k=j+2, G=exp((1−θ−γ) k l/2), z=L^4, r=2⌈16 k l⌉, and y=exp(L/(8(r+1))). Eventually z<y<X. The menu has log size at most γ k l+O(k) by binom(M+j,j)≤(e(1+M/j))^j. The same estimate is O(k) for M=2j. The collision cost is O(k^3 l/(z log z))=o(1), uniformly since θ<1. By [Mertens' prime reciprocal theorem](https://doi.org/10.1515/crll.1874.78.46),

       μ=(1−θ+o(1)) k l,

because log log y=(1−θ)l−log l+O(1) and log log z=log l+log 4. In particular μ≤2kl; r≥32kl makes the Bonferroni remainder at most exp(−r). The CRT error for one tuple is X^(1/8+o(1)), since r log k=o(L); there are only X^o(1) tuples. The main term of their sum is at most X exp(−((1−θ−γ)/2−o(1))kl). The large-first-gap bound has the matching exponent and completes part 1.

## Budget B: j=⌊L/(10000 l)⌋

Take k=j+2, M=2j, G=exp(k/2), z=L^4, y=L^160, and r=32k. The word menu is at most (27/2)^j: compare the coefficient binom(3j,j) at 1/2 in (1+1/2)^(3j) and multiply by 2^j. The collision cost is O(k^3/(z log z))=o(1), and μ=(log 40+o(1))k<4k by the same theorem. Since e/8<e^(-1), the truncation remainder is at most exp(−r). The CRT error for one tuple has log ≤ (32·161/10000+o(1)) L < 3L/5; the count of offset tuples is X^o(1). For the main term, log 40−log(27/2)−1/2 >1/2, so their summed contribution is O(X exp(−k/2)). The large-first-gap count gives the same bound. This proves part 2.

## Structural handoff and limits

The [two-residue wheel](https://github.com/eliottcassidy2000/math/blob/deae40c54336f82e2c48aaebe9594b39d7a1551f/research/gilbreath_cold_sign_wheel_integer_weights_20261214.md) counts legal signs, while this argument counts their realizations from actual prime starts. A better sign menu can improve constants in Budget B, but is unnecessary for nearly logarithmic windows. The old [shell-full packet gap](https://github.com/eliottcassidy2000/math/blob/d2046934aa97633dd2aa8741d5a5f57098d422c3/07-reflections/lrc14-shellfull-packet-gap-codex-s44.md) motivates isolating the unbounded first-gap exception, and the [clone-split ledger](https://github.com/eliottcassidy2000/math/blob/623850f3e27a96e30c75949d2fad16b762ad09c3/05-knowledge/results/conjectures_io_clone_splits_clique_witnesses_20261129/README.md) motivates charging multiplicities before forgetting identity. Rule 90 forgets integer variation; it cannot replace the M budget. This counts shallow, low-total-variation windows, not all deep obstructions in the [Chase–Hunter–Tao inverse theorem](https://arxiv.org/abs/2607.08712). A single exceptional window can evade a density theorem. A useful next question is whether a deep wall failure forces many shallow low-variation windows inside the relevant ancestor range, at spacing and multiplicity large enough to use this count.

## Uniform extension to shallow two-valued difference rows

Let D be entrywise successive absolute differences, now acting on the full-gap row (using half-gaps merely rescales all row entries). Fix 0<θ<1 and 0<α<(1−θ)/log 2. For each integer depth 0≤s≤α log log X and j=⌊(log X)^θ⌋, consider prime starts in [X,2X] for which the first j entries of D^s of the next j+s full gaps lie in {0,d}, for some positive integer d which can vary with the start. There are

       O_{θ,α}(X exp(−c_{θ,α} j log log X/(s+2)))

such starts, uniformly in s. The same bound holds for a zero block as a special case. Taking the union over allowed depths still gives O_{θ,α}(X exp(−c'_{θ,α} j)).

**Proof.** Keep L, l as above, put k=j+s+1, let Δ=1−θ−α log 2>0, and set G=exp(Δ j l/(2(s+2))). Windows with any initial gap >G contribute O(k(X/G+1)): a large gap starting in [X,2X] can occur in at most k relevant windows, at most one prime interval starting there crosses 2X, and windows extending to gaps starting beyond 2X must start among the last k primes ≤2X. For the remaining windows, every entry of every difference row is ≤G because the operation on nonnegative integers does not increase the maximum. So d≤G whenever it occurs; for a zero block choose d=1.

Each inverse of D is determined by the previous row's first entry plus the choice of signed increments, each of magnitude the corresponding entry of the supplied row. Thus, for each accepted top word, there are at most (⌊G⌋+1)^s 2^(sj+s(s−1)/2) ways down; this counts all sign choices even when the value is zero or a reconstructed row is impossible. The top word has at most ⌊G⌋ 2^j choices. This gives total log menu

       ≤(s+1)log(G+1) + ((s+1)j+s(s−1)/2)log 2
       ≤(1−θ−Δ/2+o(1)) j l.

Now each offset tuple spans at most kG, so log D_product≤binom(k,2)log(kG) (the subscript distinguishes the discriminant product from the difference operator). Apply the counting lemma with z=L^4, even r=2⌈16kl⌉, and y=exp(L/(8(r+1))). The collision cost is o(1) uniformly in s; the expected count μ=(1−θ+o(1)) j l, and the summed CRT error is X^(1/8+o(1)). This gives O(X exp(−Δjl/3)) for the bounded-gap part, with all constants and large-X thresholds uniform. The separately bounded large-gap part gives the displayed claim, for example with c_{θ,α}=Δ/4 after absorbing the polynomial factor in k.

This counts actual shallow obstruction *starts*, not just low variation at the first gap row. The signed inverse plus its anchors is essential: a mod-2 Rule 90 word alone does not count the integer lifts. The allowed depths are logarithmic in log X, and the estimate is too weak to transfer directly to the much deeper exclusions of [Chase–Hunter–Tao, Theorem 1.6](https://arxiv.org/html/2607.08712v1). In particular there is no exclusion anywhere in the array and no implication that a rare obstruction cannot reach the left edge.
