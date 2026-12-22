# One soft eigenmode governs the rooted-forest crossover in the equal-order retirement boards

22 December 2026. Work only in the sparse host for Erdős #600. Let A_j=U_j □ K_2 and B_j=X_(j+1), as in [Heraclitus's sorted comparison](https://github.com/eliottcassidy2000/math/blob/58a69865512c9db81bc733017d686d84f74ad7f3/research/heraclitus-erdos600-subdouble-full-sorted-laplacian-order-all-dimensions.md). Write Z_G(z)=det(L_G+z I), the [weighted rooted-forest partition](https://arxiv.org/abs/math/0602575), and z_j*=j/2^(j−1).

**Crossover.** If z_j=o(j) and z_j/z_j*→θ∈[0,∞], then
```
Z_Aj(z_j) / Z_Bj(z_j) → 4e^4 (2θ+3)/(2θ+1).
```
At θ=0 this recovers [the known 12e^4 tree ratio](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-erdos600-equal-size-retirement-tree-ratio-all-dimensions.md); at θ=∞ even any fixed z>0 gives 4e^4. At the macroscopic scale z_j/j→γ>0, the limit is exp(4/(1+γ))·((2+γ)/(1+γ))².

**Root law.** At z=θ z_j* for fixed θ>0, the numbers of rooted components converge to
```
A_j:  1 + Poisson(8θ) + Bernoulli(2θ/(2θ+3));
B_j:  1 + Poisson(8θ) + Bernoulli(2θ/(2θ+1)),
```
with independent terms in each sum. Thus the boards differ in a single soft-mode coin, not the Poisson bulk. The limiting mean difference A minus B is −4θ/((2θ+3)(2θ+1)), most negative at θ=√3/2 with value −(2−√3).

## Exact ratio

For n≥0 set D_n(z)=prod_(k=0)^n(z+2k), G_n(z)=E[(z+2K)^(−1)] for K~Bin(n,1/2). Put g=G_(j−1), b(z)=(3j+2z)g(z)−1. The residual radial ratio is
```
b(z)b(z+2)(1+jg(z+4)) / [(1+jg(z))(1−g(z+2)^2)].
```
To see this, let R_j(z) denote the principal radial determinant at mass z and S_j(z) the two-level principal determinant. The binomial identity gives R_j(z)=D_(j−1)(z)(1+jg(z)). The odd union determinant is N_j(z)=R_j(z)+2S_j(z)=D_(j−1)(z)b(z), since D_j(z)=(z+j)R_j(z)−jS_j(z). After canceling the common even block, the numerator contains N_j(z)N_j(z+2)(z+2)R_j(z+4). The denominator contains R_j(z)(z+2j+2)D_(j−1)(z+2)^2(1−g(z+2)^2), from the two signed rank-one factors. The adjacent product ratio telescopes exactly.

For the common r=1 representations of S_j, each of the j−1 copies has a base chain B_(j−2)+2I and a last-coordinate Cartesian K_2. In the union, the odd shore adds 2 at the named endpoint on both last-coordinate layers; even adds nothing. In XOR the singleton change is −1 or +1 at the endpoint of the last-coordinate-0 layer only (the base-empty coordinates vanish in r=1). Therefore with a=G_(j−2)(z+2), c=G_(j−2)(z+4), multiply the residual radial ratio by
```
[(1+2a)(1+2c) / (1−(a+c)^2/4)]^(j−1).
```
This is the rank-one determinant lemma: the unperturbed last-coordinate-0 endpoint sees the mean (a+c)/2 of its even/odd binary resolvents. For j=1 this factor is omitted; all higher common representations cancel by [Gauss's block decomposition](https://github.com/eliottcassidy2000/math/blob/e9d412065946f3b83b15e395b1fc97f9f6008be6/research/gauss-erdos600-retirement-full-laplacian-blocks.md). Checked these exact formulas against direct graph-matrix determinant ratios at five masses in each of dimensions j=1,…,5.

The binomial expectation restricted to K≥1 is (1+o(1))/j when z=o(j), by concentration and the exponentially small binomial tail. The remaining atom in g(z) contributes exactly 2^(1−j)/z. Hence jg(z_j)→1+1/θ, while jg(z_j+2), jg(z_j+4)→1. The r=1 factor tends to e^4. Substituting gives the crossover; the γ-scale instead uses jG→1/(1+γ) for all fixed shifts. The θ=0 and ∞ endpoints follow by continuity of the displayed ratios in the divergent or vanishing term.

## Component counts and the two soft eigenvalues

For positive mass the normalized forest root-count pgf is Z_G(zu)/Z_G(z), i.e. the sum of independent Bernoulli variables of parameters z/(z+λ), one for each Laplacian eigenvalue. The zero eigenvalue supplies the deterministic initial 1. In B_j the smallest positive eigenvalue is the small root of R_j(−λ); in A_j it is the small root of N_j(−λ). Indeed near z=−θ z_j* for fixed positive θ, jg(z)→1−1/θ (the K≥1 terms are uniformly unchanged at that scale); their zero equations therefore give λ_B/z_j*→1/2 and λ_A/z_j*→3/2. The other eigenvalues in their radial blocks are bounded below by 2 by interlacing, and all other positive modes are bounded below by 1 by the peer block decompositions. Thus each board has exactly one nondeterministic soft coin in the limit.

All but O(j²) remaining eigenvalues agree with two copies of a (j+1)-cube via the shared-j representation decomposition: only the common r=0 and r=1 chains differ, and discarding the corresponding two cube sectors has the same polynomial cost. Their sum of Bernoulli parameters at z=θ z_j* tends to 8θ by the reciprocal binomial mean at λ≈j. The largest parameter among these hard modes tends to zero, so their product pgf tends to exp(8θ(u−1)). This proves the root law. Differentiating the limiting mean difference in θ gives the stated maximum gap.

Three archive routes: [quadratic-support rare slack Poisson marks](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/weil_quadratic_support_rare_slack_poisson_marks_20261211.md) distinguish a Poisson bulk from a marked root; [two-read sparse Jordan Poisson crossover](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/cauchy-jordan-two-read-sparse-rare-unit-gap-poisson-crossover.md) retains the one genuinely soft coordinate; [square-sum odd-shell Euler clock](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/fermat-square-sum-odd-shell-primes-degree-25-euler-clock.md) separates a named boundary mode from the full shell count. The formula describes these two retirement graphs, not the unrestricted Erdős conclusion.
