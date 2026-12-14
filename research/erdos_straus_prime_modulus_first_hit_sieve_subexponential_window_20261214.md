# First witnesses: the complete prime-modulus bank transfers on a larger window

Fix m≥4. Let L=log log X, v=(L log(2L))^(1/3), and K=floor(exp(v)). Keep all short Type II rows Y≤K whose modulus q=mY−1 is prime. For a prime p in (X,2X] let a mark at q be **0** if the row misses, and otherwise be its named successful residue class (which fixes all witnesses in that row). Use the analogous Haar-unit marks.

**The entire marked vector** for uniform primes in (X,2X] has total variation O_(m,A)(exp(−A v²)) from the Haar product law for every fixed A>0. Consequently the exact prime miss rate of this bank is asymptotic to its Haar miss product:
```
Pr_X(no hit in the bank) = (1+o_m(1)) P_m(K)
                        = exp(−Θ_m((L log(2L))^(2/3))).
```
This improves the window and rare-event transfer in the [prime-modulus first-hit law](https://github.com/eliottcassidy2000/each-problem/blob/2770f9ca4932ea5a9400e5d7c16f3c7e90f78b0e/erdos-242/prime-modulus-first-type-ii-hit-law.md), which gave relative transfer for K=O(log log X). It does **not** prove a witness for every prime. The lower bound on the miss rate applies only to the specified bank.

## Exact row model and size of the alphabet

Let C(Y) be the number of successful residue marks among units mod q. For the entire prime interval, p>mK² eventually, so the [divisor parametrization](https://arxiv.org/html/2609.09204v1#S6) makes these successful residue marks actual ordered witnesses and independent under Haar. In particular C(Y)≤τ(Y²) and C(Y)/(q−1)≤1/2. The preceding first-hit law proves that the logarithm of the Haar miss product is minus Θ_m(log² K), or equivalently that the expected hit count λ is Θ_m(v²). Its proof uses the shifted-prime divisor count, not a prime-to-Haar independence assumption.

For n≤K² the elementary maximal-order upper bound log τ(n)≪log(2n)/log log(3n) gives
```
max_q log max(1,C(Y)) = O_m(v/log(2v)).
```
One proof of this form splits the prime divisors of n at sqrt(log n). The small primes contribute O(sqrt(log n) log log n) to log τ(n); above the split use log(e+1)≤e log 2 and sum the exponents with their log-prime weights. Fixing these size estimates simultaneously is what permits many CRT intersections without a polylogarithmic bound on the product of all moduli.

## Transfer by truncated marked sieve

Apply the [marked-vector inclusion-exclusion argument](https://github.com/eliottcassidy2000/math/blob/875a45490f1868a6f7c6d193ec36497b446d2c31/research/erdos_straus_ordinary_prime_modulus_full_mark_vector_20261214.md), now with C(Y) colors rather than two. Take J=ceil(B v²). A consistent partial assignment to at most J marked rows is a single reduced class mod the product d of those selected prime moduli. Thus log d=O_m(Jv)=O_(m,B)(L log(2L))=o(log X). All such moduli are inside the [Bombieri–Vinogradov range](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-large-sieve/4AE92826645F6F3393D30AF0D2767346).

For a given d from j≤J rows, there are at most max C(Y)^j color assignments, and each assignment contributes to at most 2^j configurations in the truncated inclusion-exclusion sum. Their aggregate multiplier is exp(O_(m,B)(v³/log(2v)))=exp(O_(m,B)(L)), a fixed power of log X. Bombieri–Vinogradov with a sufficiently large log saving therefore makes the normalized total CRT error O((log X)^(-D)) for any D. Normalizing by the actual number of primes rather than Li is harmless: the weighted Haar mass is bounded by exp(2λ), and the modulus-one term has arbitrary inverse-log saving.

For a complete configuration with fewer than J hits the alternating truncation error is bounded by all its extensions with exactly J nonzero marks. Summed over configurations, this is at most 2^J times the J-th binomial moment of the hit count. The configurations with at least J hits themselves have mass bounded by the same moment. Under Haar that moment is at most λ^J/J!, and the prime version differs by the controlled CRT sum. As B increases, `(2eλ/J)^J` beats exp(−A v²) for any fixed A. Since v²=o(L), the Bombieri–Vinogradov transfer errors are smaller still. This proves total variation. Taking A larger than the upper constant in −log P_m(K)=O_m(v²) makes the error relative o(1) for the miss event itself.

The prime-modulus assumption matters: it makes the replica law a product and identifies the marked-support set from its CRT modulus. Composite rows share factors, and none of this proves a bound for how those omitted rows further reduce the miss set.
