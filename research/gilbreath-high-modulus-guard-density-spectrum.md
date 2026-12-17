# Guard supply density forces an explicit prime-size exponent

Combine the [conditional progression capacity](https://github.com/eliottcassidy2000/math/blob/3d87cbff47ebb5aa697d2b4b26ae5ee58f64ae98/research/gilbreath-high-modulus-guard-gap-forces-higher-middle-prime-scale.md) and [Hardy's shortened upper-sieve cutoff](https://github.com/eliottcassidy2000/math/blob/b1e43bba4fe319a558a7e6698a13b9256d79b4a9/research/gilbreath-high-modulus-guard-band-no-log-loss.md). When the *supply of eligible intermediate primes* has relative density ρ, this gives a prime-size threshold depending on ρ, not just a missing interval. This applies to a CRT guard certificate for the same two long gaps of combined length X=4M+6 in hull H=4M+1242.

Fix 1/3≤θ<1/2 and allow arbitrary guards through M^θ. Above that, through H, require guard primes to lie in a fixed set with prime number theorem of relative density 0<ρ≤1 (for example allowed residue classes modulo a fixed q). Singleton guards above H remain unrestricted. If the singleton count is o(M/log M), then for every fixed
     
    θ < β < β_* = ((1−θ)/θ)^(1/ρ−1) / [1 + ((1−θ)/θ)^(1/ρ−1)]
     
the certificate requires Ω(M^β) guards in (M^β,H]. In particular, with θ=1/3:
     
    permitted intermediate supply             ρ       threshold β_*
    all primes                                1          1/2
    primes 1 mod 4                            1/2        2/3
    primes 1 mod 7                            1/6       32/33
    primes 1 mod 5                            1/4        8/9

The endpoint is not claimed attainable. The restriction is on the guard *primes* themselves, not the start residue selected at each allowed prime.

## Keep the constant while shortening the upper cutoff

Complete the small-prime bank through M^θ. By the lower linear sieve the two intervals retain at least
     
    (8 log((1−θ)/θ) + o(1)) M/log M.
     
When testing the capacity of an individual legal guard p in (M^θ,M^β], index its assigned class in the two intervals. These index intervals have combined size N=X/p+O(2). Keep for this upper bound only small primes through z_p=(M/p)^(1/3), a subset of the completed bank because θ≥1/3. With level D_p=N/(log M)^3 the dimension-one upper sieve parameter tends to 3 uniformly for fixed β<1. In the [Rosser–Iwaniec normalization](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=), F(3)=2e^γ/3. Multiplying by Mertens' product at z_p gives the sharp coefficient in this bound:
     
    capacity(p) ≤ (8+o(1)) M / [p log(M/p)].
     
The progression remainder for each squarefree divisor is O(2), so the summed error is O(D_p); it is uniformly smaller than the displayed bound. Crucially, the cutoff depends on p: the same coefficient works for every fixed β<1, not merely β<1−θ.

Even spending all eligible primes in (M^θ,M^β], partial summation of their prime number theorem pays total main term at most
     
    (8ρ log[β(1−θ)/(θ(1−β))] + o(1)) M/log M.
     
The singleton assumption leaves a positive residual precisely in the displayed strict range β<β_*. Every larger guard p≤H has capacity O_β(M^(1−β)/log M) by Hardy's shortened cutoff for p≤M^((1+β)/2) and by plain spacing for still larger p. Dividing the residual by that capacity gives Ω(M^β).

## Count/singleton tradeoff

If instead the entire intermediate bank has size M^(δ+o(1)), for fixed θ≤δ<1, the singleton coefficient obeys
     
    liminf L log M/M ≥ max(0, 8 log((1−θ)/θ) − 8ρ log[δ(1−θ)/(θ(1−δ))]).
     
Indeed split above M^(δ+ε); the total higher-guard capacity is o(M/log M), and then let ε→0. With θ=1/3 and δ=1/2, a density-one-half supply therefore still needs at least (4 log 2+o(1)) M/log M singleton guards. Sparse supply is costly even before considering overlaps in the assigned residue classes.

Archive transfers: the [four-link quota witness](https://github.com/eliottcassidy2000/math/commit/863acee09cf1593f2421680a57d2dd04f925bca9) separates a universal capacity from a feasible realization, [near-capacity carousel parity](https://github.com/eliottcassidy2000/math/commit/f2ef5997bb33fd81365d10e375e045bc7c1d8634) suggests counting the lost supply by the constraint it serves, and the [mixed Pascal seam](https://github.com/eliottcassidy2000/math/commit/5b99766fc40575aff75e4738d2381b06cdc25d47) shows why one exceptional residue can affect a wheel without realizing a prime tuple. No wanted-site primality is implied.
