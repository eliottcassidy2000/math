# Exact overlap loss for the growing-width singleton-prime transfer

For an integer m let P(m) be the product of primes of valuation exactly one. At width k≥2 define

    L(n,k) = sum_{0≤i<k} log P(n+i) − log P(∏_{0≤i<k}(n+i)).

Then the exact maximum of L(n,k) over starting positions is

    M(k) = sum_{p<k} [ceil(k/p) − floor(ceil(k/p)/p)] log p.

Moreover M(k)=k log k−C k+o(k), where C=∑_p log p·(1/[p(p−1)]+1/p²). In particular the leading log k loss in the [uniform growing-width transfer](https://github.com/eliottcassidy2000/math/blob/8c880c77209a37a4224d08688371d28518b7ca3c/research/nemenyi-erdos935-uniform-growing-width-weighted-transfer.md) cannot be reduced uniformly in n by an overlap-only argument. This formula is unconditional; applying it to the height-based site bound remains conditional on the same announced input.

## Proof

A prime dividing at most one site contributes zero loss. If it divides at least two sites, it contributes one log p for each site where its valuation is exactly one, and never contributes to the product's singleton-prime part. The largest possible number of divisible sites is t=ceil(k/p); for any exact number s of divisible sites their quotients by p are consecutive, and at least floor(s/p) of them are divisible by p. Since s−floor(s/p) is nondecreasing, this caps the loss. For p<k, t≥2. Fix n modulo p to attain t, then vary n/p's shift modulo p by changing n by multiples of p; the quotients translate jointly and can have exactly floor(t/p) divisible by p. This attains the cap for that prime using only n modulo p². The Chinese remainder theorem attains all these caps simultaneously and repeats them at arbitrarily large starts.

For the asymptotic, ceil(k/p)=1+floor((k−1)/p). Legendre's factorial formula writes the sum of the floor terms as log((k−1)!) minus the contributions from prime powers with exponent at least two. Those contributions, divided by k, converge to ∑_p log p/[p(p−1)] by dominated convergence. The sum of the added ones is θ(k−1)~k by the prime number theorem. The remaining floor term vanishes for p>√k+1; divided by k its summands are bounded by 2 log p/p² and converge to log p/p², so dominated convergence applies again. Stirling cancels the −k with θ(k−1).

A CRT-maximizing start has not been placed in the critical relation k≈n^β; the construction therefore does not show that the height bound is sharp there. It isolates what an improvement in that regime must exploit: conditions tying the starting scale to the occupancy residues, rather than separately optimizing collisions. Compare [Shannon's large-singleton reserve](https://github.com/eliottcassidy2000/math/blob/056d806a49b79883f09691a6b2affb37140e3158/research/shannon-erdos935-uniform-growing-width-singleton-prime-reserve.md), which uses a larger truncation threshold. The [two-step bank](https://github.com/eliottcassidy2000/math/blob/30a4bbfed6c1e74e8fb11c73016c5e0dbb7cc3ae/research/cauchy-erdos935-two-progression-steps.md) can be used for the site estimate at widths ≥9. The atlas's [sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) suggested separating local height errors from the exact small-prime collision budget.
