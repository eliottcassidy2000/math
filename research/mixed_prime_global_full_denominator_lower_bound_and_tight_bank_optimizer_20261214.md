# A global lower bound, and the actual full-denominator optimizer for tight banks

Let S be the sum of the sheet primes and let t be their number. For any bank, every trade attaining the full normalized denominator 2^(t-1) costs at least
```
(1/2) sum_(p in bank, p>=5) p.
```
Here t>=2. For tightly packed growing banks of distinct primes in [M,M+W], with tW=o(M), there is a stronger structural conclusion: **for all sufficiently large ranks the globally cheapest full-denominator trade is an equal-signed unit singleton star**, optimized over eligible centers. This is over all legal trades, not just over centers or star sign choices. In particular its normalized cost is
```
S/2 + sqrt(Q/(2*pi)) + M + o(M),       Q=sum p².
```
This upgrades the [tight-bank star asymptotic](https://github.com/eliottcassidy2000/math/blob/51254ac7c2b9971e89527e48f98c8dd3b87fac4f/research/mixed_prime_star_full_denominator_tight_bank_gaussian_20261214.md) from a restricted construction to a global optimum in that regime.

## A disjoint mass certificate for a full-denominator block

There must be a block whose denominator is the full one, since a sum of smaller dyadic denominators cannot supply an odd numerator at the full scale. In such a block all t axes are high: binary factors strip off and reduce the maximum denominator. Fix one occupied high level for each p>=5. In the block a site has a pattern of which of those designated levels it meets. For each inclusion-maximal occupied pattern J, fix its designated coordinates. The remaining array is zero-line-sum; all its nonzero entries have exactly pattern J by maximality. Thus these arrays for distinct maximal patterns are disjoint. The slice for J has at least 2^(t-|J|) occupied sites, each divisible by prod_(p in J) p. For primes >=5,
```
prod_(p in J) p >= 2^(|J|-1) sum_(p in J) p.
```
For the induction, adjoining x>=5 preserves the inequality since (x-2) times the previous sum is at least 2x. Every designated prime lies in some maximal pattern. Summing the disjoint masses and dividing by 2^t proves the lower bound, even before padding, with an additional factor b if the prime-free index of this block is b.

## Tight banks force a singleton star before any optimization

In the tight regime all primes are at least 5 eventually, and M/s tends to infinity with s=t: indeed W>=s-1, so sW=o(M) is stronger. The known full-denominator star has cost S/2+O(sqrt(Q))<S. The mandatory full-denominator block of a minimizer must therefore have b=1, by the mass lower bound. A high level >=3 would cost at least M². A site high along two axes would also cost at least M² by the [corner bound](https://github.com/eliottcassidy2000/math/blob/c637f07bd071c4e9fcfb2674bdf049e6fc29f40c/research/mixed_prime_first_fraction_all_banks_corner_bound_20261214.md). Both exceed the available cost.

Thus along every high axis the level-2 slice is a scalar multiple of the binary checkerboard on the other axes. Subtract its signed singleton shift and repeat for each axis. What remains has only binary levels and is a scalar central checkerboard. This gives exactly a singleton star with an arbitrary center and signed amplitudes a_p that are positive integer multiples of p in magnitude. There cannot be a second full-denominator block (it would bring the cost to at least S). All other blocks have smaller dyadic denominators, so can be discarded without changing the denominator of the main block. A minimizer has none.

## Amplitude and sign defects each cost a real amount

The [signed-star formula and uniform maximum estimate](https://github.com/eliottcassidy2000/math/blob/85ccb78abe283885f532fe9f6bc45c5527bb7006/research/ramanujan_mixed_prime_signed_star_uniform_maxima_surcharge_20261214.md) uses independent fair bits. For any positive shift magnitudes a_p it reads
```
cost(c) = (sum a_p)/2 + E(M_+ + M_-) + E|c-(R_- -R_+)|,
R_± = sum of selected amplitudes in its class minus its selected maximum M_±.
```
The formula is geometric and does not require a_p to be distinct primes. Increasing one amplitude by d increases the first term by d/2 and moves the residual difference by at most d, and only when that bit is selected. Thus even at a fixed center the first and last terms together cannot decrease, and the maximum term is nondecreasing. This permits reduction of all amplitudes to their unit values p when proving a lower bound that ignores parity.

If an amplitude is non-unit, first keep only that defect and reduce all others to unit. Compared with the all-unit star of the same signs, the defective sheet whenever selected raises its sign-class maximum by at least 2M-(M+W)=M-W. Its contribution from the maximum term is therefore at least (M-W)/2 beyond the minimum unit cost with those signs, ignoring parity. No negative correction from the first and last terms can offset it.

For a unit star with both signs present, the uniform mixed-sign estimate in the cited note gives a surcharge of E min(M_+,M_-)+o(M) over the unconstrained equal-sign unit minimum. Since choosing one particular sheet in each class has probability 1/4, this is at least M/4+o(M), uniformly in the split. The cited tight-bank star result shows that imposing the full denominator on the equal-sign unit star costs only o(M) beyond its unconstrained minimum. Therefore neither a non-unit amplitude nor a mixed sign assignment can be globally optimal for sufficiently large rank. The equal-sign optimum quoted there is the unrestricted optimum, with the stated three terms. No assertion is made here that the same structural forcing applies to the first t primes, whose small sheets are not separated from a quadratic corner budget.
