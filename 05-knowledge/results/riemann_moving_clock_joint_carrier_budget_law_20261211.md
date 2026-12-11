# Split and nonsplit clock budgets have an explicit joint prime law

The [weighted kernel sieve](https://github.com/eliottcassidy2000/math/commit/31d29b6774202cd35726ba0f84ed932bc5a21830) gives almost-logarithmic banks for typical primes via the law of the total weight. Keeping the two shoulders separate gives a different statement: their weights have strictly negative covariance, and *each pure carrier has the lower odd-gate cost on exactly half the primes*, even after fixing the prime modulo any fixed power of two. This is a comparison of odd sieve work; the number of quadratic marks can still differ by carrier.

Put

    W_-(p)=sum_(odd l|p-1) log(l)/l,
    W_+(p)=sum_(odd l|p+1) log(l)/l.

For each odd prime l set w_l=log(l)/l and take an independent trit T_l with probabilities 1/(l-1), 1/(l-1), 1-2/(l-1) for values -,+,0. The joint pair tends in distribution and in every mixed moment to

    ( W_-, W_+ ) = sum_l w_l (1_(T_l=-),1_(T_l=+)).

The series converges almost surely. It has the same law within each odd residue class modulo any fixed 2^a. In particular

    E W_- = E W_+ = sum_l w_l/(l-1),
    Var(W_-) = sum_l w_l^2/(l-1) · (1-1/(l-1)),
    Cov(W_-,W_+) = -sum_l w_l^2/(l-1)^2 < 0.

The actual weighted gate charge for s clocks with s_+ split requests is (s+s_+)W_-(p)+(s-s_+)W_+(p); knowing only the sum of the two weights cannot distinguish these costs.

## Prime transfer with moment control

For a fixed finite prime bank, CRT and the prime number theorem in fixed progressions give independent uniform nonzero residues modulo each l. The two marked residues ±1 are disjoint. Adding one fixed odd 2-power residue condition does not interfere with the CRT or the main term. The model has finite expected absolute mass, since sum_l log l/[l(l-1)] converges.

To transfer the tails in the kth moment, first discard factors l>X^(1/(2k)) on p<=X. Their total weight is uniformly o(1): only O(k) such factors can divide p^2-1, and their individual weights are O(log X/X^(1/(2k))). For the remaining factors expand the kth power of the tail beyond a fixed threshold Y. A product of at most k distinct such primes has modulus at most sqrt X. The [Brun–Titchmarsh estimate](https://ora.ox.ac.uk/objects/uuid%3Af34a2af4-c36d-4f9b-bad7-016a7a989203/files/m22685a8edf2e5142a452f7a8fd0f6ea3#page=2), divided by the prime count, bounds its joint occurrence probability by O_k(product_l 1/(l-1)), summing the at most 2^k choices of divisibility signs. Conditioning on a fixed nonzero-density 2-power class only changes the constant. Partition the expanded tuples into equality patterns. A block of multiplicity j contributes a factor sum_(l>Y) w_l^j/(l-1), finite and tending to zero. Hence the tail is uniformly small in each fixed L^k, which also justifies the covariance and all other moment transfers. Truncated trit moments give the displayed formulas; the negative term comes from mutual exclusion at the *same* odd prime, not from correlations between different primes.

## Carrier comparison has no limiting ties

The all-split charge is 2s W_-(p), and the all-nonsplit charge is s(W_-(p)+W_+(p)). Their difference is s(W_-(p)-W_+(p)). The limiting difference is symmetric and has no atoms. For a finite prime prefix, two different trit sequences have different signed sums: clear rational denominators from a putative relation between the logarithms of distinct primes and apply unique factorization. The maximum atom of that prefix law is therefore at most the product of its maximum one-prime probabilities. This tends to zero, since sum_l 1/l diverges; convolving with the independent tail cannot increase the largest atom. The difference is thus positive or negative with probability exactly 1/2, proving the comparison on primes, including within each fixed odd 2-power residue class.

For logarithmic banks the arithmetic cost can therefore be read from this explicit joint distribution rather than a bound for the heavier prime factorization. On a positive-density set of primes both weights are bounded, so the stratified kernel achieves c log p consistent translates for some fixed c, as Euler's weighted argument also implies. The order log p is the information-theoretic ceiling for *every* carrier pattern: for consecutive translates of logarithmic size the branch sets remain disjoint for large p, so every pattern is consistent; but at most p different patterns can be witnessed, one per input.

Replay: over 41,537 odd primes through 500,000, 20,785 had lower all-split odd charge. The empirical covariance was -0.0430572; the model sum truncated at the same bound gives -0.0431764. These are finite checks, not substitutions for the prime transfer.
