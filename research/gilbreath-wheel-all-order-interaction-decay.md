# A prime wheel has a hierarchy of connected interactions

The [synchronized two-site construction](https://github.com/eliottcassidy2000/math/blob/f3734e54f861117791423861a91f87e2888d1065/research/gauss-gilbreath-synchronized-two-port-boost-bounded-interaction.md) makes the add-one factors large while keeping the interaction bounded. Here is the higher-order version of the local interaction law. It distinguishes order two, order three, and all higher orders, using the same finite conditional wheel as the [negative-association theorem](https://github.com/eliottcassidy2000/math/blob/256b40bf4623d7e11b61ddb4ae7e8581eda41aad/research/gilbreath-bridge-wheel-negative-association-orbits.md).

For a fixed mandatory set and a finite port set T of size r≥2, assume their joint pattern is admissible. Write R(S) for the ratio of singular series after adding S⊆T. Its order-r interaction is the signed subset sum
```
I(T) = ∑_(S⊆T) (−1)^(r−|S|) log R(S).
```
This cancels every additive one-port normalization, including the local factors (1−1/p)^(-|S|). At a prime p, if any port of T is inactive, its two opposite subset terms cancel. If all r are active and have distinct veto residues, write a for the number of allowed start residues. Admissibility gives a>r. The local interaction is precisely
```
I_p(T) = ∑_(j=0)^r (−1)^(r−j) binom(r,j) log(1−j/a)
       = −(r−1)! ∫_[0,1]^r (a−t_1−⋯−t_r)^(-r) dt.
```
Indeed the sum is the r-th unit forward difference, and the integral follows by applying the fundamental theorem of calculus r times. In particular its sign is negative **at every order**, not alternating with r. Its absolute value is between (r−1)!/a^r and (r−1)!/(a−r)^r.

If the mandatory bank size is at most m, then beyond the primes dividing port differences, the tail above P≥2(m+r) contributes O_(m,r)(P^(1−r)). This follows by bounding the sum over all integers, without a prime-distribution estimate. Thus triples have a quadratic tail bound where pairs only give a linear tail bound; adding more ports can make their top log interaction more stable without making the whole wheel independent. For moving offsets whose port differences are fixed and whose locations are polynomial in 2^s with fixed integer coefficients, each finite head is periodic in s at odd primes. If the prime-2 data are fixed, the interaction extends continuously to the profinite exponent closure of an admissible family provided that the finite head stays admissible on the closure (it does for a family every one of whose exponents is admissible, since a local bad condition is open).

The named criterion matters: a shared veto can break the sign. At a prime where all r ports have the very same active veto, the empty subset has local survival 1 and every nonempty subset has survival 1−1/a. Its interaction is (−1)^(r+1) log(1−1/a), which is positive for even r, negative for odd r. In particular, rarity of the whole set cannot be inferred by multiplying lower-order reports. This is a local-density identity, not a claim about actual primes or the Gilbreath leading column.
