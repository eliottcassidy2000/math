# The fixed-address read budget has a sharp smooth-number exponent

[Euler’s fixed-address lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/3e80eb7d9f44863257d7b48151bb4b89beb8629d/abstract-concepts/gilbreath-fixed-address-smooth-mask-lower-bound.md) separates fixed palette length from logarithm-squared address shifts. The fixed-length problem itself has a matching sharper asymptotic. For M→∞ through the allowed dyadic mask sizes, at **each** of the three full addresses, the optimal worst-case number R(M) of exact guarded reports is
```
log R(M) = log M − (sqrt(2)+o(1)) sqrt(log M · log log M).
```
The upper bound is fixed and nonadaptive; the lower bound allows adaptive guards. Fixed-many adversarial errors do not change the asymptotic, by repeating each upper-bound report sufficiently many times. This is an exact-answer oracle result, not a claim on the costs of evaluating the oracle or testing primality.

Put L=log M, S=sqrt(L log L). Let Ψ(X,Y) count integers ≤X with all prime factors ≤Y. The standard [uniform Dickman estimate due to Hildebrand](https://www.sciencedirect.com/science/article/pii/0022314X86900132) and the [Dickman–de Bruijn decay](https://tenenb.perso.math.cnrs.fr/PPP/Psi%2B.pdf) give in the regime log Y=aS with a in a fixed positive compact interval and log X=L+O(S):
```
log Ψ(X,Y) = log X − (1/(2a)+o(1))S .
```
Indeed u=log X/log Y has log u=(1/2+o(1))log L and log ρ(u)=−(1+o(1))u log u; uniform Ψ(X,Y)∼Xρ(u) applies since Y here is well above exp((log log X)^(5/3+ε)). This is the only non-elementary input.

## Upper: group by largest prime, then decode downwards

For any fixed full address every site has a distinct integer factor a∈[2,4M]. Give it the tag P⁺(a), its largest prime factor. Split the sites into rows with **distinct tags within each row**. The number of rows needed is the maximum bucket size over primes p. Each row is decoded in decreasing tag order: no site with smaller tag can contain the current prime, and the factors for larger tags have already been removed using the known bits. The exponent of the current tag then determines the associated bit. This triangular decoding, unlike insisting the factors themselves be primes, handles all composite sites.

The size of bucket p is at most Ψ(4M/p,p), because divide each factor by p. When log p=aS with 1/4≤a≤2, the smooth estimate gives uniformly
```
log Ψ(4M/p,p) = L − (a+1/(2a)+o(1))S
             ≤ L − (sqrt(2)+o(1))S.
```
The minimum of a+1/(2a) is sqrt(2). For p below exp(S/4), use Ψ(4M,exp(S/4)), whose coefficient is 2. For p above exp(2S), simply count multiples of p, with the same stronger coefficient 2. Thus the upper bound holds at every full address. Clipped addresses cannot recover the whole mask at all.

## Lower: freeze the nonsmooth sites

Set Y=exp(S/sqrt(2)). In each full factor list there are K≥M exp(−(1/sqrt(2)+o(1))S) distinct factors supported on primes ≤Y. To see this with no smooth-number progression estimate, take smooth numbers up to M/10, strip the powers of two, and multiply the resulting odd number by 3 if it is 3 mod 4. Each resulting d is 1 mod 4, ≤3M/10, still smooth, and has at most 2(1+log₂M) preimages. Use 2d, 3d or 4d in the three respective lists. The discarded multiplicity is subexponential on the S scale.

Freeze all other mask bits at zero. For any guard on the remaining K bits, the exact answer only has primes ≤Y in its support, and each exponent is bounded by K log₂(4M). Its alphabet has logarithm at most
```
π(Y) log(1+K log₂(4M)) ≤ exp((1/sqrt(2)+o(1))S).
```
An adaptive decision tree must distinguish 2^K masks, so its depth is at least K divided by that log alphabet (up to a fixed factor). This yields log R≥L−(sqrt(2)+o(1))S, matching the upper bound. The balance is between pool size and smooth-site population; it is not the heuristic that ordinary prime tags are uniformly spaced.

The [shifted harmonic bank](https://github.com/eliottcassidy2000/math/blob/a56cd9613d9551e42da306c1eb240b23b54e8bc6/research/gilbreath-harmonic-shift-cover-log-square.md) avoids these near-linear costs because the same coordinate can change its tag; the [first-42 arithmetic atlas](https://github.com/eliottcassidy2000/numerology/blob/93459e994f53118c239bdb30b0af70b6f9e309f7/first-42/README.md) similarly distinguishes address changes from a fixed prime factorization; and [the exact one-ratio capacity bound](https://github.com/eliottcassidy2000/math/blob/377dd4f56f6cf19ce3d89850facc8eebb5833dad/research/gilbreath-one-ratio-capacity-eight-bit-threshold.md) counts only each answer alphabet, not the particularly bad smooth submask. None of these estimates touches actual prime-gap occurrence or the leading Gilbreath wall.
