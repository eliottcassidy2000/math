# Near-balanced shores can reuse a pooled prime right up to the visibility ceiling

The [pooled privacy problem](https://github.com/eliottcassidy2000/math/blob/5dfaee41befaddfef6613969a06ac5c85e03dd58/research/heraclitus-twin-live-prime-privacy-pooled-sharp-cubic-gate.md) asks when two starts in different roots can share a live prime. With a named factor cap R on both shores, the [visibility bound](https://github.com/eliottcassidy2000/math/blob/980dee235d2a37bef04217bba73abc478ed28687/research/twin-chowla-live-prime-visibility-ceiling-short-shores.md) gives the stronger necessary condition q<RT with T=(2X+2)/Y: the named factor on the live shore divides the cofactor, which is <T, while the opposite name is ≤R. This simple bound is asymptotically sharp even for **same-shore reuse**, with R/sqrt(q)→1. The construction below does not assert that all four primitive quotient gates pass.

Pick two coprime positive odd integers a<b<2a, and set q=ab. Pick a prime p in the simultaneous residue classes

    ap≡−2 (mod b),   bp≡−2 (mod a).

Both residues are units, so there are arbitrarily large p by [Dirichlet's theorem](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf#page=1). Take the two odd starts ap and bp. Their named root factor pairs are precisely (a,b) and (b,a): for example gcd(q,ap)=a and all of b divides ap+2, but no odd divisor of a can divide ap+2. They are different roots and both read p on the left. For X=ceil(bp/2), sufficiently large p puts both starts in (X,2X]. Choose Y=(1−ε)p and R=b. Then

    T → b/(1−ε),     q/(RT) → (1−ε)a/b

as p grows at fixed a,b,ε. Taking b=a+2 and then a→∞ with ε→0 proves the claimed sharpness. This also gives q/T²→1 in the same two-scale limit. One can take p so large relative to b that Y>sqrt(2X+2) and the two left occurrences necessarily read just that one live prime on their shore.

Thus near-perfect balance changes the relevant scale from cubic to quadratic in T, but with pooling it cannot create a uniform interval below the last visible modulus in which all primes are private. This is an incidence screen, not a density lower bound at q≈X^(37/38): the theorem uses arbitrarily large p for each fixed modulus and does not control how q moves with X.
