# An explicit prefactor for the reciprocal-prime tail of the dilated hub

Let R(p) be the largest number of cap-291 hub returns in an actual dilated consecutive-prime run starting at p. Let F_m be the product of primes individually impermissive at m returns before dilation, as in the [compulsory dilation law](https://github.com/eliottcassidy2000/math/blob/c0446809c23abca05578602d5808747b2b9efdc0/research/weil-gilbreath-hub-sharp-exponential-dilation.md). Then, for all sufficiently large m,

    Σ_(R(p)≥m) 1/p ≪ m log m / F_m.

The dilation product is retained **exactly**, rather than replaced by its exponential rate. This refines the polynomial prefactor implicit in the [reciprocal exponential-tail proof](https://github.com/eliottcassidy2000/math/blob/60dd0e6d7c614a3e0029212e8f5af6f8e6d8b626/research/cauchy-gilbreath-hub-reciprocal-prime-exponential-depth-tail.md), which splits at log p=m³. The earlier prefix reduction still applies: an m-return witness starting in [Y,2Y) ends below 4Y, and sufficiently long witnesses have F_m|d for their dilation d. This uses the anchored actual-gap bound, not any conjectural gap estimate.

## Lower the transition height to exp(B m log m)

Write X=4Y, s=log X/(m log m), K=180m+1, and R=60060m. Fix a sufficiently large constant B. For s≥B take L to be the smallest even integer ≥20K log s and log z=(log X)/(10L). Then, uniformly for s≥B and all sufficiently large m,

    Λ = log(log z/log R) = log s − log log s − O(1),
    (3/4)log s ≤ Λ ≤ log s.

Indeed log z has size s log m/log s with absolute constant factors. The m-return prefix supplies K distinct offsets in [0,R] and there are at most 108^m possible words. In the [truncated CRT sieve](https://github.com/eliottcassidy2000/math/blob/49d021e74bf517bdcb775cac7b8dbb87ab8cd215/research/gilbreath-growing-hub-truncated-brun-quadratic-loglog-rarity.md), the Bonferroni main term is bounded by exp(−A)+(eA/(L+1))^(L+1), where A is K times the reciprocal prime sum in (R,z] outside the prime factors of d. Use the dilation split Z=s^(K/4). For d≤Z the lost reciprocal sum is at most log Z/(R log R)=o(log s), uniformly. Mertens' estimate now gives A≥(2/3)K log s. The upper bound A≤K(log s+O(1/log R)) makes the Bonferroni remainder negligible.

The counting error is at most (L+1)(Kz)^L. Its logarithm is ≤(log X)/5 for large B: the cutoff contributes (log X)/10 and the additional ratio L log K/log X is O(log s/s). This error remains negligible after summing over at most 108^m Z word-dilation choices. The main term summed over those choices is ≤X exp(m log108−(5/12)K log s)≪X s^(−K/4) for large B. For d>Z, the same bound follows by charging distinct consecutive first gaps. Thus the reciprocal mass of this dyadic shell is O(s^(−K/4)), with a constant uniform above the transition.

## Sum the shells

For s<B, the first gaps have distinct interiors, total length O(Y), and each costs at least F_m, so each shell contributes O(1/F_m). There are O(m log m) such shells. Above B, s increases in steps of (log 2)/(m log m); comparison with the integral of s^(−K/4) bounds the total tail by O(m log m B^(1−K/4)). Choose B large enough that this is o(1/F_m), using log F_m=(κ+o(1))m. This proves the claimed prefactor.

No lower bound or infinite occurrence is asserted. This concerns actual starts of the one fixed dilated hub shape and does not touch the leading Gilbreath boundary.
