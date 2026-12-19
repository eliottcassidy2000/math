# A uniform quarter-log upper sieve from the threshold-12 anchor

For every ε>0, the four admissible unit-discard threshold-12 orders from the [local classification](https://github.com/eliottcassidy2000/math/blob/4a92ba6462e52674d1d62c93277cb36c1c00f508/research/littlewood-erdos935-threshold12-local-signed-order.md) have

    O_ε(X^(1/48) / (log X)^(1/4−ε))

starts up to X. The estimate also allows a bounded discarded factor at the predecessor, but keeps discard 1 at the {8} anchor. This strengthens the [strict little-o bound](https://github.com/eliottcassidy2000/math/blob/a8f36f8b98bb0bcc57938a32bcdc51a75f020a31/research/littlewood-erdos935-threshold12-factor-and-anchor-little-o.md) and the [two-short-factor logarithmic bound](https://github.com/eliottcassidy2000/math/blob/7173f2a6847571576e2757e183ddc3d1e9b24675/research/riemann-erdos935-two-short-factors-log-saving.md).

Write W⁴ for the {8} site, so W is 3-full. The short factor W−1 of its predecessor W⁴−1 has the form c b^(12+s) u^12, where s=1 or 5, c belongs to a bounded finite set and b is squarefree. Indeed each odd prime of W−1 occurs in no other factor of W⁴−1; fold low valuations from the bounded discard, and the residue mod 12 of the 2-valuation of W−1, into c. Thus W=f(u)=C u^12+1 where C=c b^(12+s). Count W≤Y, and discard b>(log Y)^4 at cost O(Y^(1/12)(log Y)^(-s/3)) by summing b^(-(12+s)/12). For the retained range put T=(Y/C)^(1/12), which is of order Y^(1/12) up to log powers.

## Uniform roots for the moving fibres

Except for finitely many b, the negative squareclass of −C is neither −1 nor −3, because s is odd, b is squarefree, and c ranges over a finite set. The quadratic character of −C is then independent of the two quadratic characters modulo 12: the only negative squareclasses whose characters factor through modulus 12 are −1 and −3. The primes p≡11 mod 12 with (−C/p)=1 therefore occupy exactly 1/8 of the invertible classes modulo lcm(12,|disc Q(√−C)|). This modulus is O(b) with a bounded constant. On these primes, the equation u^12=−1/C has exactly two roots, since gcd(12,p−1)=2. The roots are simple. The residues giving exact valuation one in f occupy proportion 2(p−1)/p² mod p². They are all forbidden because W is 3-full.

Take any small fixed δ>0. On exp((log Y)^δ)≤p≤z, where z is a small fixed power of T, the modulus O((log Y)^4) is at most a fixed power of log p. The [Siegel–Walfisz estimate](https://kskedlaya.org/ant/chapter-11.html), summed over the selected residue classes and partially summed, gives a reciprocal-prime sum (1−δ) log log Y /8 + O(1), uniformly in b. The congruence sieve product is consequently O((log Y)^(-(1−δ)/4)).

For the finitely many exceptional b, use the primes splitting completely in the splitting field of the fixed binomial. This splitting field lies in Q(ζ₁₂, C^(−1/12)(−1)^(1/12)), of degree at most 48. Outside finitely many primes it gives 12 simple roots. Chebotarev and partial summation give at least (1−δ) log log Y/48 + o(log log Y) in reciprocal-prime mass, so the sieve gives the same quarter-log exponent with arbitrarily small loss. The constant need only be uniform over a finite exceptional list.

## Applying the sieve

For squarefree d the sieve remainder from counting u≤T in the forbidden classes mod d² is bounded by 12^ω(d)d. The local densities are at most 12/p; restrict to sufficiently large primes so the usual dimension-12 product bound is uniform. In [the upper-bound fundamental lemma](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) take level T^(1/4) and z a sufficiently small fixed power of T. The summed remainder is O(T^(1/2+o(1))) and the main term is O(T times the sieve product). Choosing δ small in terms of ε gives O_ε(T/(log Y)^(1/4−ε)) on every retained fibre. Finally ∑_b b^(-(12+s)/12) converges for both s, so summing and substituting Y≍X^(1/4) proves the result. This is a counting gain, not a proof that any admissible global triple exists.
