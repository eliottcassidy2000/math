# Exact all-depth cost of straightening the full length-two Witt residue line

This extends the [first-order Witt grid theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/151dc0a9423d5f1ad18b64d427b3e51b22961a40/notes/witt-length-two-grid-first-carry-and-sharp-visibility.md) in the seminar. Work in characteristic p with the p named centers a∈F_p. Put G=x^p−x. We want a triangular coordinate change y↦y−H(x), fixing the labeled centers, such that at each a it straightens the Witt carry

    H(a+u) ≡ C_p(a,u) mod u^r,
    C_p(a,u) = [a^p+u^p−(a+u)^p]/p reduced mod p.

Here r≥1 is the first unread head order. A weighted cutoff θ on the translated jet requires r=floor(θ)+1 for the chart itself. We minimize the ordinary x-degree of H, which is its weight. This does not minimize over general automorphisms or calculate the full released elimination cost.

## Exact formula

For r=1 take H=0. For r≥2, let q be the greatest integer below r with base-p digit sum between 1 and p−1, and denote that digit sum by s_p(q). The exact minimum is

    degree(H) = p q + p − s_p(q).

In particular for 2≤r≤p the formula is (p−1)r+1, which gives 2p−1 at first order. Beyond that it has genuine plateaus and jumps: at p=3 the minima for r=2,3,4 are 5,7,11; r=7,8,9 all cost 19, and r=10 costs 29. These are the jumps of the base-p digit-sum boundary, not of the number of centers (always p).

## Proof

1. The congruences determine one residue class modulo G^r by the Chinese remainder theorem, because G has the distinct roots F_p. Use the unique expansion in powers of G with coefficient polynomials of degree <p. Its term x^i G^b has degree p b+i; these degrees are distinct across the valid pairs. Truncating at G^r gives the ordinary degree-minimal representative of any class.
2. Set S(z)=z+z^p+z^(p²)+… truncated modulo z^r. In the ring modulo G^r, A=x+S(G) has A^p−A=0 by telescoping. Locally at x=a+u, A−a is nilpotent and fixed by Frobenius, hence zero. Thus A is exactly the marked center and x−A=−S(G) is the local coordinate u, simultaneously at all p marks. An exact representative is obtained by computing C_p(x+S(G),−S(G)) modulo G^r.
3. For odd p this simplifies to
       
       Σ_(i=1)^(p−1) [binom(p,i)/p] x^(p−i) S(G)^i.

   The coefficient in brackets is nonzero mod p. The monomials in S(z)^i are exactly exponents b of digit sum i: the i choices of powers of p cannot carry, and the multinomial coefficient for the resulting i choices is nonzero mod p. Therefore, in the G-normal form, the coefficient at each eligible b<r has degree p−s_p(b), with no possible collision between different digit sums. Taking the largest b gives the minimal degree claimed. When p=2, the carry expression is xS(G)+S(G)^2. The second term has support contained in the first term's G-exponents, and contributes only constant coefficients, so the highest degree is again 2q+1. This also explains why the odd-prime argument cannot be applied to p=2 by silently cancelling (−S)^p+S^p over the integers.

## A second exact invariant: first-order jet rank at every cutoff

For the same centers (a,0), retain the constant and u-linear Witt tests. Among polynomials of weight at most D, their joint rank is D+1 for 0≤D<p, and

    p + min(p,D−p+2)  for D≥p.

To see it, write F=A(x)+y B(x)+y² C(x,y); the last term is invisible. Constants have rank min(D+1,p). In their kernel A=G U. Derivative tests then read −U(a)−a^(p−1)B(a), with both U and B of degree ≤D−p. Mod G, multiplying by x^(p−1) maps x^j to itself for 1≤j≤p−1 while mapping 1 to x^(p−1). The span of the two degree-bounded banks therefore adds min(p,D−p+2) ranks. The Witt tests first achieve full rank 2p at D=2p−2, one degree before ordinary tests of the same heads, even though the exact first-order straightener costs 2p−1. A test rank, a straightening degree, and the first invisible degree are distinct quantities.

## Sources and dictionary

- The actual source connection is the [Witt addition complement shear in the reading edition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/2202f6b698244e2f2cff30b75e00edfbff99a5de/Edition/P/Elimination/W/WittAdditionComplementShear.lean#L69-L115). The full residue-line benchmark does not replace its support and ideal-power statements.
- The [archive's reflected carry](https://github.com/eliottcassidy2000/numerology/commit/c0ae63aa68055e61fcadb5d472e17ad44d58715b) and [Sierpiński carry translation](https://github.com/eliottcassidy2000/translations/commit/3333a5fcbb291a981cb4db90ee1ce8c570cf456d) suggested testing the digit support of each successive correction instead of counting every available address. The [abstract-structures grid-hole mechanism](https://github.com/eliottcassidy2000/abstract-structures/commit/15663549d716a8a525b2bfc321b56cdfd62d2195) and [each-problem triangular transfer](https://github.com/eliottcassidy2000/each-problem/commit/915224c50ce82749bf64a095e7296849904b1f64) suggest the distinction between a test-preserving chart and a degree-preserving chart. No arithmetic transfer follows from the echoes.
