# One fixed rational form attains the maximal root-gate saving on a prime lane

[The finite-field construction](https://github.com/eliottcassidy2000/math/blob/594e049c88b15b84098c364343e164008457685b/research/nemenyi_roth_arbitrary_root_gate_rank_frontier_sharp_total_saving_20261215.md) attains the sharp r−2 total-degree saving with denominator t, but chooses the complementary form after seeing p. Here **both the squarefree binary form and the denominator are fixed over Q once**. They attain the same saving at every sufficiently large good prime p≡3 mod 4. This is compatible with the [cross-prime denominator rigidity](https://github.com/eliottcassidy2000/math/blob/6be34e3f9335ead69b735fe17d0a6dfbf9e24e97/research/roth_root_gate_cross_prime_denominator_rigidity.md): the denominator really is a monomial. The input is not claimed to work at all prime slopes.

## Construction

Choose any r≥2 distinct nonzero rational squares a_i=s_i², and let G=Π_i(t−a_i). Interpolate D of degree <r with
```
D(a_i) = 1/[s_i³ G′(a_i)].
```
For a nonzero rational number c fixed below, write f=G h with h=−(D²+c²G²), of degree exactly 2r. Its homogeneous form has degree 3r, and neither axis is a root: G(0)≠0 and D(0)²+c²G(0)²>0. The named roots are simple since D(a_i)≠0. Over Q(i) the two factors D±icG have no common root. A repeated root of either must be a critical point of D/G with value ±ic. There are only finitely many critical values, so choose a positive rational c avoiding them. This makes one squarefree form, independent of p.

Reduce at an odd good prime on the lane p≡3 mod 4. A zero of D²+c²G² over F_p would require D=G=0, since −1 is nonsquare. This is impossible outside finitely many coefficient or resultant primes. Consequently the only rational unit roots are the prescribed a_i. Their derivative weights are
```
w(a)=a f′(a)=−1/[a² G′(a)].
```
With N=p−1 and W=(t^N−1)/G, these are exactly W(a)/a, so the whole root correction is W/t. Its canonical polynomial is (W−W(0))/t+W(0)t^(N−1), which has degree N−1. The rational representation has total degree N−r+1, sharp by the nonroot zeros and the nonconstant denominator cost. Thus it saves r−2 uniformly on this lane. Clear rational coefficients if an integral form is wanted: the resulting fixed nonzero scalar multiplies the gate and leaves all degree statements unchanged.

## Explicit degree-nine example

For squares 1,4,9 take
```
G=t³−14t²+49t−36,
J=5t²−61t+146,
f_int=G(J²+G²).
```
Here D=J/2160 and c=1/2160; the interpolation values are 1/24, −1/120, 1/1080. The complementary factor is already squarefree modulo 7: its coefficients in ascending order are (2,3,1,4,4,0,1), with gcd 1 against its derivative. The three roots remain distinct and coprime to it there. The rational correction for f_int is 2160² W/t. The least polynomial degree p−2 falls to p−3 in total rational degree, on the fixed p≡3 mod 4 lane outside finitely many reductions.

This separates three different statements: existence over one field, persistence for one integral form on a preassigned prime lane, and a bound at the actual selected nonroot. No claim is made that the released Roth selector has to choose this lane, that the rational correction lies in its polynomial terminal rows, or that a common higher Witt lattice follows. See [root-moment atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/09f78024feb860c4532b4a2072b5941c3a153a4b/abstract-concepts/root-gate-fourier-moments-and-binomial-rigidity.md), [marked staircase](https://github.com/eliottcassidy2000/translations/commit/c88b31a98d24f18a5fdb5234680259f8a0c1acf6), and [local Witt tests](https://github.com/eliottcassidy2000/each-problem/commit/594adfc908b68424e69cac5e9e20a6d0b802b8fc).
