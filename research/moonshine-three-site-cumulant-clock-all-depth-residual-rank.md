# All-depth residual rank for the merged three-site corner clock

This extends [the six-read repair](https://github.com/eliottcassidy2000/math/blob/a55d8e74b869e6a49ffaea8ef5a2efcc7ebe971b/research/moonshine-three-site-six-read-resonance-repair-and-krawtchouk.md) and [the four-read resonances](https://github.com/eliottcassidy2000/abstract-structures/blob/85b6eec2df52d37fd627ad846735c7f2d649f3ee/research/moonshine-three-site-four-read-exact-smith.md). Keep squared weights A,B and q axes. Fix an odd prime p dividing q with A a unit. Split off the degree-zero unit and divide the entire positive-index block by q as before. We now determine when this residual block has already reached its maximum mod-p rank, at arbitrary observation depth. This does not determine the higher p-adic depths of the remaining slots.

If c=A+B is zero mod p, the stable residual rank is p-2. Otherwise let rho be either root over the algebraic closure of
```
z² + 2(B/A) z + 1 = 0,
```
and d its multiplicative order. The stable rank R is
```
R = p-1                         if d is even;
R = p-1-(p-1)/d                 if d>1 is odd and rho^p=rho;
R = p-1-(p+1)/d                 if d>1 is odd and rho^p=rho^(-1).
```
The choice of root makes no difference. For a positive-index block of size m>=R the residual rank is exactly R, already attained by the leading R-by-R matrix. In terms of the original Smith profile, there are exactly R nonunit slots of valuation precisely v_p(q) once enough marked indices are retained (in addition to the index-zero unit). The rest have higher valuation or are zero.

## A finite derivative clock gives the exponential expansion

The divided residual entry at positive indices i,j is the one-axis cumulant kappa_(i+j) mod p. If c is a unit choose lambda with lambda²=c. The scaled one-axis moment generating function in the coordinate z=exp(lambda t) is
```
f(z)=B/c + (A/(2c))(z+z⁻¹)
    = (A/(2c)) z⁻¹ (z-rho)(z-rho⁻¹).
```
This change of coordinate is used only for derivatives at the identity, not as a claim about a characteristic-p exponential series. In characteristic zero first compute the nth derivative using D=z d/dz; it is lambda^n (D^(n-1)(Df/f))(1). The resulting formulas have good reduction because f(1)=1, 2 and c are units. The identity therefore makes sense over the residue field in terms of rational functions and derivations.

Now D descends to the quotient by z^p-1=(z-1)^p in characteristic p, because D(z^p-1)=0. Evaluation at z=1 of every iterated D depends only on that quotient. Each z^(-k), 0<=k<p, is an eigenvector with eigenvalue -k. Also rho≠1 by c≠0, so 1-rho^p is nonzero. The finite identity in this quotient is
```
z/(z-rho) = (sum_(k=0)^(p-1) rho^k z^(-k))/(1-rho^p).
```
Add the expression for the reciprocal root and subtract the constant for the z⁻¹ factor of f. For every n>=2 the constant derivative drops out. Consequently
```
kappa_n = sum_(k=1)^(p-1) W_k (-k lambda)^n,
W_k = (rho^k-rho^(p-k)) / ((-k)(1-rho^p)).
```
The formula includes the repeated root rho=-1. It is an ordinary marked exponential decomposition, not a separation of the original q-axis matrix into scalar lines over an integral ring.

The nonzero coefficients occur exactly when rho^(2k-p)≠1. Since 2k-p is odd, none vanish for even order d. For odd d, Frobenius either fixes rho or exchanges the two roots, and d divides p-1 or p+1 respectively (d=1 is excluded). The equation 2k=p mod d has one residue class. In the first case it appears (p-1)/d times for 1<=k<p. In the second it is the class (d-1)/2; the last two residues d-1 and zero removed from a complete p+1 run do not affect it, giving (p+1)/d. This is the rank formula.

The nonzero bases -k lambda are distinct and themselves nonzero. Writing the positive-index Hankel as a Vandermonde factor, the diagonal W factor, and the transpose, proves the rank upper bound for every m and nonsingularity at m=R. Rank over the residue field and this invariant-factor count agree after scalar extension.

If c=0, the reduced one-axis moment sequence is 1,A,0,... in even orders. The cumulants reduce to those of 1+A t²/2: kappa_(2j)=(-1)^(j-1)(2j-1)! A^j/2^(j-1), with all odd ones zero. Thus the last nonzero cumulant has index p-1. The leading (p-2)-square positive-index block has a nonzero anti-diagonal at total index p-1 and zeros beyond, while every further row or column vanishes. This gives rank p-2.

## A finite marked clock at every higher precision

When c is a p-unit, work over an integral extension containing lambda. At precision p^k use the same Laurent quotient but by z^(p^k)-1. The derivation D descends because D(z^(p^k)-1)=p^k z^(p^k). The quotient has the basis z^j, j modulo p^k, and D acts diagonally with coefficient j; evaluation at 1 is unchanged. For any positive q (not just q divisible by p),
```
M_n/(q lambda^n) = D^(n-1)[ f^(q-1) Df ](1),     n>=1.
```
Thus reduce the bracket in that quotient, expand in the cyclic basis, and read a fixed linear combination of the powers j^(n-1). Entries with p dividing j disappear for n>=k+1, while unit entries are periodic in n with period phi(p^k). Consequently the normalized moment clock is **eventually phi(p^k)-periodic modulo p^k**, with this explicit transient bound, at every unit c and for all q. This is an upper period on the marker, not a claim that the period is always minimal. If v_p(q)>=k, the direct-summand normalized entries also agree with the cumulant clock at that precision; this follows from the same integer polynomial in q used at residue level above.

This calculation uses a marked exponential basis only after reduction, unlike [the integral Y555 comparison](https://github.com/eliottcassidy2000/math/blob/a3ba4157de135e72878977d99f8900081465bbe6/research/y555-triflection-toda-transfer-and-ramified-root-quotient.md) and [the six-read unit-pivot calculation](https://github.com/eliottcassidy2000/math/blob/a55d8e74b869e6a49ffaea8ef5a2efcc7ebe971b/research/moonshine-three-site-six-read-resonance-repair-and-krawtchouk.md). Those are the appropriate layers for higher precision; the present residue model counts how many directions ever reach the baseline and supplies the spectral reason for that count.
