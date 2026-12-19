# Every frozen-axis polynomial Pollock family misses odd pinned roots

[Kaczynski's quadratic-parameter family](https://github.com/eliottcassidy2000/math/blob/d7ae415e867e295fdcaf431fa892805b917bcbd0/research/pollock-pinned-quadratic-parameter-family.md) attains about √X pinned roots using the frozen ratio Z/m=1/10 and an auxiliary integer parameter. This construction cannot be made to meet an odd pinned root by selecting a better frozen ratio or increasing the polynomial degree: **any fixed-ratio family with rational polynomial coordinates in an auxiliary parameter, positive pinned witnesses at arbitrarily large parameters, and unbounded root, has only even integral roots.** This does not exclude Pell families with odd roots, or polynomial families whose ratios all vary.

## The rational direction at infinity

For a pinned tetrahedral target m³ with fixed singleton index m and total index 5m, the FCC equation is
```
3m(X²+Y²+Z²)+3XYZ=m(m²+5).
```
If Z=cm, cancellation as a polynomial identity gives
```
Q_c(X,Y)= (1/3−c²)m²+5/3,  Q_c(x,y)=x²+y²+cxy.
```
The positive indices and their sum bound the FCC coordinates by O(m). Thus if m,X,Y are rational polynomials in the auxiliary parameter and produce witnesses along an unbounded sequence with m→∞, the degrees of X,Y are at most that of m. Their leading ratios give a rational solution of
```
Q_c(x,y)=1/3−c².
```
It also follows by taking limits in the exact identity. There is no assumption that the auxiliary parameter is rational in m.

At any *odd* integral root on this same frozen axis, c∈Z₂ since c=Z/m. The FCC condition says the number of odd coordinates is zero or two. All-even contradicts the displayed pinned equation modulo four. With two odd coordinates, the even coordinate E satisfies E²+uE≡0 mod 8 for some odd unit u (divide by 3m and subtract the squares of the other coordinates). Since E+u is odd, 8|E. Therefore c must be an odd 2-adic unit or belong to 8Z₂.

If c is odd, then for any nonzero rational 2-adic pair, normalize until both coordinates are integral and at least one odd. The normalized value Q_c is odd, because x²+y²+xy is nonzero on the three nonzero binary pairs. Hence the valuation of Q_c before normalization is even. But 1/3−c² has valuation one. If c∈4Z₂, the normalized Q_c is 1 mod 4 with one odd coordinate, or 2 mod 4 with two. To equal the unit 1/3−c² the normalization must have no power of two and the first case must occur. That gives 1 mod 4 instead of the required 3 mod 4. These two cases rule out the rational direction from any odd witness, even if it were an isolated odd specialization of the polynomial family.

## Exact local test for all other fixed ratios

In the real range |c|≤1/√3 relevant to a positive unbounded family, there is no degeneracy c=±2. Over Q₂ alone, the direction equation has the following complete test:
* If v₂(c)<0 it is soluble. The discriminant c²−4 is a square, since 1−4/c²≡1 mod 16; the binary form splits into two independent linear factors.
* If v₂(c)=0 or v₂(c)≥2 (including c=0) it is insoluble by the two calculations above.
* If v₂(c)=1, write c=2u, u a 2-adic unit, and put D=u²−1. Then it is soluble exactly when the odd part of D is 1 mod 4.

For the last case complete the square as Q_c=(x+uy)²−Dy². The target 1/3−4u² is 7 mod 8, so its square class is −1. Thus the form must represent −1. For y≠0 this is the same as writing D as a sum of two squares using D=(z²+1)/y²; a sum-of-squares presentation gives the reverse substitution after choosing the nonzero second coordinate. If D is a square the form splits directly. The elementary 2-adic two-square criterion is that the odd part is 1 mod 4: necessity follows by normalizing a pair and checking the squares mod 8, sufficiency follows because a unit 1 mod 8 is a square and a unit 5 mod 8 is a square plus 4, with multiplication by 2 available via (a+b)²+(a−b)². The ratio 1/10 lies in the split case v₂(c)<0. Its quadratic family and the odd-root pinned Pell families thus occupy genuinely different dyadic regimes. This is a directional obstruction, not a restriction on the existence of individual odd pinned solutions.
