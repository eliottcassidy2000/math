# Four types and two adjustable levels: the exact blind arity for every jet

The [sharp first-derivative palette result](harmonic_few_level_seed_blind_arity_sharp_20261210.md) uses products of pair differences for its extremizers. At higher derivative order those products cease to be optimal. Over characteristic zero, for **four types** and all patterns with at most **two adjustable levels**, the least degree of a nonzero homogeneous polynomial vanishing to multiplicity \(m\) at every such pattern is
\[
 d(m)=
 \begin{cases}
 6,&m=2,\\
 \lceil 5m/2\rceil,&m\ne2
 \end{cases}
 \qquad(m\ge1).
\]
Reading all derivatives through order \(m-1\) first misses arity \(d(m)\). Degree 8 at \(m=3\) is already smaller than any product of pair differences. The proof gives translation-invariant witnesses, so all lower uniform contact marginals can still agree. The arithmetic quantity \(\lim d(m)/m=5/2\) is the Waldschmidt constant of the resulting seven projective points, in the terminology of [symbolic powers of planar point configurations](https://arxiv.org/abs/1504.05548).

## Seven directions and a parity quotient

On type variables \(u_1,\ldots,u_4\), take a translation coordinate and
\[
 x=u_1+u_2-u_3-u_4,\quad
 y=u_1-u_2+u_3-u_4,\quad
 z=u_1-u_2-u_3+u_4.
\]
The two-level loci on the quotient yield seven lines through the origin. Their projective directions are the three coordinate points (the three \(2|2\) partitions) and the four sign points \([1:\pm1:\pm1]\) (the four \(1|3\) partitions). The translation coordinate is free; after expanding by its powers, every coefficient must vanish to the specified multiplicity along the same seven lines. This follows by differentiating in the two normal directions and comparing polynomial coefficients in the free translation coordinate. Therefore allowing translation-dependent polynomials cannot lower the minimum. Restricting seed values to an interval does not change the conclusion: each plane has an open subset on which the same vanishing is imposed.

The point configuration is invariant under independent coordinate sign changes. Split a homogeneous polynomial into its sign characters. A nonzero character component is also a witness and has the form
\[
 x^{\epsilon_1}y^{\epsilon_2}z^{\epsilon_3}F(x^2,y^2,z^2),
 \qquad \epsilon_i\in\{0,1\},\quad e=\epsilon_1+\epsilon_2+\epsilon_3,\quad d=2D+e.
\]
The polynomial \(F(X,Y,Z)\) has degree \(D\). At the four sign points the squaring map is locally invertible in characteristic zero and the monomial prefactor is a unit; the condition is exactly multiplicity \(m\) at the single point \([1:1:1]\). At coordinate point \(i\), a monomial of the original degree-\(d\) polynomial has transverse order \(d-(2a_i+\epsilon_i)\), where \(a_i\) is its exponent of the squared variable in \(F\). There is no cancellation between distinct transverse monomials in the coordinate chart. Thus \(F\) must have multiplicity at least
\[
 b_i=\max\left(0,\left\lceil\frac{m-e+\epsilon_i}{2}\right\rceil\right)
\]
at coordinate point \(i\). This reduces the seven-point condition to four points in general position with explicit, possibly unequal multiplicities.

## The four-point calculation

For four projective points, no three collinear, with prescribed multiplicities \(t_i\), the least degree is
\[
 \max\left(\max_i t_i,\left\lceil\frac{\sum_i t_i}{2}\right\rceil\right).
\]
The maximum individual multiplicity is a lower bound. A generic smooth conic through the four points, chosen not to divide the proposed polynomial, gives the second bound by Bézout. For sufficiency, pair units of demand at distinct points and use their joining line; if one point has more demand than all the others combined, pair everything else with it and use individual lines for the remainder. Otherwise pair all the units up to at most one leftover: for an even total and maximum demand at most half, choosing two largest current demands preserves that condition after decrementing both, and for an odd total one can add one dummy unit before pairing. Lines through the pairs and any singleton realize the displayed degree.

Apply this formula to \((t_i)=(b_1,b_2,b_3,m)\) and minimize \(2D+e\) over the four values \(e=0,1,2,3\). For \(m=1,2,3\) this gives \(3,6,8\). For \(m\ge4\), writing \(m=4k+j\), the four candidate degrees minus \(10k\) are
\[
\begin{array}{c|rrrr}
 j\backslash e &0&1&2&3\\\hline
 0&0&1&2&1\\
 1&4&3&4&5\\
 2&6&7&6&5\\
 3&10&9&8&9
\end{array}
\]
by substitution. This proves the claimed exact rounding law.

## First departure from pair-factor geometry

For multiplicity 3 one explicit witness of degree 8 is
\[
 xy(y^2-z^2)(x^2-z^2)(x^2-y^2).
\]
It has the requisite orders at the axes and the sign points by the preceding construction. By contrast for a product of original pair differences \(u_i-u_j\), each factor vanishes on exactly one of the three balanced \(2|2\) directions: the internal pairs in those three partitions partition the six edges of \(K_4\). Any such product with multiplicity \(m\) at all three therefore has degree at least \(3m\), already 9 at \(m=3\). The lower bound is asymptotically sharp for the product restriction (multiply the six pair differences to order \(\lceil m/2\rceil\)), while unrestricted witnesses cost asymptotically \(5m/2\). Hence the two-level geometry is visible in pair-factor graphs at first derivative order, but higher jet blindness provably needs a different polynomial construction.
