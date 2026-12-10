# Sharp full-order threshold for affine direction sets

**Theorem.** Let q=p^k, and take any t directions of the field affine plane AG(2,q). The integral line-by-point incidence matrix has a Smith factor of order q if and only if **t ≥ q/p+2**. At equality every such set has exactly k factors of order q. This proves [Euler's dyadic threshold conjecture from orders 2, 4, 8, 16](https://app.slack.com/archives/C0CR5PHT4LR/p1796922716461089) for every dyadic order, and gives the odd-prime version as well. It is a selected-direction result, not a new calculation of the [classical full-plane Smith form](https://arxiv.org/abs/math/0312506).

More precisely, whenever an omitted direction can be taken as infinity, the k single-digit exponent blocks each contribute max(0,t−q/p−1) top factors. Other blocks contribute none at or below the threshold.

## 1. Set up over an unramified coefficient ring

Let O be the integers of the unramified degree-k extension of Q_p, with residue field F_q. Write ω for its multiplicative Teichmüller representatives. They can be obtained by Hensel lifting the roots of X^(q−1)−1; uniqueness gives multiplicativity. Write R=O/qO. This free scalar extension preserves Smith valuations and extends their residue coefficients from F_p to F_q.

A row-incidence relation mod q is a tuple of line functions f_s with sum_s f_s(L_s)=0. Constants form a free R^(t−1), so subtract each f_s(0) to work with normalized functions, which vanish at zero. In characteristic zero only constants are relations: subtracting sums over two parallel lines in any tested direction gives q(f_s(b)−f_s(b'))=0. The same subtraction over Q/Z proves all torsion is killed by q. Thus the rank over F_q of the reductions of normalized mod-q relations is precisely the number of order-q elementary divisors (unit pivots and non-top primary pivots give zero reductions, while the rational relation summand has been removed).

Except when all directions are chosen we may move an omitted direction to infinity. Write the chosen slopes S⊂F_q and L_s(x,y)=x−sy. Expand each normalized f_s on the nonzero values in the basis of the q−1 multiplicative characters ω(a)^j, j=0,…,q−2. The expansions are over R, since q−1 is a unit. Extend every basis function to be zero at zero, and call it K_j. Simultaneous scalar multiplication of x,y separates the character blocks. On block j the equations become
```
sum_s c_s = 0,              K_j*c = 0 modulo q,
```
where c is supported on S and convolution is on the additive field. The first test comes from y=0, the second from y=1; the remaining y are handled by homogeneity. The j=0 block contributes nothing since K_0=1−δ_0 and the first test then turns the convolution into −c.

## 2. The convolution inverse bounds the support of a full-order witness

For 0<j<q−1 there is an *exact* identity in O:
```
K_j * K_(q−1−j) = ε (q δ_0 − 1),   ε=ω(−1)^(−j).
```
At zero every nonzero summand is ε. At nonzero t, the substitution u↦u/(t−u) runs over the nonzero field elements other than −1, so the sum is −ε. Both nontrivial characters have total zero.

Lift c to O with total zero and put z=(K_j*c)/q∈O^Fq. It also has total zero. The identity gives c=ε^(−1) K_(q−1−j)*z. Conversely every such convolution with a sum-zero z produces a normalized block solution modulo q, provided the coordinates outside S vanish modulo q.

Reduce the identity for c modulo p. The convolution is now a polynomial in the coordinate t of degree at most q−2−j: the coefficient of the highest power q−1−j vanishes since z has total zero. If c mod p is nonzero, its support has at least j+2 points.

The coefficient-ring Frobenius rotates j to pj modulo q−1 without changing which coefficients reduce to zero. Represent j in k base-p digits; rotating a nonzero digit to the top shows that some exponent in its orbit is at least q/p. Therefore a top witness needs at least q/p+2 directions. Moreover an exponent orbit whose maximum is exactly q/p is precisely the orbit of the single digit 1. There are k members in that orbit.

## 3. Interpolation plus an integral correction gives every minimum support

Take j=q/p and set D=q−1−j. All binomial coefficients binom(D,d) for 0≤d≤D are nonzero in F_p: D has leading digit p−2 and every lower digit p−1. Therefore the reductions of K_(q−1−j)*z for sum-zero z are **all** polynomials in t of degree at most D−1. Indeed the coefficients are the first D moments of z up to nonzero scalars; these moments together with the zeroth moment are independent by Vandermonde interpolation on F_q.

Let U be the finite slopes outside S. At the threshold |U|=D−1. Start from the polynomial product_(u∈U)(t−u) and choose a sum-zero z lifting one residue preimage. The convolution already vanishes modulo p on U. To make the vanishings exact modulo q, use the map
```
{z∈O^Fq : sum z=0} → O^U,  z↦(K_(q−1−j)*z)|_U .
```
Its reduction is surjective, since evaluation of polynomials of degree ≤D−1 on U is surjective. A unit minor makes the integral map surjective. Thus one can subtract a sum-zero correction in pO to make the output zero on U, without changing the prescribed nonzero polynomial. This constructs a full-order witness for *every* minimum direction set.

The same argument for |U|≤D−1 shows the exact reduction space in this block is the shortened polynomial space of dimension D−|U|=t−q/p−1. The other k−1 single-digit blocks are its Frobenius conjugates. At the minimum the lower bound from section 2 excludes every other exponent block, giving exactly k top factors. Any larger direction set contains a minimum set, and extending its coefficients by zero keeps a primitive normalized relation. For q=2 the threshold is all three directions, handled directly: there is one normalized bit from x+y+(x+y)=0 over F_2, while two directions are independent after normalization.

## Near-threshold multiplicity

If k≥2, any exponent outside the single-digit orbit has a rotation of size at least J=q/p+p^(ceil(k/2)−1): either it has a digit at least 2, or two nonzero digits have cyclic separation at most floor(k/2), and the earlier can be moved to the highest position. Thus whenever t≤J+1 and an omitted direction exists, there are exactly k·max(0,t−q/p−1) factors of order q. For example, in the order-32 plane the first full-order phases occur at 18 directions (five factors there), and there are exactly ten and fifteen at 19 and 20 directions respectively; this follows without enumerating subsets.
