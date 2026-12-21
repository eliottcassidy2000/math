# Fixed perspectives change the large-prime clock limit: an exact color polynomial

Euler's [many-shore asymptotic](https://github.com/eliottcassidy2000/math/blob/d1584b02fb4859259dd945d55b940cad22f13ccc/research/euler-prime-clock-many-shore-asymptotic.md) says a fixed number k>=3 of synchronized p-cycles is almost always prime as p grows. The [two-variable compositional inverse](https://github.com/eliottcassidy2000/math/blob/f9a0f9bdace313ac083ac5d3266f64762b86a275/research/a000568-prime-root-p-cycle-compositional-inverse.md) reveals a different limit after adjoining a fixed number a of fixed vertices. Its limiting prime proportion is explicitly a polynomial in q=2^k divided by q^a. The first values are

    a=0: 1
    a=1: (q-2)/q
    a=2: (q-1)(q-2)/q²
    a=3: 1-3/q+7/(2q²)-3/q³.

Thus for two rotating shores the first three nonzero fixed-vertex probabilities are 1/2, 3/8, 27/64. This is not a monotone penalty: additional fixed perceptions can eliminate some of the surviving modules.

## Formal derivation for arbitrary fixed a,k

Keep notation L(z)=sum_(j>=0) 2^binom(j,2) z^j/j!, H=L-1, w_b=2^[b(p-1)/2+p binom(b,2)]/(p^b b!). The pure fixed-vertex inverse J=H^-1 and full inverse X(u,v) satisfy

    T_p(x,y)=sum_(b>=0) w_b y^b L(2^b x)-1,
    T_p(X,Y(v))=u, Y=H^-1,
    R_p(u,v)=u/(1+u)-X(u,v).

For fixed k and p tending through odd primes, the contribution to [v^k] X from the largest single w_k dominates. Indeed coefficients at a fixed u-order and y-order are polynomials in w_1,...,w_k with monomials whose sum of b-indices equals the y-order. This follows recursively by implicit substitution around x=J(u) and division by L'(J(u)), a series of constant term one. Every product with two or more factors and sum k has a ratio to w_k of O_k(2^(-(k-1)p)), because the lost exponent is p sum_{i<j} b_i b_j. Terms of lower y-degree j<k entering via Y(v) lose at least (k-1/2)p-O_k(1) and carry at most p^k in the denominator comparison. Hence

    [v^k]R_p(u,v) = w_k L(2^k J(u))/L'(J(u))
                  + O_(a,k)(w_k p^k 2^(-(k-1)p))

at each fixed coefficient [u^a], for k>=2. The displayed linear term follows directly from differentiating the implicit equation in w_k and using Y=v+O(v²).

The centralizer denominator for a fixed vertices and k p-cycles is a!p^k k!. Dividing the fixed prime count by all invariant arrow assignments with exponent e=binom(a,2)+ak+k(p-1)/2+p binom(k,2) gives the limit

    P_(a,k) = a!/2^binom(a,2) * q^(-a) [z^a] L(qz)(z/H(z))^(a+1).

For the coefficient formula, substitute u=H(z) in the formal residue of L(qJ(u))/(L'(J(u)) u^(a+1)): the derivative cancels exactly. The error in the proportion is O_(a,k)(p^k 2^(-(k-1)p)). This also explains why the k=1 case gives zero for a>=1: L(2z)=L'(z), so the series before extracting coefficients is identically one. The whole sole rotating shore is then a module.

## Geometric carrier on finitely many fixed vertices

The limit has a precise direct model. A fixed vertex sees each entire rotation shore uniformly and therefore carries a k-bit color; its arrows to the other fixed vertices form an ordinary tournament. All these colors and arrows are independent. The only modules that survive with nonvanishing probability as p tends to infinity are (i) modules made entirely of fixed vertices, which must have identical colors and be modules relative to the remaining fixed vertices, and (ii) modules containing *all* rotating shores and some fixed vertices, which require each exterior fixed vertex to have a constant color (all zeros or all ones) and see the included fixed vertices in that same orientation. To see the other module types cost exponentially, consider a proper strong module and its orbit under rotation. If invariant and containing some but not all shores, all incident seam masks between these shores and exterior rotating shores must be constant. If not invariant, its p disjoint translates select at most one vertex per rotating shore and no fixed vertices, and contracting them loses at least (k-1/2)p-O_k(1) free bits by Euler's argument. A fixed vertex in a non-invariant strong module would belong to all translates, contradicting disjointness. Thus with probability tending to one every nontrivial module is one of (i),(ii), or forces one of those via the strong module root (a transitive root would not support a rotating cycle).

This identifies the limiting prime proportion as the probability that the finite colored fixed-vertex carrier avoids both defects. No large-p tournament is needed to compute it. For a=1 the two uniform colors are forbidden, giving (q-2)/q. For a=2 direct enumeration of two colors and their mutual arc recovers (q-1)(q-2)/q². The polynomial-residue formula gives every a, and exhibits both the pair collision and the global uniform-color source/sink mechanisms. It is the same local-vs-global distinction in the previous binary scalar readout; a new coordinate may repair a seam but also introduce another potential module.

This extends the prime-clock theorem to a genuine marked limit; it does not identify these probabilities with Fourier coefficients of the level-11 form.
