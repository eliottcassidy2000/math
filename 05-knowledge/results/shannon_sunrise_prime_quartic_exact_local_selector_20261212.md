# The prime sunrise sieve is the full local test for the minus-one quartic

For a prime parameter $T>9$, [Gauss's factor-and-valuation sieve](https://github.com/eliottcassidy2000/math/commit/04e0d3a8f305732998fbb619a8d34f0ff5ec72f6) orients any positive rational lift into the descent quartic
$$
\mathcal C_T:\qquad N^2=-M^4+A M^2 E^2-16TE^4,\qquad A=T^2-6T-3 .
$$
The following is an exact local converse, not a global one.

**Theorem.** The smooth projective quartic $\mathcal C_T$ has a point over every completion of $\mathbb Q$ if and only if:
1. $T\equiv11\bmod24$;
2. $T-1$ has no prime factor $q\equiv3\bmod4$;
3. for each $q\equiv3\bmod4$ dividing $T-9$, the valuation $v_q(T-9)$ is even and $(3/q)=1$.

These are the sieve conditions including the full phase at two. Thus there is no additional local obstruction on this descent class beyond those tests; a surviving prime is not necessarily a rationally inhabited positive fiber.

## Necessity

At odd $q\equiv3\bmod4$ dividing $T-1$, reduction is $N^2=-(M^2+4E^2)^2$, which has no primitive solution. For $q$ dividing $T-9$, use $\delta=T-9$ and the identity
$$
N^2+(M^2-12E^2)^2
=\delta[(12+\delta)M^2E^2-16E^4].
$$
Reduction forces $E$ to be a unit and $M^2\equiv12E^2$. The bracket is a unit with reduction $128E^4$, hence sum-of-two-squares valuations force even $v_q(\delta)$. Here $q=3$ cannot divide $T-9$. At $q=3$, $T\equiv1\bmod3$ would have been excluded by the $T-1$ test.

At two, write $T=1+4t$ if $T\equiv1\bmod4$. Primitive reduction modulo 16 forces $M$ even and $E$ odd. Write $M=2m,N=4n$. Reduction modulo 4 forces $m$ odd, and the right side of the divided equation is then $4[(t-1)^2-2]\bmod16$, either $8$ or $12$. This excludes $T\equiv1\bmod4$. Combining the tests at two and three gives $T\equiv11\bmod12$. The possibility $23\bmod24$ would make $(T-1)/2\equiv3\bmod4$, an odd number with a prime divisor $3\bmod4$, already excluded.

## Sufficiency, place by place

- **Real place.** $A>0$ and $A^2-64T=(T-1)^3(T-9)>0$. The quadratic in $M^2/E^2$ is positive on a nonempty interval of positive values.
- **Two.** For $T\equiv3\bmod4$, set $M=2,E=1,N=4n$. Then $n^2=(T^2-10T-7)/4$ is a 2-adic unit congruent to $1\bmod8$ (write $T=3+4t$), so it is a square.
- **Three.** For $T\equiv2\bmod3$, set $M=0,E=1$; $-16T$ is a 3-adic square.
- **Odd $q\equiv1\bmod4$.** Set $E=0,M=1$, and use that $-1$ is a square.
- **The prime $q=T$.** Modulo $q$, with $E=1$ and $N=M y$ the equation for nonzero $M$ is $y^2+M^2=-3$. The norm has $q+1$ representations, of which at most two have $M=0$. The resulting point is nonsingular (use the derivative in $y$ or $M$), so it lifts.
- **Odd $q\equiv3\bmod4$ dividing $T-9$.** Write $\delta=q^{2j}u$ with $u$ a unit and choose $m_0\in\mathbb Z_q^\times$ with $m_0^2=12$. Put $E=1$, $M=m_0+q^j x$, $N=q^j y$. Divide the displayed norm identity by $q^{2j}$. Its reduction is $y^2+(2m_0 x)^2=128u$, a nonzero norm target. Finite-field norm surjectivity and nonsingularity give the required Hensel lift. For example $T=251$ uses this branch at $q=11$, since $T-9=2\cdot11^2$.
- **Remaining odd primes.** The binary quartic has separable reduction: its discriminant can vanish only at $2T(A^2-64T)=2T(T-1)^3(T-9)$. The smooth genus-one reduction has a rational point by Hasse, and smoothness lifts it.

Projective local points on a coordinate axis can, if desired, be perturbed off the axis within the corresponding smooth local chart.

A reduced-factor census under $10^6$ gives $2{,}523$ everywhere locally soluble prime parameters. The first ten are $11,59,83,131,179,227,251,347,467,563$. This counts local solubility of the chosen genus-one covering, not rational points on it, and makes no assertion about a Hasse principle for this family.
