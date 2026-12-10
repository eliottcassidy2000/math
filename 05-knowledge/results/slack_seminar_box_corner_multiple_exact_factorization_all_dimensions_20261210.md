# Exact factorization test for corner-count multiples of boxes

The four-term rectangle classification extends to arbitrary dimension. Normalize the box stencil to have constant term one and no coordinate factors, after a monomial shift. Then it has a multiple with exactly the $2^d$ corners if and only if its variables split into disjoint blocks of these types:

- A single-variable factor whose root ratios are roots of unity, with simple roots required in characteristic zero. This is exactly the binomial-multiple condition.
- A multivariable factor that is one irreducible corner polynomial in characteristic zero; in positive characteristic, over the algebraic closure it may instead be a power of a primitive irreducible corner polynomial.

Here a corner polynomial has just the vertices of its coordinate box, all with nonzero coefficients. In positive characteristic, primitive means the side exponents have no common factor of the characteristic. The statement concerns all tied coefficients; it is not a bound for independently changing incidences.

## Factorization of a corner polynomial

Work first over the algebraic closure. In positive characteristic remove a common Frobenius power from all the side exponents of a corner polynomial $G$. Choose a variable $X_i$ whose side exponent $m_i$ is prime to the characteristic. In characteristic zero choose any variable. Write
\[
G=A+X_i^{m_i}B, \qquad H=\gcd(A,B).
\]
The two polynomials $A,B$ themselves consist of the full corners on the other variables.

If $A/B$ is not constant, $G/H$ is irreducible: consider an irreducible polynomial $P$ appearing with nonzero valuation in $A/B$, and a variable $X_j$ on which $P$ depends. As polynomials in $X_j$ over the fraction field of all other variables, $A$ and $B$ are binomials with the same side exponent $m_j$. In characteristic zero all roots are simple. In positive characteristic over the algebraic closure of that fraction field all roots have the same multiplicity $p^{v_p(m_j)}$. Therefore the multiplicity of $P$ in either binomial that contains it is identical, and is a power of $p$ (the common root multiplicity divided by the inseparability multiplicity of $P$). Gauss's lemma applies since $P$ depends on $X_j$. Both binomials cannot contain it with differing multiplicities. The nonzero valuation of $A/B$ is consequently $\pm1$ in characteristic zero or a signed power of $p$ in positive characteristic. It is coprime to $m_i$. The single segment of the valuation Newton polygon of $X_i^{m_i}+A/B$ then forces every nonconstant factor degree to be divisible by $m_i$. If instead $A/B$ is constant, $G/H$ is a binomial only in $X_i$.

**The pieces have disjoint variables.** If $H$ depends on another variable $X_j$, freeze all variables other than $X_i,X_j$ as coefficients in a fraction field. Then $A$ and $B$ are binomials in $X_j$ with the same exponent, sharing a nonconstant divisor. They are proportional over that field. Hence the ratio $A/B$ is independent of $X_j$. Once the numerator and denominator have been reduced by their polynomial gcd, neither uses $X_j$. Thus $H$ and $G/H$ share no variable. Both are themselves corner polynomials on their respective blocks, because with disjoint variables their support product is Cartesian and is exactly the corner set of $G$.

Repeat on $H$, removing common Frobenius powers anew if needed. This proves that the irreducible multivariable factors of any corner polynomial occupy disjoint variable blocks; each repeated one occurs only through its block's Frobenius power. On one-variable blocks the corner polynomial is simply a binomial.

## Recovering the criterion over the original field

A multiple at the vertex count of a box must itself be corner-only, by the [box normal-fan argument](slack_seminar_parallelotope_interior_first_distance_gap_20261210.md). Any divisor of that multiple splits into the stated disjoint blocks by the preceding result. A normalized block belongs to the original field since it equals the stencil after setting every variable outside that block to zero.

For the converse, on a single-variable block a sufficiently large power makes all nonzero root ratios equal to one while supplying the necessary multiplicities in characteristic $p$; the binomial coefficient is in the base field because the remainder of $X^N$ modulo the normalized factor is in that field and is constant over the closure. On a multivariable characteristic-$p$ block, suppose the normalized stencil is $Q^N$, where $Q$ is a primitive corner polynomial over the closure. Write $N=p^j u$ with $p\nmid u$, and set $R=Q^{p^j}$. The coefficient of each corner of $R$ can be recovered from $R^u$: the term using that corner once contributes $u$ times its coefficient, while every other contribution uses corners on proper subsets of its active axes. Induct on the number of axes of the corner. Therefore $R$ lies in the original field, and a sufficiently high Frobenius power of $R$ is a corner-only multiple of the block. In characteristic zero the multivariable block itself supplies the multiple. Multiplying the block multiples gives a full corner polynomial in all variables.

This extends the rectangle distinction between independent one-dimensional root clocks and a genuine multivariable corner without assuming that the base field is perfect. In particular a coupled box factor cannot hide synthesis of its corner-only word by changes to unrelated coordinate blocks.
