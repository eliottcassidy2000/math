# A Gaussian fixed link reads the next two Fermat primes

The [Gaussian diamond](https://github.com/eliottcassidy2000/math/commit/32264ae425f5ab13bee9c0be1d4f2779a92eb373) gives one conjugate pair connecting a hypothetical isolated Fermat satellite to the old core. The whole imaginary dyadic layer gives exactly one, three or five such pairs, and no extra edges between their fixed midpoints.

Let \(R\) invert 2 and every Fermat prime in \(\mathbb Z\), \(A=R[i]\). A vertex is a unit whose complement in 1 is a unit, and edges are unit differences. Let \(F_k\) be prime, \(k\ge6\), and \(n=2^k\). Use endpoints \(p=-1\) and \(x=-2^n\).

| Condition on later Fermat numbers | Exponents \(m\) of all common neighbours \(\pm i2^m\) | Number of conjugate pairs |
|---|---|---:|
| \(F_{k+1}\) composite | \(n/2\) | 1 |
| \(F_{k+1}\) prime, \(F_{k+2}\) composite | \(n/2,0,n\) | 3 |
| Both \(F_{k+1}\) and \(F_{k+2}\) prime | \(n/2,0,n,-n,2n\) | 5 |

The geometric conjugation-fixed set of the clique complex induced by these vertices and the two endpoints is exactly \(K_{2,c}\), where \(c=1,3,5\) in the three cases. It is contractible, a wedge of two circles, or a wedge of four circles, respectively. The fixed-*vertex* graph in each case is still just the two disconnected endpoints.

## Norm proof

An element is a unit of \(A\) exactly when its Gaussian norm is a unit of \(R\). Put \(D=\{0\}\cup\{\pm2^{j-1}:j\ge1,\ F_j\text{ prime}\}\). Thanks to the [rational plus-exponent list](https://github.com/eliottcassidy2000/math/commit/774ee7aa800d4a49c7d268528d54b1767954430d), the norm \(1+2^{2m}\) gives the admissibility condition \(m\in D\). The exceptional plus exponent 3 cannot arise from \(2|m|\).

The complete real-to-imaginary dyadic incidence for an admissible real \(\pm2^\ell\) and imaginary \(\pm i2^m\) is now \(m\in D,\ell-m\in D\): remove the smaller power of 2 from their squared norm \(2^{2\ell}+2^{2m}\). Signs do not change the incidence. For \(p=-1\) every imaginary dyadic vertex qualifies, and the common link with \(x\) reads representations of \(n\) as \(m+(n-m)\) in \(D+D\). A power of two can be a sum of two positive powers of two only if both are equal halves. With a zero summand the other is \(n\). With opposite signs, the difference \(2^a-2^b\) can be a power of two only for \(a=b+1\), by its odd factor \(2^{a-b}-1\). This yields \(-n,2n\) as the only additional possibility. The table follows. The reciprocal satellite negates the exponent list.

## Fixed-space proof

Each \(\pm i2^m\) pair is adjacent internally because \(2i2^m\) is a unit, so it gives a fixed midpoint. The two endpoints connect to that midpoint via the two fixed segments in the triangles. The rational endpoint edge is absent because \(2^n-1\) contains the noninverted composite Fermat number \(F_5\).

Two different midpoint vertices could lie in a fixed simplex only if their two Gaussian pairs formed a clique. In particular both \(2^{|m-r|}-1\) and \(2^{|m-r|}+1\) would have to be units. But the gap between any two entries in the list is at least \(n/2\ge32\). At gap 32 the plus factor is the composite \(F_5\); at larger gaps the minus factor is never a unit by the same rational exponent calculation. Thus there are no midpoint edges or higher fixed simplices. Unions of conjugation orbits that are cliques account for every fixed simplex, so \(K_{2,c}\) is exact.

These conclusions classify the selected dyadic link, not all of \(A\)'s \(S\)-unit states. They do not assert that another Fermat prime exists.
