# Three marked points: integral jet thickness and its archimedean calibration

13 December 2026. A local calculation for the absolute-shtuka research program. It is independent of the asserted results in OpenAI's [December 12 release](https://github.com/openai/math/pull/8) and does not presume a relationship between that release and Alpöge's announcement. The relevant primary bridge is the Vojta preprint's one-target obstruction: fixed integer probes, simulation at other primes, and a common polynomial certificate at varying primes with weighted Witt jets. Our calculation isolates exactly what the simpler ordinary Hasse jets carry in the marked-line test.

## Mark a single lattice and use it at all places

Let a,b>0 be coprime, c=a+b, m>=1. Evaluate an integer polynomial of degree <3m at 0,a,c together with its Hasse derivatives of orders 0,...,m-1 at each site, taking coefficients of F(x+u), without factorial denominators. Write J for this map on the monomial basis. The confluent evaluation determinant is

    det J = (abc)^(m^2)

in absolute value. One proof uses the monic triangular Newton basis, listing the m jets at each site consecutively. The block for the second site has diagonal a^m and the third has diagonal c^m b^m. At infinity use the same coordinate frame, scaled by c: the points become 0,a/c,1. The determinant there is exactly (ab/c^2)^(m^2). In matrix terms the change multiplies a column j by c^(-j) and a row of order i by c^i; the net determinant factor is c^(-3m^2). Thus

    -m^(-2) log|det J_(0,a/c,1)| = 3 log c - log(abc) = log(c^2/(ab)).

This correction is positive for every a,b, and unbounded near the cusp. It is not interchangeable with a uniform additive error.

## Full elementary divisors, not just the determinant

At a prime p dividing abc exactly one pair of sites collides. If d is their difference and t=v_p(d), the singleton block splits off by the Chinese remainder theorem over Z_p[X], since its distances from the two other sites are units. Translate the colliding pair to 0,d. After using the zeroth to (m-1)st jets at 0 to clear the first m columns, the only nonunit block is the m-by-m matrix

    C_ij = binom(m+j,i) d^(m+j-i),   0<=i,j<m.

Let D_k be the valuation of the ideal of its k-minors, with D_0=0. Any k-minor has a common factor d^(k*m+sum(columns)-sum(rows)), whose exponent is at least k^2. The corner using the first k columns and last k rows has exponent exactly k^2 and integer coefficient

    B_(m,k) = product_(j=0)^(k-1) (m+j)! j! / ((k+j)! (m-k+j)!).

For the formula put r=m-k, factor (m+j)!/(k+j)! from column j and 1/(r+i)! from row i. What remains is the evaluation of monic falling factorials of degrees i=0,...,k-1 at k+j, hence has determinant product_j j!. Consequently, for every p,

    k^2 t <= D_k <= k^2 t + v_p(B_(m,k)).

At p>2m-1 the corner is a unit times d^(k^2), so D_k=k^2 t exactly. The complete list of nonunit invariant-factor valuations is then t,3t,...,(2m-1)t, and the other 2m factors are units. The determinant valuation m^2 t is exact at every p. Using the digit-sum form of Legendre's formula, the linear factorial terms cancel in each summand and the upper error is at most 2k(1+log_p(2m)); in particular the bound is uniform in t. For m=2, p=2 the nonunit valuations are t+1,3t-1 instead of t,3t. Even the first two jet layers already see the difference between tame and wild gluing. A BigInt replay of the minors tested 270 cases (orders m=1 through 5, six primes, three thicknesses, and all k for each matrix).

## What this comparison buys

At p, rank defect counts m but ignores t; the first Fitting layer in the tame chart reads t, and the top Fitting layer reads m^2 t. The reduced support is a different quantity, counting that prime once. At infinity the very same marked source lattice yields a specific determinant correction. Neither taking a determinant nor lowering its valuation to a zero/nonzero flag compares these two readings. This is the quantitative gap the claimed [one-target Witt-jet obstruction](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex) is designed to bridge via different local matrix alternatives, helper congruences, and a single certificate testing all helpers. It gives a concrete place to compare the published mechanism with the Tate thickness test, without identifying that mechanism with an absolute shtuka or relying on its conclusions.

A sharper next comparison is to transport the corner-minor bound into a fixed Witt length: find exactly which lower-slot collisions still give a unit corner after integral gluing, and separate that test from the global existence of the simultaneous certificate.
