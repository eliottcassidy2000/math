# How many gluing directions can all k-site punctures hide?

Extend [Euler’s all-one-deletion theorem](https://github.com/eliottcassidy2000/math/blob/f701d4dec37bb266ae91f44b38ab2e7ac75c93b3/research/absolute-shtuka-all-punctures-one-hidden-integral-mark.md) to all k-site restrictions, with an exact prime-rank layer. Let R be a DVR, π its uniformizer, K its fraction field, and A a set of n distinct integral addresses. Fix 1≤k≤n. Let M_k be the quotient of reports that admit integral interpolation on **every** k-site subset by reports admitting one global integral polynomial. Write m_c for the number of addresses whose residue is c. Then:

    dim_(R/π) M_k[π] = Σ_c max(0,m_c−k).

In particular local-to-global interpolation holds for every such report iff no residue class contains more than k sites. This is a sharp criterion on the actual residue board, not a sufficient bound on total variation or a statement about cross-prime descent.

## Exact first layer, with no genericity assumption

Identify each report with its unique rational interpolant F of degree <n. Since each site lies in a k-site restriction, its value lies in R. The inverse Vandermonde maps the integral value lattice into a bounded fractional lattice, so M_k is finite-length torsion over R. Its elements killed by π are represented by F=g/π with g∈R[X] of degree <n, modulo integral polynomials. A subset B of size k is admissible iff the remainder of g by the monic P_B lies in πR[X], i.e. iff the reduction of g is divisible by the reduction of P_B. The lcm of those reductions over all B is

    Q_k(X)= ∏_c (X−c)^min(k,m_c).

Indeed no B supplies a larger exponent at c, and an appropriate choice of B supplies min(k,m_c) there. Thus the full missing layer is exactly the space Q_k·(R/π)[X] in degrees <n. Counting dimensions proves the formula. Since a nonzero finite-length DVR module has nonzero π-torsion, this also proves the iff criterion. If a direction survives, lift any nonzero allowed polynomial g mod π to obtain an explicit compatible report F=g/π whose least multiplier has valuation one.

## Different clusters do not share obstruction directions

The root polynomials of distinct residue clusters have unit resultants, so CRT splits the integral full polynomial chart into its cluster charts, and the rational chart the same way. Every k-site test factors over the same clusters, and integral compatibility of its factors is sufficient because their resultants are still units. Inside a cluster of size m_c it is enough and necessary to test every min(k,m_c)-site subset: each such subset extends to a global k-site test, and all smaller subsets inherit integrality by monic division. Therefore even the full obstruction module decomposes as the direct sum of the cluster-local obstruction modules. The formula above counts their exact numbers of nonzero invariant factors; it does not assert the higher Smith exponents are determined by m_c alone.

For k=n−1 this recovers the sharp zero-versus-one distinction of the all-one-deletion theorem but not its finer cyclic order. For k=1 it recovers the n−number-of-residue-clusters first-layer rank of the integral evaluation lattice. For example with clusters of sizes four and three, k=2 yields rank three, split as two and one rather than one fused mixed datum.
