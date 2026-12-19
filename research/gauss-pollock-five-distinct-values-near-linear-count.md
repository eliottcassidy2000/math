# Nearly linearly many five-term Pollock values in the split-center chart

The recent [target residue result](erdos-pollock-three-transfer-target-residue-coverage.md) puts the split-center chart in every class of a prescribed wheel, but does not count how many actual values the chart produces. Here is an independent quantitative statement in the other direction.

For each of the tetrahedral and octahedral families, there are ≫ X/(log X)^3 distinct positive integers below X that are sums of five distinct nonzero terms. The count holds using only split-center packets and one singleton. It does not give positive lower density or full coverage.

Use dyadic a≥16. Choose even x in [a/4,a/2), and even y in [a/2,a). For each distinct Q=x²+3y² retain one point and the quartet of shifted indices (a+x,a−x,3a+y,3a−y). All four indices are ≥2 and distinct, since the two pairs occupy disjoint ranges. The quartet sums for T(n)=(n³−n)/6 and O(n)=(2n³+n)/3 are respectively (56a³−8a)/6+aQ and (112a³+8a)/3+4aQ. Both therefore have constant residue mod 2a as Q varies (Q is a multiple of four), and are injective in Q.

There are ≫ a² different lattice points in the chosen box. For Q/4=n the total number of Eisenstein lattice points of norm n is at most 6τ(n), from unique factorization. Thus for n≤a² the sum of squared multiplicities is O(a² log³ a): indeed τ(n)²≤τ₄(n) from (e+1)²≤binom(e+3,3) at each prime, and summing τ₄(n) by three harmonic sums gives O(a² log³ a). Cauchy–Schwarz yields ≫ a²/log³ a distinct Q. No equidistribution assumption is needed.

Now use singleton s=8a+4j+2 for 0≤j<a, always above every quartet index. For distinct even s,t, the factors s²+st+t²−1 and 2(s²+st+t²)+1 are both odd. Thus v₂(T(s)−T(t))=v₂(s−t)−1 and v₂(O(s)−O(t))=v₂(s−t). Since a is dyadic, j−k has valuation at most log₂a−1, so the T-singletons give a distinct residue mod 2a for every j. The O-singletons give distinct residues mod 4a, where their quartet likewise has constant residue. Reduction determines j, then exact height determines Q. Thus ≫ a³/log³ a values are attained below 6000a³ for each family; choosing the largest dyadic a with 6000a³≤X proves the result.

This reuses the singleton residue register from the [seven-term dyadic FCC chart](gauss-pollock-fcc-dyadic-density.md), but does not require a five-term sphere representation theorem. A sharper second-moment estimate for the planar norm multiplicities could improve the logarithmic factor, not remove the need for global coverage.
