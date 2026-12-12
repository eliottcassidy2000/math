# Nilpotent graph adjacencies halve to ordinary matrices over F4

A labeled graph on n vertices has nilpotent adjacency over F2 with exact probability **2^(-floor(n/2))**. More precisely, given nilpotence, its entire power-cutoff law is that of a half-sized uniform nilpotent matrix over F4 with a marked vector. This provides a second regime for [the fixed-power Gaussian law](euler_random_graph_arbitrary_nilpotent_power_20261212.md): a typical nilpotent graph has index close to its full order, not to a fixed cutoff.

## Exact finite dictionary

Put m=floor(n/2). The symplectic alternating operator S in the graph reduction is nilpotent iff A is nilpotent; for L=n the mark restriction is automatic because every Jordan chain of S is paired and has length at most m. Its paired shape therefore has the same distribution in both order parities. In odd order the additional free vector d is uniform and independent of S; in even order the prescribed nonzero vector c reads the same height distribution as an independent uniform nonzero vector, by symplectic conjugacy.

Halve each even multiplicity of the Jordan shape of S. The resulting partition lambda of m has columns s_i. The number of S of that shape is **exactly** the size of the ordinary GL_m(F4) conjugacy class of a nilpotent matrix B of shape lambda. Indeed both counts are

    4^(m²-sum_i s_i²) P_m / product_i P_(s_i-s_(i+1)),
    P_j=product_(i=1..j)(1-4^(-i)).

On the ordinary side this is the usual module centralizer: there are sum s_i² field coordinates in the endomorphism algebra, and each equal-length leading block has to be invertible. On the symplectic side this is the paired-chain formula. The equality is shape-by-shape, not a claim of identification of operators or of two bases.

Also, 2^dim ker S^j=4^dim ker B^j, so every marked height has the same distribution. Let H=min{j>=0:B^j v=0}, and let ell be the nilpotence index of B (take index one in dimension zero). Conditional on graph nilpotence:

* At even order choose B uniformly nilpotent and v uniformly nonzero over F4. The graph index has distribution max(ell,2H-1).
* At odd order choose B uniformly nilpotent and v uniformly unrestricted. The graph index has distribution max(ell,2H+1), including v=0 because ell>=1.

The exact unconditioned graph count at cutoff L equals the number of pairs (B,v) with B^L=0 and B^ceil(L/2)v=0, counted with v nonzero and divided by 4^m-1 at even order. At odd order count all pairs with B^L=0 and B^(ceil(L/2)-1)v=0 without division. This is the marked finite dictionary equally for small and large cutoffs.

By [Fine and Herstein's nilpotent-matrix count](https://scispace.com/pdf/the-probability-that-a-matrix-be-nilpotent-55cdbyli66.pdf), there are 4^(m²-m) possible B. The graph totals are that many at even order, and 4^m times as many at odd order. Division by the respective graph sample sizes gives 2^-m exactly.

## Near-maximal index: one explicit limiting distribution

Put t=1/4 and P_infty=product_(i>=1)(1-t^i). Let J=m-ell be the deficiency of the longest chain of the half-shape. For fixed j and m>2j, remove the unique largest part m-j from the partition. The remaining partition nu has size j and
    sum s_i² = m+j+sum nu'_i².
The largest part contributes a factor P_1 in the denominator, distinct from all factors for nu. Summing the residual over nu by the Fine–Herstein formula at size j gives
    Pr(J=j) -> P_infty*t^(2j)/(P_1 P_j).
This limiting distribution has total one: the identity sum z^j/P_j=1/product_(i>=0)(1-z t^i) follows directly by multiplying by 1-z and comparing the series at z and tz. Use z=t².

For fixed j and fixed g>=0, the event that a uniform vector's height is at most ell-g has conditional probability tending to t^g: at that depth only the single long chain loses coordinates. This holds uniformly over all residual partitions of fixed j and with or without deleting the zero vector. Thus ell-H tends to an independent geometric variable G with tail t^g. Tightness of J and G follows from their limiting probability masses summing to one.

The marked term then determines the graph index with probability tending to one. At even order n the deficit from n is 2(J+G)+1; at odd order it is 2(J+G). Multiplying the two generating series gives a particularly simple law:
    Pr(J+G=a) -> P_infty*t^a/P_a,   a>=0.
In particular a limiting fraction P_infty=0.688537537... of nilpotent graphs have the largest possible asymptotic index: n-1 in even order and n in odd order. For even order n>=2 an index of n is impossible because every even-length maximal Jordan chain of a loopless symmetric adjacency must occur with even multiplicity, or directly from the marked formula max(ell,2H-1)<=2m-1.

## The top atom is exact before taking a limit

For m>=1 the probability that ell=m for a uniform nilpotent B is P_m/P_1: there is just one Jordan block. In that block an unrestricted uniform mark has height m with probability P_1, while a uniform nonzero mark has height m with probability P_1/(1-4^(-m)). Therefore, conditional on graph nilpotence, the maximum index n in odd order occurs with probability exactly P_m, and the maximum index n-1 in positive even order occurs with probability exactly P_(m-1). These identities also hold in the boundary sizes n=1 and n=2.
