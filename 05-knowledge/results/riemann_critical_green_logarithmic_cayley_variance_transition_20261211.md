# Critical Green energy has a logarithmic Cayley scale for L2 concentration

Euler's critical-chaos argument gives zero in probability at fixed Cayley scale, while the mean remains 6/pi^2. The scale cannot be treated as incidental. In the conductor's alias-free range, the normalized second moment has a transition at scale **log Y**.

Let q tend to infinity through primes, Y tend to infinity with Y<=q^(1/2-eps), and take N=floor(q^(1/2-eps/2)). Define Z_N as the critical Green energy through innovation Y, with the integer packets truncated at N, divided by log Y. Then for a>=1,

    Var Z_N <= C (log Y)/a.

Uniformly for 1<=a<=Y^(1/10) the reverse bound holds up to a positive absolute constant. The variance is over all characters. For any a tending to infinity, the full and truncated energies are uniformly indistinguishable even in second moment over characters (with eps fixed), and the same bounds transfer up to negligible error. In particular the full normalized statistic converges in L2 to 6/pi^2 if a/log Y tends to infinity. At a comparable to log Y its variance is of constant order, which does not determine its weak limit.

## Ratio upper bound

Sum the innovation squares first to get the two-integer weight min(n,m,Y)^(2a)/(nm)^a. For d<e coprime the coefficient at d/e in Z_N is

    mu(d)mu(e) (d/e)^a / (sqrt(de) log Y)
      · sum_(k<=N/e, gcd(k,de)=1) mu(k)^2 min(1,Y/(kd))^(2a)/k.

Different reduced ratios through N are orthogonal over the characters, since N^2<q. For d<=Y the harmonic factor is O(1+log(Y/d)); the tail after Y/d is O(1) uniformly in a>=1. For d>Y the factor is O((Y/d)^(2a)). The sum over e>d of (d/e)^(2a)/(de) is at most 1/(2ad) by comparison with the decreasing integral. Summing in d gives the upper bound, including the transposed ratios.

## A positive thin-strip witness for the lower bound

Choose dyadic blocks [D,2D) with Y^(1/4)<=D<=Y^(1/2)/2. Inside each block partition into intervals of length L=floor(D/(8a)) and pair successive disjoint intervals. Use d in the first interval of each pair, e in the second. There are Theta(a) such rectangles, with total number of candidate pairs Theta(D^2/a). Throughout them (d/e)^(2a) is bounded below by a positive constant and de is comparable to D^2.

For the k factor keep dyadic blocks [K,2K) with Y^(1/8)<=K<=Y^(1/4)/2. Every such k satisfies ke<Y<=N. In each triple box of side lengths L,L,K a fixed positive fraction of lattice points have d,e,k independently squarefree and pairwise coprime. For an explicit proof, first impose each variable =1 mod M, with M the product of primes p<=B for a sufficiently large fixed B. This leaves (1+o(1)) L^2 K/M^3 points. A square divisor p^2 of a coordinate with endpoint O(X) removes relative O(sum_(p>B) p^-2 + M sqrt(X)/length) by counting the residue mod Mp^2. A common prime of two coordinates with endpoints O(X_1),O(X_2) removes, after expanding the two counts length/(Mp)+O(1), relative

    O(sum_(p>B) p^-2
        + M log(2Y)(1/length_1+1/length_2)
        + M^2 min(X_1,X_2)/(length_1 length_2)).

For L~D/a with a<=Y^(1/10) and K in the stated range all error terms except the prime tail are o(1), uniformly. Take B large enough for the union bound, proving the claimed fraction.

After weighting by 1/k, each K-block now contributes at least a constant times the number of candidate (d,e) pairs to the sum of their harmonic factors. There are Theta(log Y) such K-blocks. Define the harmonic factor to be zero for disallowed (d,e), then Cauchy–Schwarz over the candidate pairs gives sum of its squares at least a constant times (D^2/a)(log Y)^2. The squared ratio coefficients from this D-block therefore cost at least c/a, and summing the Theta(log Y) admissible D-blocks proves the lower bound.

## Transfer, and which threshold this establishes

For truncation at N, the discarded packet over n>N has squared norm through Y at most

    Y^(2a) (sum_(n>N) n^(-a-1/2))^2 = O(N (Y/N)^(2a))

deterministically for a>=1. The full and truncated energies are O(Y) deterministically, e.g. sum the absolute kernel: the h=m-n>=1 sum is bounded by the decreasing integral for (1+h/n)^(-a-1/2), giving O(Y/a) off diagonal. Thus for a->infinity the difference of the normalized energies tends to zero faster than any fixed inverse power of q, uniformly over characters, since Y/N<=q^(-eps/2+o(1)). Removing the principal character changes each first and second moment by o(1), since Y^2/q tends to zero; at constant-order variance the same transfer applies. The truncated mean is its diagonal, which equals 6/pi^2+o(1) after normalization by the squarefree harmonic-sum estimate. Consequently logarithmic scale is the L2 threshold in the growing-scale regime, not an assertion about probability concentration below that scale and not a fixed-scale GRH criterion.

This complements the [uniform-scale first moment](https://github.com/eliottcassidy2000/math/commit/a29124dfc18437b0eb5ea893fc4d37ca156b6198) and the [fixed-scale variance shell slope](https://github.com/eliottcassidy2000/math/commit/95b0a71816d5aa889bc0657a573d462648797083); the key second-moment contribution lives in the thin strip e-d=O(d/a).

Replay: 1,030,153 admissible (d,e,k) terms in truncated ratio variance tables, for Y=128,256,512,1024, N=2Y and a=1,2,4,8,16. These are finite coefficient-table checks, not an empirical conductor law.
