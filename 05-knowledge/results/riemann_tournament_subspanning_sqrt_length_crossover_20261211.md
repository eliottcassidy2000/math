# Tournament dictionary: the path–cycle residual changes law at square-root length

**PROVED** (exact forest weights, joint crossover, and critical-scale
Walsh hierarchy). Let P_l and C_l count directed paths and cycles on
l vertices in an n-vertex tournament (cycles are counted modulo rotation).
Set f=P_l/EP_l−1, g=C_l/EC_l−1, with expectations in the labelled uniform
model. Let l→∞, l≤n, and λ=lim l/sqrt(n) in [0,∞]. Then, jointly,

    f / sqrt[2(l−2)²/(n)_3] → Z,
    n^(5/2) [g−l/(l−2) f] / [2 sqrt(1+l²/n)]
       → [sqrt(2) G + λ (Z²−1)] / sqrt(1+λ²),

where (Z,G) are independent standard Gaussians. At λ=∞ the expression
means Z²−1. At λ=0 the residual is an independent Gaussian of variance
2. The crossover is not visible in the macroscopic normalization of the
Walsh layers. For all l→∞ the same calculation gives

    1−Corr(P_l,C_l) ∼ 2/(n² l²) + 2/n³.

Both the joint law and the correlation apply on uniform A000568 classes
and on uniform converse-merged classes as well. This is not a claim about
atom bounds for shorter directed paths or cycles.

## 1. The exact finite-length forest ledger

Use (x)_k=x(x−1)…(x−k+1). A contributing Walsh support on 2m edges is
an even path forest; isolates outside its support are not counted as
components here. If its b nontrivial components have 2j edges with
multiplicities k_j, then b=Σk_j, m=Σj k_j, and v=2m+b is the number
of vertices used. Contract the b paths, choose the remaining l−v
vertices, and order the resulting blocks. This gives the coefficient
in P_l/EP_l, up to its coherent orientation sign, as

    2^b (l−2m)_b / (n)_v.

It is zero when v>l. Equivalently average the spanning-path count
over induced l-vertex subsets: the inclusion factor is (l)_v/(n)_v
and the spanning coefficient in a fixed subset is 2^b/(l)_(2m).
Reversing a path of odd edge count causes cancellation as in the
[spanning-path proof](riemann_tournament_hamilton_atom_stein_quotient_20261211.md).
The number of supports of this type is (n)_v/(2^b ∏ k_j!), obtained
by choosing the ordered vertices and dividing by path reversals and
permutations of equal-sized components. Summing over component sizes
gives the exact degree-2m energy

    A_m(n,l) = Σ_(1≤b≤m) 2^b binom(m−1,b−1) (l−2m)_b²
                           / [b! (n)_(2m+b)],

with unrealizable terms omitted. In particular the three weights
governing the crossover are:

| support | degree | energy |
|---|---:|---:|
| wedge P3 | 2 | 2(l−2)²/(n)_3 |
| connected path P5 | 4 | 2(l−4)²/(n)_5 |
| two disjoint wedges | 4 | 2[(l−4)(l−5)]²/(n)_6 |

Verify by Walsh transform on the labelled orientation cube for every
3≤l≤n≤6, taking nonexistent rows as zero. The split within degree
four is what distinguishes these regimes; a bound based on degree
alone can miss the new coordinate.

## 2. Uniform reduction to degree four

The [cycle-opening identity](riemann_tournament_path_cycle_metagraph_transfer_20261211.md)
holds verbatim on length l, not only length n. Thus g_k=r_k f_k
for k<l, where r_k=l/(l−k). The degree-l blocked cycle term is zero
for odd l and has variance 2l/(n)_l otherwise: use the signed sum
over (n)_l/(2l) undirected l-cycles with coefficient magnitude
2l/(n)_l. Its variance is smaller than any fixed inverse power of n
when l grows.

To bound all remaining forest levels uniformly, put z=2e l²/n.
For v≤n one has (n)_v≥(n/e)^v (average the logarithms of the falling
factors and use the integral lower bound for log(n!)). Summing the
binomial bound gives

    A_m ≤ (e/n)^(2m) z (1+z)^(m−1).

The ratio e²(1+z)/n² is O(1/n), uniformly in l. In particular
Σ_(m≥3) m² A_m=O(A_2/n), since A_2 is comparable to
z(1+z)/n⁴ for l→∞. For 2m≤l/2 the multiplier r_(2m)−r_2 is O(m/l).
For 2m>l/2 use the crude bound 2l: the geometric tail, starting at
m>l/4 and with ratio O(1/n), beats any fixed power of n for l→∞.
Together with the blocked-cycle estimate this proves in L2

    g−r_2 f = [2l/((l−4)(l−2))] f_4 + o(sqrt(A_2)/l),
    f = f_2 + o(sqrt(A_1)).

Thus the residual scale is sqrt(A_2)/l, which is n^(-5/2) times
sqrt(1+l²/n), up to constant factors.

## 3. Connected Gaussian versus disconnected Hermite

Normalize the signed orbit sum over P_(2j+1) by the square root of
its number of labelled copies, choosing the sign of each monomial
from a coherent path orientation. These variables have variance 1.
For any fixed finite list they converge jointly to independent
Z_j~N(0,1). This is the connected-shape moment mechanism of the
[forest Gaussian note](hadamard_tournament_log_score_joint_connected_gaussian_20261211.md):
a nonzero product moment requires repeated edges, so each used
vertex belongs to at least two component copies. The leading
vertex count requires exactly two copies at every vertex. Repeated
edges force the partner copy to agree along every edge; connectivity
makes the partner the same labelled path. Consequently only same-shape
Gaussian pairings survive.

For a forest with multiplicities k_j its unit-variance signed orbit
sum tends jointly to ∏He_(k_j)(Z_j)/sqrt(∏k_j!), with probabilists'
Hermite polynomials. Here there is no need to assume moment
determinacy of a high-degree polynomial limit: compare the orbit
sum directly in L2 to the displayed Hermite polynomial in the
*finite-n* connected orbit variables. Expand the squared difference.
The same pairing count evaluates the two squares and the mixed
term. A pairing inside one forest factor is disallowed by vertex
disjointness, exactly the exclusion encoded by the Hermite/Wick
polynomial. The three leading terms cancel. Only the connected
Gaussian vector itself needs moment determinacy.

For the first residual, the energy table gives equal-scale
contributions sqrt(2)G and λ(Z²−1) after multiplying by n^(5/2)/2.
This proves the joint assertion. For correlation the orthogonal
projection of g−r_2 f onto f removes only O(A_2/A_1) of its variance
in relative terms: by the same multiplier tail estimates,
Cov(f,g−r_2f)=O(A_2/l), while Var(g−r_2 f)∼4A_2/l².
Now A_2/A_1=O(1/n), and Var(f)∼A_1; expanding the correlation
of a positive multiple of f plus the orthogonal residual gives
(4A_2/l²)/(2A_1)∼2/(n²l²)+2/n³.

## 4. The entire critical hierarchy, and the two edges of it

At 0<λ<∞, the limiting Walsh layers n^m f_(2m) for every fixed
finite menu of m are the coefficients of the formal series

    ∏_(j≥1) exp[ sqrt(2) λ Z_j t^j − λ² t^(2j) ].

In fact the coefficient from a given forest uses b components,
has scale (sqrt(2)λ)^b, and supplies the product
∏He_(k_j)(Z_j)/k_j!. If l/sqrt(n)→0, replacing n^m by
n^(m+1/2)/l keeps only the connected P_(2m+1) component and the
limit is sqrt(2) Z_m. If l/sqrt(n)→∞, the scale n^(3m/2)/l^m
keeps only the m disjoint wedges, giving
2^(m/2) He_m(Z_1)/m!. This recovers the macroscopic one-Gaussian
hierarchy as one end of a larger family. Through the cycle-opening
filter, the same hierarchy applies to the first unremoved
path–cycle layer, with multiplier l(r_(2m)−r_2)→2m−2 for m≥2.

For either unlabelled quotient, weak limits follow from the
[orbit-tilt estimate](riemann_tournament_path_cycle_metagraph_transfer_20261211.md).
Its squared-stabilizer control transfers the covariance too:
degree-wise hypercontractivity and the same geometric ledger bound
give polynomial L4 norms for f and g, including their negligible
blocked layer. The changes of their first two moments and mixed
moment are exponentially small, whereas every scale above is
only polynomial.

**Transfer boundary.** A fixed short length does not satisfy the
hypotheses, and may have no path support of four edges. The
length-dependent vertex budget, not a change of metagraph, is
what produces the transition.
