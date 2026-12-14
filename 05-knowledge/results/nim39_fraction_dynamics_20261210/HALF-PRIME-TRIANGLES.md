# A prime-gap mismatch is a change of Pythagorean coordinates

**PROVED.** The two half-integer rails of an odd pair give all primitive right triangles, with a single parity bit indicating which Euclidean parameter is even. For a fixed shift through the odd primes, the bit changes exactly at the half-gap mismatches. On the six marked states at 27, the same bit recovers exactly the bipartition missing from the Sierpiński input modulo 19.

## The halves, the odd leg and the even leg

Use the [four-zero grid](../../../research/gilbreath_zero_seed_triangular_grid_sharp_unit_wall_20261213.md) and the [half-prime knots](../rh_dilation_half_prime_pythagorean_20261208/README.md). Here the intended extension of the naturals is $\tfrac12\mathbb N_0$, an additive monoid with an integral and a strict half-integral rail. Multiplication can leave it. The useful operation is to pair two strict halves, add and subtract, and then square in the Gaussian integers.

For distinct positive odd numbers $a,b$, divide out their odd gcd and sort the result as $A<B$. Set
$$
 u=B/2+A/2,\qquad v=B/2-A/2,\qquad z=v\bmod2.
$$
These are coprime positive integers $u>v$ of opposite parity. The square of $u+iv$ gives
$$
 O=u^2-v^2=AB,\qquad E=2uv=(B^2-A^2)/2,\qquad
 H=u^2+v^2=(B^2+A^2)/2.
$$
Thus $O^2+E^2=H^2$. The odd leg and hypotenuse become strict halves after halving the triangle, while $E/2$ is still even. Conversely $H-E=A^2,\ H+E=B^2$ recover the normalized pair for every primitive right triangle with legs marked odd and even. This follows from Euclid's coprime opposite-parity parameters, as in [THM-3333, Gaussian square](../../../01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md). Sorting and removing the gcd forget order and common scale.

Write $i=(B+1)/2,\ j=(A+1)/2$. The two diagonals in the question read $u$ and $v/2$ exactly. Their cell value is
$$
 T_{i-1}-T_{j-1}=(i+j-1)(i-j)/2=E/4 .
$$
The triangular seed has become a quarter of the even leg. For the two [staircase contacts](GILBREATH-SIXES.md) from $113\to127$ one gets $(u,v)=(120,7)$ and $(O,E,H)=(14351,1680,14449)$. The tile is $420=T_{63}-T_{56}$.

The chart bit satisfies
$$
 z=\tfrac{b-a}2\bmod2,\qquad (-1)^z=\chi_4(ab)=\chi_4(O).
$$
Removing an odd gcd or switching order preserves it. In the [THM-4808 Berggren tree](../../../01-canon/theorems/THM-4808-berggren-tree-is-non-backtracking-branch-character-pole-frame-every-modulus-obstruction-cusp-pairing.md) the parameter maps $U,A$ take $(u,v)$ to $(2u\mp v,u)$ and $D$ takes it to $(u+2v,v)$. The first two toggle $z$, the third preserves it. Thus two charts differ precisely when their unique tree path uses an odd total number of $U,A$ edges in either direction. This differs from the branch character counting $A$ alone. Consecutive observed triangles need not be neighbors on the tree.

## The missing coordinate of the marked tournament

Take the [six marked exponents](GILBREATH-27-CLOCKS.md) $e=3+6j$, $j\ge0$, with address read modulo 36. Pair each Sierpiński input with its actual odd Collatz exit after the initial run of valuation two and one step of valuation one,
$$
 a=M_e=1+78557\cdot2^e,\qquad b=Y_e=2+78557\cdot3^{(e+1)/2}.
$$
They are distinct since their difference is $1\bmod78557$. Now $a\equiv1\bmod4$ and $b\equiv2+(-1)^{(e+1)/2}\bmod4$. As $78557\equiv2\bmod5$, this gives
$$
 z=0\ \Longleftrightarrow\ e\equiv1\bmod4
 \ \Longleftrightarrow\ 5\mid M_e.
$$
Hence **every legal fixed-gain flip changes the chart**, including the neutral swap at 33. In the notation of the six-state note, $z=1\oplus(x+b_{\rm mark})$ with the sum reduced modulo two. The three values of $M_e\bmod19$ are $9,0,13$ at Hamiltonian counts $27,33,39$ respectively. Each occurs with both charts. So the product of this three-valued test and the Pythagorean chart recovers exactly the same six addresses as $Y_e\bmod19$.

The label convention enters through the choice of exponent for the arm. It does not give an intrinsic direction to an unlabelled tournament. For the two arms, adding 18 fixes the input residue and negates the centered exit at 19. It also switches which Euclidean parameter is even.

## Exact switch counts on the infinite prime tape

Let $p_0=3,p_1=5,\ldots$ run through the odd primes, $g_i=(p_{i+1}-p_i)/2$ and $b_i=g_i\bmod2$. Fix $P\ge1$ and make the triangle at $i$ from $(p_i,p_{i+P})$. Its bit $z_i$ obeys
$$
 z_i=\bigoplus_{j=0}^{P-1}b_{i+j},\qquad
 z_i\oplus z_{i+1}= b_i\oplus b_{i+P}.
$$
This is telescoping on the half-grid. A second reading uses the integral Lorentz pairing of two null vectors,
$$
 L_{ij}=H_iH_j-O_iO_j-E_iE_j
 =2(u_i v_j-u_j v_i)^2
 =\frac{(p_i p_{j+P}-p_j p_{i+P})^2}{2}.
$$
Distinct charts have distinct basis vectors $(u,v)\bmod2$. The determinant is then odd, and otherwise even. Consequently
$$
 L_{ij}\equiv 2(z_i\oplus z_j)\pmod8.
$$
In particular an actual gap mismatch at $i$ is equivalent to $v_2(L_{i,i+1})=1$. For a collection of triangles with chart counts $n_0,n_1$ there are exactly $n_0n_1$ such **unordered** pairs. Moreover
$$
 (\sum H_i)^2-(\sum O_i)^2-(\sum E_i)^2
 =4\sum_{i<j}(u_i v_j-u_j v_i)^2\ \ge\ 4n_0n_1.
$$
Equality requires parallel same-chart parameter vectors and determinant of absolute value one across charts. This uses no heuristic on prime gaps.

## How many of each chart must occur?

**PROVED, unconditional.** Fix $0<\delta<1$. For $1\le P\le N^{1-\delta}$ take the $N+1-P$ triangles available from $p_0,\ldots,p_N$. Uniformly as $N$ tends to infinity,
$$
 \min(n_0,n_1)\gg_\delta
 \max\{\log N,\sqrt{P/\log(2P)}\}.
$$
Thus at least a constant times $N$ times the displayed maximum of unordered pairs have valuation one. For *adjacent* pairs the [unconditional logarithm](GILBREATH-LOG-MISMATCH.md) applies. Each switch uses one triangle of each kind and each triangle participates in at most two switches. This already proves the logarithmic part.

For the other term use the [anchored sign repair](../../../research/gilbreath_prime_sign_hamming_distance_from_periodic_templates_20261214.md) on a local block, allowing either sign. Fix $h\in\{0,1\}$, and on a block of $M$ consecutive ranks copy the first $P$ prime signs $c_i=\chi_4(p_i)$ by the rule $c'_{i+P}=(-1)^h c'_i$. This is a template of period $2P$. Each link with $z_i\ne h$ costs at most $\lceil M/P\rceil$ errors, by tracing the chain from its first rank. A lower bound $E$ for template error forces at least $E/\lceil M/P\rceil$ links of the other chart. Apply this for both choices of $h$.

Write $\alpha$ for the supremum of the real parts of the nontrivial zeros of $L(s,\chi_4)$. When $\alpha=1/2$, take $X=D P\log(2P)$ with $D$ a sufficiently large fixed constant. On $[X,CX]$ the [attained-edge result](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md) allows period $2P$, gives $E\gg \sqrt X/\log X$, and $M=O(P)$ by prime counting. This proves the claim for large $P$.

When $\alpha>1/2$, choose small fixed $\epsilon,\eta>0$ such that
$$
 (1+\eta)(1-\delta)<1,\qquad
 1+(1+\eta)(\alpha-\epsilon-1)>1/2 .
$$
Take $X=P^{1+\eta}$. The [local sign estimate at width one](GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line) gives $E\ge X^{\alpha-\epsilon}$ on $[X/e,eX]$, since $2P$ is within a fixed sublinear power of $X$ for large $P$. With $M=O(X)$ the quotient is at least a constant times $P X^{\alpha-\epsilon-1}$, stronger than required. Both blocks fit by rank $N$ for large $N$ in their stated ranges. Bounded $P$ is covered by the switch bound. No rightmost zero is assumed in the combined result.

A long constant stretch of each chart could create many cross pairs with few adjacent switches. This is why the pair bound alone does not improve the logarithm for actual gaps. The [sampled-board theorem](PRIME-BOARD-SPAN.md) instead forces switches in every nonzero linear reading of whole windows.

**FINITE-EXACT.** For all 9,591 odd primes up to 100,000 and each $1\le P\le128$, the minimum of the two chart counts over the experiment was 3,966 and the minimum number of adjacent switches was 4,475. The [checker](half_prime_triangles.py) tests both forms of the pairing on the first 128 adjacent pairs per lag, and the six-state chart on 72 exponents. Run **python3 -B half_prime_triangles.py** in this directory.

