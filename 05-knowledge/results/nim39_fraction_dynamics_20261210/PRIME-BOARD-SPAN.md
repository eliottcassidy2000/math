# Which binary boards does the prime triangle force?

**PROVED, unconditional.** Look across eight columns of the actual odd-prime half-gap triangle, sampling eight rows at intervals of eight. Slide this board horizontally on any sufficiently large prime interval $[X,CX]$ of a suitable fixed ratio. Its **affine span is all 64 bits**. Thus all 39 independent ordinary line tests remain independent there. With a fixed affine decoder on the interval, the minimum number of probes from a closed knight tour with a single anchor is still **63**.

There is a second use of eight. Slide an eight-bit word of [Pythagorean charts](HALF-PRIME-TRIANGLES.md) along the primes. In every such interval some word generates an invertible circulant and hence the [nested 43- and 63-label palettes](PALETTE-8-TWO-LOSSES.md). Its board of eight rotations has only eight parameters. The ordinary scan loses one bit there, which a knight edge supplies.

These facts distinguish the rank of the **sampled** boards, the dimension of the **circulant** boards, and counts of **labels**. They also distinguish prime windows traversed at every starting rank from [dyadic phase blocks on the fixed wall](../../../research/gilbreath_dyadic_phase_affine_hull_no_transients_20261214.md).

## One period test for many reads

Write $p_i$ for the odd primes starting at 3, $c_i=(p_i-1)/2\bmod2$ for the **binary** sign, $g_i=(p_{i+1}-p_i)/2$ and $D$ for the integer absolute forward difference. Let $S$ shift to the next rank. Then
$$
 (D^t g)_i\bmod2=((1+S)^{t+1}c)_i,\qquad
 z_i=c_i+c_{i+P}\quad\text{over }\mathbb F_2.
$$

Fix $0<\delta<1$. By the [local sign theorem](GILBREATH-LOG-MISMATCH.md), there is a fixed $C_0>1$ such that all sufficiently large prime intervals $[Y,C_0Y]$ exclude periods $Q\le Y^{1-\delta/2}$ of the sign word. A period here means exact agreement at every available pair. Take $C=4C_0$ below. Use all starting ranks whose full data, including the needed prime endpoints, lie in $[X,CX]$.

**Polynomial test.** Suppose a read $F(S)c$ of total allowed width $W+1$ is constant across these starts, with $F=S^\ell G$, $G(0)=1$, $\deg F\le W$. If
$$
 (1+S)G\mid 1+S^Q,\qquad W,Q=O(X^{1-\delta}),
$$
this is impossible for large $X$. The implied constants must be uniform. Indeed trim $\ell$ ranks from the left and $W-\deg F$ from the right. On this trimmed block $Gc$ is constant at all valid starts. Taking one difference and multiplying by the quotient gives $(1+S^Q)c=0$ on *every* valid pair in the trimmed block. The inner prime block $[2X,2C_0X]$ survives the trim by the prime number theorem. Its excluded period gives the contradiction.

For any nonzero binary polynomial $V$ with $V(0)=1$ and degree $r>0$, some $1\le T\le 2^r-1$ has $V\mid 1+S^T$. Multiplication by $S$ permutes the residue ring modulo $V$ and the orbit of 1 avoids zero. Use $T=1$ if $V=1$. This argument allows repeated factors.

### Three uniform consequences

In each case the following vectors indexed by sliding $i$ affinely span $\mathbb F_2^m$. Equivalently, **every nonzero XOR of coordinates takes both values**.

1. **Copies of signs** $(c_{i+jd})_{0\le j<m}$ for arbitrary positive stride $d$ with $d\,2^m\le X^{1-\delta}$.
2. **Lag charts** $(z_{i+j})_{0\le j<m}$ with arbitrary $P\ge1$ and $P\,2^m\le X^{1-\delta}$.
3. **Integer row parities** $((D^t g)_{i+jd}\bmod2)_{0\le j<m}$ at any depth $t\ge0$ and dyadic stride $d\ge1$ with $\max(t+2,d)2^m\le X^{1-\delta}$.

To prove these statements take a nonzero functional, stripping leading zero coefficients so its polynomial $V$ has constant term one and $r\le m-1$. In case 1 take $G=V(S^d)$ and $Q=2dT$. Both $G$ and $1+S$ divide $1+S^{dT}$, so their product divides its square. In case 2 take $G=(1+S^P)V(S)$. All three factors of $(1+S)G$ divide $1+S^{PT}$, so $Q=4PT$ suffices by taking the fourth power. In case 3 let $B$ be the least power of two at least $t+2$. The factors $(1+S)^{t+2}$ and $V(S^d)$ both divide $1+S^{\max(B,d)T}$, since $B,d$ are powers of two. Take $Q=2\max(B,d)T$. In all cases the full width and the chosen period satisfy the test. The bounds also hold with any fixed multiplicative constant in the size hypotheses, by reducing $\delta$.

For fixed parameters of a read within the same bounds with $N$ replacing $X$, the first $N$ gaps contain $\gg_\delta\log N$ **disjoint intervals each supplying an affine basis**. Indeed pack fixed-ratio prime intervals between $N^{1-\delta/2}$ and $N^{1-\delta/4}$, using $\delta/4$ in the local statements. All nonzero functionals therefore have at least this many occurrences of each value and this many adjacent changes. On an individual interval the number of starts for each value can be small. No uniform distribution is assumed.

In particular these are statements about the actual [eight-copy comparison](../../../research/gilbreath_fair_eight_copy_control_and_folded_endpoint_moments_20261214.md) when the eight primes are equally spaced **in rank**, with the starting rank free to slide. They need not hold on one prescribed interval of just $d$ starts or with the starts constrained to one residue class.

## The geometry of the sampling mesh

An integer depth increase of $d$ on parity is $1+S^d$ for dyadic $d$. Thus a cell at depth $t+ad$ and column $i+bd$ has polynomial
$$
 X^b(1+X)^a\quad\text{on row }t,\qquad X=S^d .
$$
For any finite shape in nonnegative $(a,b)$, put $m=1+\max(a+b)$. Under case 3 the affine dimension of its sliding patterns is **exactly** the binary rank of these polynomials. They are linear images of a full affine span of width $m$, so the only affine relations are polynomial identities and have zero constant. There is no extra affine constraint coming from primality in this range.

* A contiguous $n\times n$ square has dimension $2n-1$. The top row gives degrees $0,\ldots,n-1$, and the right edge supplies all subsequent leading degrees through $2n-2$.
* Use column stride $d$ and row stride $nd$ for a power of two $n$. Now the polynomials $X^b(1+X^n)^a$, $0\le a,b<n$, have distinct leading degrees $na+b=0,\ldots,n^2-1$. **Every bit is independent in the affine sense.** Equivalently, the board is the Pascal transform down the columns of the reshaped length-$n^2$ row word. This transform is its own inverse in characteristic two.
* More generally, on an $r$ by $n$ board with vertical stride $kd$ and horizontal stride $d$, the dimension is $n+(r-1)\min(k,n)$ for each integer $k\ge1$, using $m=n+(r-1)k$. The leading-degree intervals are $[ak,ak+n-1]$. If $k\le n$ they leave no holes, giving all degrees through the maximum. Otherwise all leading degrees are different. For eight columns the **first vertical spacing** with full dimension is eight times the horizontal spacing.

For the $8\times8$ full board the 46 ordinary row, column and both diagonal-family parities consequently have affine dimension 39 by the [four-line calculation](../chess_four_line_rank39_knight_probes_20261204/README.md). Choose any fixed closed knight tour, one cell anchor and some edge XORs. If an affine function of those readings reconstructs the lines on the sampled boards, it agrees with the line map on their full affine span. The [63-probe optimum for arbitrary boards](KNIGHT.md) therefore applies unchanged when optimizing over tours. Conversely, any successful linear measurements on the whole board space admit a linear decoder by factoring through their image. This proves the upper bound in the same model.

The restriction to an affine decoder matters. A nonlinear lookup on a sparse observed set is not addressed. Full affine rank gives an odd-XOR representation of any board using at most 65 sampled boards from one interval. It does not say every board occurs individually.

## Where the ordinary line tests lose information

**FINITE-EXACT ranks, PROVED probe transfer.** On these eight-column boards change the row spacing from $d$ to $8d$. The last column asks for the minimum number of additional edge XORs from **any given** closed knight tour to recover the board, given all ordinary line parities and using affine decoding.

| spacing ratio $k$ | board dimension | line rank | extra knight edges |
|---:|---:|---:|---:|
| 1 | 15 | 15 | 0 |
| 2 | 22 | 22 | 0 |
| 3 | 29 | 29 | 0 |
| 4 | 36 | 32 | 4 |
| 5 | 43 | 39 | 4 |
| 6 | 50 | 39 | 11 |
| 7 | 57 | 37 | 20 |
| 8 | 64 | 39 | 25 |

XOR the polynomials $X^b(1+X)^{ak}$ along each ordinary line, then eliminate the resulting 46 coefficient vectors over $\mathbb F_2$. This is the entire finite rank calculation in **mesh_ranks**. Tour edges determine a board up to complement by connectivity. The one-cell corner diagonal fixes the complement. Thus the line rows can always be extended to a basis using tour edges, and the dimension deficit is necessary by affine span. In the reverse direction, for $k=1,2,3$ the exact cost to obtain the lines *from* an anchor and tour edges is the board dimension itself. An anchor is nonzero on this space and can be extended to a basis from the edges.

**Why the dip at seven?** The seven board constraints are
$$
 B_{a+1,0}=\bigoplus_{b=0}^{7} B_{a,b},\qquad 0\le a<7,
$$
since $(1+X)^7=1+X+\cdots+X^7$. They are independent and exhaust the codimension. On the 25-dimensional kernel of the full line map they reduce to the seven left-border entries below the top cell. By the [translated eight-cell basis](KNIGHT.md#why-it-suffices-to-search-one-ghost-at-a-time), only translations with zero horizontal offset touch this border. They project onto the five independent pairs $e_j+e_{j+1}$ for $1\le j\le5$. The corner vanishes and the other six bits sum to zero. So only five of the seven constraints cut down the kernel, leaving dimension $25-5=20$ and line rank $57-20=37$.

At the opposite end, the contiguous $n\times n$ board for dyadic $n$ needs only the horizontal and vertical families. The row polynomials span the multiples of $(1+X)^{n-1}$ through degree $2n-2$, and columns span the corresponding multiples of $X^{n-1}$. These spaces intersect in the one-dimensional product line by coprimality. Their sum has dimension $2n-1$.

## From one prime word to a robust alphabet

By case 2 the eight-bit chart windows include some $x$ of odd weight in every interval. Write $C(x)_{ab}=x_{b-a\bmod8}$. The eight rotations are a basis since $x(1)=1$ makes the polynomial a unit modulo $(R+1)^8$. With $U=1+R+R^2$, the four words
$$
 x,\quad xU,\quad xU^2,\quad xU^3
$$
give all the long labels in the [43-label construction](PALETTE-8-TWO-LOSSES.md#a-construction-from-a-single-invertible-board) after rotation. Two more difference words and one short orbit give the 63-label construction. Only the first word must come from the prime interval. The others are computed from it by cyclic XOR.

By [the circulant kernel theorem](PALETTE-8-KNIGHT.md#the-board-that-records-a-frobenius-orbit) the line map on $C(x)$ misses exactly the word 68, with offsets 2 and 6. Thus the chart windows themselves yield affine scan dimension seven, increasing to eight with any edge hitting one of these offsets. Precisely 32 edges of any closed tour work. If the edge reads offsets $a<b$ on the original chart word starting at rank $i$, what it observes in actual primes is
$$
 z_{i+a}\oplus z_{i+b}
 =\bigoplus_{a\le j<b}(b_{i+j}\oplus b_{i+j+P}).
$$
Here $b_j=g_j\bmod2$. The knight changes checkerboard color, so the edge reads an odd length of consecutive switch bits. This identifies the extra physical bit lost by the line scan.

Finally if $P$ is dyadic then $z=(1+S)^{P-1}b$ and the parity of eight adjacent chart bits is $(1+S)^7 z=(1+S)^{P+6}b$. Thus **the invertible boards occur exactly at odd cells of row $P+6$**. Case 3 gives both colors even for arbitrary rows within its range. An odd height need not be one, and the [folded integer endpoint obstruction](../../../research/gilbreath_fair_eight_copy_control_and_folded_endpoint_moments_20261214.md) remains.

## The shortest possible block of starts occurs arbitrarily late

**PROVED.** The growing-depth theorem above has a sharper counterpart on shallow rows. On every sufficiently large interval $[X,X+X^\theta]$, $7/12<\theta<1$, there are **65 consecutive starting ranks** already giving affine dimension 64 for the board of spacing ratio eight at any fixed depth $t$ and $d=1$. This is the minimum possible number of boards. The threshold depends on $t,\theta$. In contrast the earlier arbitrary-depth estimate gives no such cutoff on the number of starts.

Use the [monochromatic cluster construction](../../../research/hardy_gilbreath_fixed_depth_transitions_from_monochromatic_prime_clusters_20261214.md) from [Maynard, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3), and the [triangular marker argument for affine rank](../../../research/heraclitus_gilbreath_collar_local_affine_rank_20261214.md). For any fixed $L$ obtain $L+1$ primes of one class modulo four in the first third, a prime of the other class in the middle third and enough later primes in the last third. All primes in the first run are consecutive. At the first class change after the run there is a rank $j$ with
$$
 b_{j-L}=\cdots=b_{j-1}=0,\qquad b_j=1 .
$$
Any nonzero binary polynomial $F$ of degree $f$ on $b$ has its corresponding first one at $j-f$ following the zero stretch. For every $f+md\le L$, take the $m+1$ starts
$$
 j-f-md,\ j-f-(m-1)d,\ \ldots,\ j-f
$$
on the filtered word $Fb$. Their stride-$d$ length-$m$ vectors begin with zero and then have their first one successively in the last through the first coordinate. They affinely span, regardless of the remaining bits. Take $F=(1+S)^t$, $m=64$, and apply the invertible Pascal board map. This also applies to lag charts with $F=1+S+\cdots+S^{P-1}$. The unit stride matters to the conclusion about *consecutive* starts.

**One endpoint for many shifts.** The same $j$ satisfies $b_j\ne b_{j-P}$ for every $1\le P\le L$ simultaneously. More generally the single marker above certifies all filters and spacings with $f+md\le L$. This works on growing scales with many disjoint certificates in $[X/2,4X]$. For each fixed sufficiently small $\epsilon>0$ the following counts hold for all sufficiently large $X$ with a small enough absolute $c>0$.

| allowed $L$ | at least this many disjoint marker neighborhoods |
|---|---:|
| $\lfloor c\log\log X\rfloor$ | $X^{5/12-\epsilon}$ |
| $\lfloor c\log\log\log X\rfloor$ | $X^{14/15-\epsilon}$ |

For the first line use the [many starts and nearby opposite color](../../../research/gilbreath_actual_shallow_rows_bicolor_lower_bound_from_prime_clusters.md) with a run long enough for $L$ zero gaps. Map each of $X^{1-o(1)}$ starts to the **first** change after its run. Each change is charged by $O(X^{7/12+\epsilon/3})$ starts by the short-interval estimate there. For the second line use the [long maximal runs with distinct exits](../../../research/gilbreath_modular_run_boundaries_almost_all_short_intervals_20261214.md) at modulus two with $\epsilon/2$. In both cases greedily separate the resulting ranks by $2L+2$, costing only $O(L+1)$ in the count. This leaves the full input neighborhoods from rank $j-L$ through $j+L+1$ disjoint. All those later endpoints fit by prime counting. These short lags give polynomial counts. The logarithmic theorem handles shifts as large as $N^{1-\delta}$, where a monochromatic marker of the required length is unavailable.

## Finite scale

**FINITE-EXACT.** Using odd primes through 100,000, the first attaining prefix lengths for affine dimension 64 are below. A start moves by one prime rank. The vertical stride is $8d$. Each entry also gives affine dimension 39 for the line scan by that time.

| depth $t$ / stride $d$ | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 65 | 65 | 67 | 68 | 67 | 67 | 67 |
| 1 | 65 | 65 | 66 | 67 | 66 | 66 | 71 |
| 6 | 66 | 66 | 65 | 65 | 67 | 66 | 66 |
| 27 | 65 | 66 | 65 | 68 | 66 | 69 | 66 |

The chart windows for every $1\le P\le128$ reach affine dimension eight by the first 18 starts, with 18 needed at $P=28$. Among the 168 undirected knight edges on the full board, 84 recover the circulant bit. These are observations in the indicated finite universe. Run **python3 -B half_prime_triangles.py** for the [integer-row computation](half_prime_triangles.py).
