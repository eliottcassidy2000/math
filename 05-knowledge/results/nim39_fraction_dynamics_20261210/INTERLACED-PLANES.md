# Interlacing is necessary for linear Collatz–Nim energy

**PROVED.** Fix $H\ge2$. Call a nondegenerate losing plane *a rectangle at a bit cut* if, for some $1\le r<H$, its four addresses are the four combinations of two distinct $r$-bit low words and two distinct $(H-r)$-bit high words. Equivalently, of the three nonzero XOR directions one has all its set bits below the cut and another has all its set bits above it. For every $H$-bit map $F(x)=Q_H(ax+b)$ with $a$ odd, the entire normalized energy of successful planes that are rectangles **on the input side or the output side**, at **any** such cut, is $O(\sqrt H)$, uniformly in $a,b$. As usual each ordered surviving triple has weight $4^{-H}$. This allows arbitrary low weights, offsets, and orientations. For the native code and the rational candidate any linear leading term must therefore come from planes with overlapping direction spans across every cut on both sides. [Energy definition](RANDOM-TREE.md) · [Growth lower bounds](RATIONAL-DOMINANCE.md)

An oriented rectangle at a specified cut has $4^H$ candidate ordered descriptions including degeneracies. Its normalized contribution equals the survival probability from independent uniform low words $u,v$ and high words $Y,Z$. Its other orientations cost at most a factor six. Sum over cuts and the two sides; dropping degeneracies before taking the union only lowers the upper estimate. Write $t=H-r$ and $M,M'$ for the odd counts in the two low parity words. These counts are independent $\mathrm{Bin}(r,1/2)$ both when sampling raw prefixes (the low parity map permutes them) and when sampling output prefixes. In particular their difference $d$ has mass function
$$
         p_r(d)=4^{-r}\binom{2r}{r+d},\qquad \max p_r(d)=O(r^{-1/2}).
$$
At a fixed pair of prefixes, the surviving rectangle test compares two independent copies of the same high difference. Its collision probability is at most its maximum point probability.

## Rectangles specified in the output

The two inverse high maps have the form $a^{-1}3^{-M_i}Q_t^{-1}(Y)+b_i$. Their relative slope is $3^d$. For $d\ne0$, prescribing a high difference $s$ imposes $3^d X+C=X\oplus s\pmod{2^t}$ with $X$ uniform. Expanding $X\oplus s=X+s-2(X\mathbin{\rm\ AND}s)$ gives independent binary digits of $X$ with coefficients $2^i(3^d-1+2s_i)$. Both possible coefficient valuations after removing $2^i$ are bounded by $g=2+v_2(|d|)$, by factoring powers of three (the same bound holds for a negative exponent). Among the first $t-g$ indices at least half have distinct coefficient valuations below $t$, since at most two indices can give each valuation. Conditional on all other digits, different choices of these selected bits give different sums by looking at the first distinct valuation. The maximum point probability is at most $2^{(g-t)/2}$, also trivially when $g\ge t$. [Two-sided edit strip estimate](NATIVE-RESIDUAL-STRIPS.md)

This costs only $O(2^{-t/2})$ after averaging over $d\ne0$. Indeed the symmetric unimodal law $p_r$ gives $\Pr[2^j\mid d,\ d\ne0]\le2^{-j}$: compare each nonzero positive multiple to the preceding block of $2^j$ masses on the positive half-line, then reflect. Consequently $\mathbb E[2^{v_2(|d|)/2};d\ne0]$ is bounded uniformly in $r$. The entire contribution from unequal weights, summed over all cuts on this side, is $O(1)$. Equal weights cost at most $p_r(0)$ at a cut. Their sum through $H$ is $O(\sqrt H)$.

## Rectangles specified in the input

The high output difference conditional on the two raw prefixes has law
$$
          Q_t(X)\oplus Q_t(3^dX+C)
$$
for a uniform high address $X$ and some $C\in\mathbb Z_2$. The relative slope is the ratio of the actual two arithmetic section slopes, valid even if the original odd affine slope is an arbitrary dyadic unit. Two estimates on this single law suffice.

First fix a prescribed mask $s$ with weight $m$. Its probability is at most $4\,2^{-m/6}$, uniformly in $d,C,t$. After $j$ common raw bits, condition on an accepted history. The remaining two arithmetic starts have relative slope $3^{e_j}$ with $e_j=d+M'_j-M_j$ and an arbitrary offset, and the first start has a uniform remaining tail. Here $M_j,M'_j$ count the two observed odd bits along the first $j$ steps. The parity of $e_j$ toggles at each 1 of $s$. Whenever it is odd, the next three-bit slope is 3 modulo 8. The word table $Q_3(0),\ldots,Q_3(7)=(0,5,2,3,4,1,6,7)$ gives
$$
          \max_v\#\{x<8: Q_3(x)\oplus Q_3(3x+c)=v\}=4
                      \qquad(c=0,\ldots,7).
$$
Thus a prescribed next three-bit block succeeds with conditional probability at most one half. At least $\lfloor m/2\rfloor$ endpoints immediately following a 1 have odd $e_j$. Discard endpoints without three remaining bits and greedily choose disjoint three-bit intervals. At least $m/6-2$ remain. Multiplying the conditional probabilities proves the estimate.

Second, if $m<\min(|d|,\sqrt t)$, the nonzero exponent $e_j$ never reaches zero along an accepted history. Some run of zeros has length at least $\sqrt t-2$, by splitting the zeros into at most $m+1$ runs. On that run the two parity words agree, equivalently the two arithmetic starts agree modulo $2^{\text{run length}}$, since $Q$ permutes the residues. Its probability conditional on the preceding history is at most $2^{2+\log_2 H-(\sqrt t-2)}$, since $0<|e_j|\le |d|+m\le H$. In the complementary weight range use the first bound. Combining and averaging over $d$ gives a uniform cut estimate
$$
      O\!\left(r^{-1/2}+2^{-\sqrt t/6}
                    +\min(1,16H\,2^{-\sqrt t})\right).
$$
Here $\sum_d p_r(d)2^{-|d|/6}=O(r^{-1/2})$. The first term sums to $O(\sqrt H)$ and the second is summable in $t$. Splitting at $t=4\log_2^2(16H)$ makes the last sum $O(1+\log^2(2H))$, which is $O(\sqrt H)$. This proves the assertion for both sides. It removes all one-cut rectangle configurations simultaneously from any search for the $11/3$ coefficient. It leaves the signed dependence of genuinely interlaced quadruples open.


## Stronger powers for the native code and its two rational rivals

**PROVED with a finite-exact four-bit constant.** Fix a positive odd integer $s$ and an integer $z$. For $Q((x-z)/s)$ at width $H$, the normalized contributions of one-cut rectangles specified in the input and in the output are respectively
$$
 O_{s,z}\big(H^{\alpha}\log(2H)\big),\qquad O_{s,z}(H^{\beta}),
 \quad \alpha=\frac1{2(1+\tfrac34\log_2(4/3))}=0.381307\ldots,
 \quad \beta=\frac1{2(1+\log_2(4/3))}=0.353347\ldots .
$$
The input exponent sharpens to $0.3000631530\ldots$ by replacing the four-bit estimate below with the [exact native sixteen-bit cyclic estimate and its proof across widths](CYCLIC-ENERGY.md). The refinements use the actual coefficient distribution of the canonical affine sections. The preceding $O(\sqrt H)$ result is uniform even when the input parameters change with $H$.

For a uniform native raw prefix $a<2^r$, let $M=M_r(a)$ be its odd count and $T=T^r(a)$. The joint law $\mu$ of $(M,T\bmod 2^l)$ is within $O(2^l/\sqrt r)$ in total variation of $\nu=\mathrm{Bin}(r,1/2)\otimes U_{2^l}$. Both have the same first marginal $p$. For two independent draws restricted to the event $M'-M=d$ at a specified $d$, their *unnormalized* discrepancy against any bounded test is $O(\max_m p(m)\,2^l/\sqrt r)=O(2^l/r)$. Replace first one draw, then the other: conditional on either first coordinate the probability of the required partner count is at most $\max p$. [Canonical-section theorem](SECTION-LIMIT.md)

For the output-specified rectangles it remains to improve only the $d=0$ term, and it suffices to use $l\le t$ high bits. Write $x$ for the canonical native raw prefix belonging to the low parity word. Its inverse section after the affine change has high offset $j-s3^{-M}T$, where $j=\lfloor(sx+z)/2^r\rfloor$ belongs to a fixed bounded set. For an upper bound use all pairs of possible $j,j'$: no independence of these carries is required. Under $\nu\otimes\nu$, at equal counts the relative high shift is uniform modulo $2^l$ for each fixed pair. The average of $\Pr[X\oplus(X+c)=Y\oplus(Y+c)]$ over a uniform shift $c$ is exactly $(3/4)^{l-1}$, $l\ge1$. For even shifts the collision probability reduces by one bit; for an odd shift the two possible higher shifts have opposite parity and their collision probabilities enter with coefficients $1/4,1/4$. Averaging therefore multiplies by $3/4$ at each level above one. The equal-count cost is
$$
             O_{s,z}(r^{-1/2}(3/4)^l+2^l/r).
$$
Take $l=\lfloor\beta\log_2 r\rfloor$ for large $r$ and sum. Cuts with $t<l$ cost only $O(\log H)$ in total. The unequal-count sum was already bounded independently of $H$.

For the input-specified case write its low raw prefix as $x=s a+z+2^r j$ with $a$ the canonical native prefix and $j$ in a fixed bounded set. The high section is $Q(3^M(y+j)/s+T)$. Conditional on any two counts in the comparison law $\nu\otimes\nu$, and for each candidate pair $j,j'$, the two high offsets are independent uniform residues. The rectangle success averaged over those offsets is a *cyclic-to-XOR* four-point test: set $D=Z-Y$ and shift the two starting arguments independently to uniforms $X,X'$. Then it asks if the differences of $Q$ on the additive steps $(3^M/s)D$ and $(3^{M'}/s)D$ agree. Equivalently use two independent uniform cyclic bases and the common step $D$ under the two maps $Y\mapsto Q((3^M/s)Y)$ and $Y\mapsto Q((3^{M'}/s)Y)$.

Here is a uniform estimate for that test at $l$ bits. Let $M_l^*$ be the maximum over binary tree permutations of the fraction of ordered *cyclic additive* parallelograms sent to XOR-zero quadruples. For four possibly different maps the mixed fraction is at most the geometric mean of their individual fractions. Expand the additive and XOR constraints by the characters of their respective groups and apply Hölder to four Fourier factors; a cyclic sign or complex conjugation has no effect on the fourth powers. Moreover $M_{u+v}^*\le M_u^*M_v^*$. Conditional on a passing low quartet, the upper cyclic relation has a fixed carry, absorbed by translating the fourth section's input. Each high section is a tree permutation, so the mixed bound applies. At four bits all $2^{15}$ tree permutations give cyclic numerators $1472,1600,1728$ with multiplicities $8192,16384,8192$. The denominator is $4096$, so $M_l^*\ll2^{-\delta l}$ with $\delta=\tfrac34\log_2(4/3)$. [Finite block and rectangle replay](interlaced_planes.py)

Use this estimate for $|d|\le K$, where $K=\lceil12\log_2(2r)\rceil$. Including the cost of replacing the actual endpoint law gives $O_{s,z}(K(r^{-1/2}2^{-\delta l}+2^l/r))$. For $|d|>K$ the earlier estimate from the three-bit table sums to $O(r^{-1/2}2^{-K/6}+2^{-\sqrt t/6}+\min(1,16H2^{-\sqrt t}))$. Take $l=\lfloor\alpha\log_2 r\rfloor$ when this is positive and at most $t$. Summing gives the stated power and logarithm.

**FINITE-EXACT illustration.** At twelve bits the numbers of distinct successful input rectangles and output rectangles are respectively $(4{,}396{,}756,4{,}520{,}100)$ for the native code, $(5{,}633{,}732,5{,}760{,}164)$ for $(x-2)/9$, and $(4{,}995{,}704,5{,}254{,}152)$ for $(x-14)/27$. These are separate side counts; some successful planes occur on both sides. The counter assigns each rectangle to the cut at the highest changed bit of its low direction, then compares two distinct high words in the corresponding derivative histogram. Run `python3 -B interlaced_planes.py 12` here; add `--block` for the four-bit constant.
