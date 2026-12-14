# Why slope three is natural for a dyadic proof of Gilbreath

**PROVED reduction.** At row $P=2^k$, retain just the first $3P$ cells. These control exactly the wall depths in $[2P,4P)$ once we decide to read the wall at least $P$ steps later. Those bands partition all depths from two onward. This explains the factor three from coverage by doubling. It does not assert that the prime triangle must have that slope.

Use $g_i=(p_{i+1}-p_i)/2$ on consecutive odd primes starting at 3, $A(0,i)=g_i$, $A(t+1,i)=|A(t,i+1)-A(t,i)|$. The wall is $W_t=A(t,0)$. Binary wall values are equivalent to the original conjecture by [the initial 2 calculation](GILBREATH-BOUNDARY-FRONT.md#the-integer-prime-boundary).

## One row, with fours allowed

For a dyadic $P$ let $u_i=A(P,i)$ for $0\le i<3P$. Let $j$ be the first odd address, or $3P$ if none. It can be read before doing any integer folds. With $b_i=g_i\bmod2$, it is the first $i<3P$ where $b_i\ne b_{i+P}$, by the [dyadic blackout identity](../../../research/gilbreath_dyadic_blackout_and_consecutive_prime_bias_20261214.md).

**Theorem.** Suppose just that $\max u_i\le2$. Then
$$
 W_t\in\{0,1\}\quad(2P\le t<4P)
 \quad\Longleftrightarrow\quad
 u_i=u_{i+P}\quad(0\le i<j-P).
$$
In particular if $j\le P$ there are **no** equality tests. Otherwise the first failed equality at $i$ gives the first failure in this band, at depth $2P+i$, of height two.

To prove it, for $t=P+r$ with $j\le r<3P$ the cone contains a one at row $P$. A two cannot survive, by the [maximum cut test](GILBREATH-MAXIMUM-CUTS.md). On the remaining interval $P\le r<j$, write $v_i=u_i/2$ on the all-even prefix. Its evolution is literal binary Pascal after dividing by two. At time $P$ the scaled prefix becomes $v_i\oplus v_{i+P}$ by $\Delta^P=1+S^P$. Its first nonzero point reaches the left edge after exactly its own index, by triangularity. This proves both assertions, including $j=3P$.

**Strict weakening.** The slope conjecture gives $\max u_i\le1$, so it implies both tests. Conversely on the positive integer tape $1,2,4,4,\dots$ the first difference row is $1,2,0,0,\dots$ and is fixed thereafter. Every test passes, while column one stays orange forever. For a failure despite the cap take $1,1,3,3,\ldots$ at $P=1$. The word $u=(0,2,0)$ has its first unequal pair at zero and $W_2=2$. Some information beyond a bound of two is indispensable.

For primes the two starting cells are $W_0=1,W_1=0$. Thus it suffices to exclude **raw sixes and higher only on the sampled rows** and settle any indicated equalities. A first failure in $[2P,4P)$ with $j\le P$ necessarily has a raw six or higher on that one row. The row condition itself can be replaced by excluding adjacent orange pairs on two rows. Under the first-failure assumption $u_0\le1$. If a value $\ge3$ at $1\le i<3P$ has an orange neighbor then there is a pair in row $P$ with left index $<3P$. Otherwise its two neighbors are at most one, so its two children give a pair in row $P+1$ with left index $<3P-1$. This test uses one extra right neighbor and allows isolated fours. See also the [last-turn pair calculation](GILBREATH-WALL-RESCUE.md).

## Exactly which tournament comparisons matter on a long blackout

Write $H(z)=\lfloor z/2\rfloor\bmod2$. For a required pair at $i<j-P$, compare the ordered heights at neighboring columns $i+a,i+a+1$ of row $r$ with the corresponding pair shifted right by $P$. Let $c_{r,a}$ be 1 if the two heights have opposite parity and **the larger side switches** under that shift, 0 otherwise. With opposite parity neither pair can tie. This observable retains the left/right orientation of each local comparison. The total order of unrelated vertices is immaterial.

**PROVED.** The pair agrees under the cap precisely when
$$
 H(g_i)\oplus H(g_{i+2P})
 =
 \bigoplus_{\substack{0\le r,a<P\\r\,\&\,a=0}}c_{r,a}.
$$
This is the no-common-bit Nim condition on two spatial and temporal indices. There are $3^k$ eligible addresses for $P=2^k$, one of three assignments at each bit. No assumption of independence is made.

Indeed use the [oriented carry formula](../../../research/gilbreath_mod4_oriented_carry_pascal_defect.md). The high bit of $|x-y|$ is the XOR of the two high bits with the extra bit $((x\oplus y)\bmod2)(\min(x,y)\bmod2)$. On the first $P$ rows that extra bit propagates by Pascal to the output with multiplicity $\binom{P-1-r}{a}$ modulo two. Its odd positions are exactly $a\,\&\,r=0$. The two input cones have identical parities because every comparison $b_{i+s}=b_{i+s+P}$ holds for $0\le s\le P$. Thus the two extra bits cancel except at a switch on opposite-parity parents. The initial high bits propagate by $1+S^P$, so the middle bit at $i+P$ cancels between the two outputs. Both outputs are even and at most two. Equality of their remaining high bits is therefore sufficient as well as necessary. Without the cap the formula gives equality modulo four only.

## How often the extra test is automatically empty

**PROVED on the prime tape.** A consecutive run of $m$ tested powers $P,2P,\ldots,2^{m-1}P$ with $j_Q>Q$ at each scale forces the first $2^mP$ gap bits to be $P$-periodic. At each doubling the first half copies to the second in full. Thus $m=o(\log P)$ by the [unconditional power-range mismatch](GILBREATH-LOG-MISMATCH.md). Otherwise on a subsequence $P\le(2^mP)^{1-\delta}$ for some fixed $\delta>0$. In particular the number of powers through $X$ requiring no extra test, divided by $\log\log X$, tends to infinity. Indeed for any $\epsilon>0$ all late gaps between successive good exponents $k$ are at most $\epsilon k$ after increasing the onset, so successive good exponents grow by a factor at most $1+\epsilon$. Send $\epsilon$ to zero. Under the [attained-edge hypothesis](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md) the same run has bounded length by the linear-range mismatch in a fixed ratio band inside the prefix. Neither bound proves that every test is empty.

**FINITE-EXACT.** Run **python3 -B gilbreath_dyadic_wall.py** with NumPy in this directory. The [checker](gilbreath_dyadic_wall.py) tests every possible even prefix with one representative of the irrelevant suffix for $P=1,2,4$ (8,333 tests). For $P=3$ the proposed pair rule fails 68 times among 1,023 tests, as expected because $1+S^3$ is no longer $\Delta^3$. The switch formula passes all 144 repeated-parity packets of length $2P+1$ on the alphabet $0,\ldots,3$ at $P=1,2$. The actual first $2^{21}$ odd-prime half-gaps have $j\le P$ at all 20 tested powers through $2^{19}$ and pass all row caps. Once an intermediate row is binary the checker propagates that certificate. It does not claim a record verification range.

**OPEN.** The theorem replaces a region of the infinite object by a logarithmic number of rows through any given depth. It does not provide a subquadratic algorithm for computing their integer entries, or prove the caps at unbounded depths.
