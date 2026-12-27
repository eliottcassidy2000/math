# The first repeated hole count and an ordered reading of the 8 by 8 board

**PROVED with FINITE-EXACT steps.** A changing Fibonacci coordinate gives
a reconstruction theorem. On rational boards measure the ordinary rows,
columns and both families of diagonals. Next label position $i$ by $m+i$
and measure the ordered prime valuations of pairs. For $m=2,3,5$ successively
the dimensions gained are
$$
       39,\quad 16,\quad 6,\quad 3.
$$
After the first two readings the entire nine-dimensional ambiguity is
skew-symmetric. For a single common start, the lines and the ordered reading
determine every board **if and only if** $m\ge6$. Changing only the second
start from 4 to 5 makes a square matrix of determinant $-1$ on the line kernel.

**CITED / CONDITIONAL transfer.** The logarithmic version uses Corollary 1.3
of the attached Schanuel manuscript. No transcendence result is needed for
the integer statements. Position labels, observations and the order in which
they are used are part of the construction. There is no Chan–Pak coverage
or Moore graph existence assertion here.

## 1. Which arrows reverse and what their endpoints remember

Use the [strict operation convention](chan-pak-wedge-double.md#which-arrows-change)
and [THM-2422 on paired parents](../01-canon/theorems/THM-2422-operation-fibres-summand-closure-and-twin-center-ancestry.md).
There is an additive arc $x\to n$ if $n=x+y$, with $x,y$ distinct
positive integers. There is a product arc if $n=xy$ with distinct integers
$x,y>1$. For $y>2$, the additive co-parent of $x$ at $xy$ is
$x(y-1)\ne x$. For $y=2$ this breaks down. Add all the missing doubles
to the additive graph oriented $2x\to x$. Select the product edges and
reverse exactly the retained doubles, $x\ge3$. The edge between 2 and 4
is discarded. Without completing the doubles even the unoriented inclusion
fails at $3\to6$. In the [THM-362 weak shadow](../01-canon/theorems/THM-362-natural-operation-graph-shadows.md)
equal summands are allowed and the upward inclusion needs no such reversal.
In either version, an arc alone omits the other parent.

Here is an intrinsic way to find the
[known prime exchange](../05-knowledge/results/hyperelliptic_kernel_catalan_20261129/ADDITIVE.md)
without starting from primes or perfect powers. Start with any two coprime
integers $2\le a<b$ and close under sums of distinct available values.
Write $S=a+b$, $P=ab$, and let $h,q$ be the count and sum of the missing
positive integers. By the [strict closure formula (S1)](../05-knowledge/results/session259_arithmetic_graph_growth_20261111/summand/RESEARCH.md),
the result is $\{a,b\}\cup(S+\mathbb N_0a+\mathbb N_0b)$. The first new
value uses both seeds, after which either seed can always be added again.
The gap polynomial is
$$
 H(z)=\frac{z}{1-z}-z^a-z^b-
       \frac{z^S(1-z^P)}{(1-z^a)(1-z^b)} .
$$
Use the unique representation in the monoid with the coefficient of $b$
in $[0,a-1]$. Expanding at 1, or using
$1/(1-e^{-at})=1/(at)+1/2+at/12+O(t^3)$ in $H(e^{-t})=h-qt+O(t^2)$,
gives
$$
 2h=P+S-5,\qquad 12q=(P+S)(2P+S)+P-12S-1 .
$$

**First collision.** For fixed $h$ the seeds correspond exactly to
factorizations $(a+1)(b+1)=2h+6$ with $3\le a+1<b+1$ and the original
coprimality. Below 24 the smaller factor can only be 3 or 4. A collision
requires a multiple of 12, and 12 gives just $3\cdot4$. At 24 both
$4\cdot6$ and $3\cdot8$ qualify. Thus 9 is the first repeated count.

| seeds | $S$ | $P$ | $S+P$ | $h$ | missing values | $q$ |
|---|---:|---:|---:|---:|---|---:|
| 3,5 | 8 | 15 | 23 | 9 | 1,2,4,6,7,9,10,12,15 | 66 |
| 2,7 | 9 | 14 | 23 | 9 | 1,3,4,5,6,8,10,12,14 | 63 |

At fixed $h$, increasing $S$ by one lowers $q$ by $(h+9)/6$.
The two cumulative strict witness counts therefore differ by exactly
3 at every cutoff $N\ge30$ by (S6). The two moments determine $S$ and
$P$, then the unordered seeds, since that slope is nonzero.

For odd $b\ge3$, the [corrected example](../01-canon/MISTAKES.md#2026-12-27--odd-holes-before-the-second-seed)
has all odd holes below $b$ and the evens from 4 to $2b$.
Set $x=b+1$. Its first moment satisfies
$$
 q+1=x^2+x(x-8)/4 .
$$
At fixed sum $x+1$ the smallest possible product is $2(x-1)$, uniquely
at these seeds. The displayed formula for $12q$ increases strictly with
$P$. Thus among all such coprime pairs with $x$ even and $x\ge8$,
$q+1\ge x^2$, with equality only at $(2,7)$. The odd rows contribute
$1+3+5=9$ and the even rows plus one mark give $54+1=55$.

This recovers $3+5=2^3$ and $2+7=3^2$. Only the assertion that no other
consecutive nontrivial perfect powers exist invokes
[Mihăilescu's theorem](https://www.math.kth.se/4ecm/program/mihailescu.pdf).
The graph argument independently singles out the same two integers.
The number 23 here measures sum plus product, without assigning those
23 units to paths in any tournament. Keeping the ordered exponent
rows $(2,7),(3,5)$ also recovers an [eleven-cycle and its integer
edge weights](torus-eleven-cycle.md) from the embedded torus kernel.

## 2. The changing Fibonacci corner and the 39 tree labels

With $F_0=0,F_1=1$, let $Z_h$ consist of binary strings of length $h$
without consecutive ones. The weight-$j$ words correspond to $j$ selected
positions separated by at least one gap. Subtract $0,1,\ldots,j-1$ from
the ordered positions to get $\binom{h+1-j}{j}$ possibilities. Hence the
weight polynomial sums a diagonal of the simplex array. Its value at one
is $F_{h+2}$, also immediate by splitting on initial 0 or 10. On the
ordered square of words use the nested corners
$(0Z_{h-1})^2\subset Z_h^2\subset(\{0,1\}^h)^2$. The three sizes are
$$
    4^h-F_{h+2}^2,\qquad F_h F_{h+3},\qquad F_{h+1}^2.
$$
At depth three the outer labels $B$ are $011,110,111$ and
$Z=000,001,010,100,101$. The smaller corner uses $000,001,010$.
Thus $64=39+16+9$, with $39+16=55=F_{10}$. The scalar identity
$F_n^2-F_{n-2}^2=F_{2n-2}$ follows by factoring the difference
and using the Fibonacci addition formula. At depth four the three sizes
are $192,39,25$. The value 39 moves from the outside to the middle.

There is a literal coordinate change to the
[Moore shell diagonal](../05-knowledge/results/catalan_moore_fibonacci_20261227/AXES.md#move-along-the-diagonal)
from the concurrent calculation at `a6aafe7d1db`.
For diameter $D$, counting positive choices of odd signs on fixed
representatives gives $(1+x)^D$. The degree-$2+x$ Moore shell
for $D\ge1$ counts $(1+x)^D+(1+x)^{D-1}$, with shell zero equal to 1.
Its weighted diagonal at $D+k=h$ obeys $G_0=1,G_1=2$ and
$G_h=G_{h-1}+uG_{h-2}$, as follows by summing the generating series
$(1+z)/(1-z-uz^2)$. In the words above this is exactly
$
       G_h(u)=\sum_{w\in Z_h}u^{|w|_1-w_1},\qquad h\ge1,
$
where $w_1$ is the leftmost bit. Split at the right end into a
terminal zero or a terminal 01 to prove the recurrence. Thus the
change from the usual independent-set polynomial is precisely to
leave a possible initial 1 uncharged.

For $u=2$ there is a bijection from arbitrary binary words. Read from
the right. Leave each terminal 0 alone. At a terminal 1 with a
predecessor, replace the block $b1$ by 01 and store $b$ on that 1.
Repeat on the remaining prefix. A lone leading 1 needs no mark.
To invert, restore each bit immediately preceding a marked 1.
At length three this sends the three invalid strings to
$011\mapsto001$, $110\mapsto010$, $111\mapsto101$, each with
mark one. The five valid words remain with all marks zero. This
realizes $G_3(2)=3+5=8$ as a partition, with $G_4(1)=G_2(6)=8$
in the neighboring coordinates. For larger depths a word can have
several noninitial ones and hence several marked versions.

Why the [prefix tree at depth three](chan-pak-seven-cut-prefix.md#5-what-the-39-chart-remembers)?
Let $a=|B|,b=|Z|$, $x=a+b$. The exterior splits as
$B\times\{0,1\}^h$ and $Z\times B$. To index all $2x-1$ nodes of a full
binary tree by the second rectangle requires
$$
        ab=2(a+b)-1,\qquad (a-2)(b-2)=3.
$$
For positive integers this forces $\{a,b\}=\{3,5\}$, $x=8$.
Now the first rectangle also has the right size, since $a=h=3$.
Order each alphabet by its binary integer. Use the three bad words
to index the three ancestral split positions of each leaf. Number the
nodes in heap order $i=1,\ldots,15$ and send $i$ to the zero-based
indices $(i\bmod5,i\bmod3)$ in $Z\times B$. The Chinese remainder
theorem proves bijectivity. Left descent $i\mapsto2i$ on internal
labels acts by doubling in both factors. Counting a node once and
each internal node once more for each leaf below it now gives
$$
           8(1)+4(3)+2(5)+1(9)=15+24=39 .
$$
The identification uses a bit order. It does not equate the rank of
a zero-one mask with a dimension of line measurements. See the
[earlier rank-two hostile example](../05-knowledge/results/binary_39_alternating_63_golden_triples_20261206/README.md)
and the [two-axis repair](zeckendorf-knight-frames.md).

The Walsh matrix on any down-set of masks has the factorization
$H=J\operatorname{diag}((-2)^{|A|})J^\top$ where
$J_{S,A}=1_{A\subseteq S}$. Expand $(1-2)^{|S\cap T|}$ to prove it.
Order the three successive groups as $(0,1,2),(4,5),(3,6,7)$.
Their pivot valuations sum to $2,3,7$ respectively and the nested
determinants are $4,-32,4096$. Thus $3+5$ counts the exterior and
retained labels, and $2+7$ counts the inner and exterior **pivot
valuations**. The latter omits the middle group. These are different
statistics of one marked matrix.

## 3. Odd functions and the two figurate axes

The CRT coordinates above also transport negation, giving one fixed
zero and seven opposite pairs. An odd sign on the nonzero classes
selects one of each pair, hence a circulant tournament by
[LEM-004](../01-canon/theorems/LEM-004-tournaments-are-odd-functions.md).
There are $2^7$ such choices on labelled differences. For any odd
$t=2r+1\ge3$, write $x=r+1$ and $T_x=x(x+1)/2$. In a set of $r$ ordinary
names and two marked names, the pairs avoiding both marks number
$T_{x-2}$ and the pairs meeting a mark number $1+2r=t$.
Consequently
$$
 t=T_x-T_{x-2},\quad d=T_x+T_{x-2}=x^2-x+1,\quad
 (t+d)/2=T_x,\quad 4d-3=t^2.
$$
The common polynomial of polygonal $x+(s-2)\binom x2$ and simplex
$\binom{x+k-1}{k}$ for $s\ge3,k\ge1$ is $T_x$ at $(s,k)=(3,2)$
by degree and leading coefficient. The same two-mark deletion
therefore recovers the odd sign domain and the integral diameter-two
Moore degree formula. The map forgets the actual signs. The
[Moore trace condition](../05-knowledge/results/moore_3_5_15_interpolation_hinge_spc_20261208.md)
additionally requires $t\mid15$ for $d>2$, because
$t\mid d(d-2)$ and $16d(d-2)=(t^2+3)(t^2-5)$. The test $t=7,d=13$
fails despite the odd-function construction working perfectly.
See also [Hoffman and Singleton, §2](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf).

At $x=2,3,8$ these are $(t,d)=(3,3),(5,7),(15,57)$.
The corresponding midpoints are $3,6,36$. Tripling $(5,7)$ gives
$(15,21)$ with midpoint $18$. Changing the triangular coordinate
from 3 to 8 instead gives $36$. In fact $m(t)=(t+1)(t+3)/8$ satisfies
$m(3t)-6m(t)=3(t-5)(t+1)/8$. The two operations agree at the
gap, and differ in the degree. The second note realizes
[the five numbers 2, 3, 6, 18, 36](zeckendorf-knight-frames.md#4-the-two-and-three-independent-constraints)
as dimensions on one object.

## 4. An ordered reading at consecutive integers

Take a rational $8\times8$ matrix $K$, with indices $0,\ldots,7$.
Read all sums along $i,j,i+j,i-j$ constant. On differences of boards
with the same readings the generating polynomial factors as
$$
 K(X,Y)=G(X,Y)Q(X,Y),\qquad
 G=(X-1)(Y-1)(X-Y)(XY-1),\qquad \deg_X Q,\deg_Y Q\le4.
$$
Indeed substitute $1$ on each axis, then $Y=X$ and $Y=X^{-1}$.
The four distinct irreducible divisors multiply. The converse follows
by the same evaluations. This works over any field and integrally
by primitivity. Thus the rank of the line readings is $64-25=39$.
See [the chess-board construction](eight-binary-tilings-and-chess-lattices.md#a-sharper-test-with-the-actual-knight-moves).

For $m,n\ge1$ let $A_m[p,i]=v_p(m+i)$, using all primes occurring in
the eight integers. Define
$$
       R_{m,n}(K)=A_m K A_n^\top,\qquad R_m=R_{m,m}.
$$
This is a sum of **ordered** tensors. At a single cell it retains both
factor directions. At a fixed prime pair it adds their contributions
over the entire board. Marginalizing to a product loses the order
because $v_p(ab)=v_p(a)+v_p(b)$.

**Theorem.** In addition to the ordinary lines, $R_m$ is sufficient for
unique reconstruction over $\mathbb Q$ precisely for $m\ge6$.
The ranks on the 25 unknown coefficients of $Q$ are
$$
\begin{array}{c|rrrrrr}
m&1&2&3&4&5&\ge6\\ \hline
\operatorname{rank}&15&16&16&20&20&25.
\end{array}
$$
The joint reading $R_2,R_3,R_5$ on $GQ$ has successive ranks
$16,22,25$. Its 25-column matrix has an integer left inverse.
The single asymmetric reading $R_{4,5}$ on $GQ$ has determinant $-1$
when both prime lists and both exponent lists are increasing, pairs in
lexicographic order. The last two assertions concern the integer
coefficient readings. They work after reduction modulo any modulus.

**Proof of the infinite part.** It suffices that the columns of $A_m$
are affinely independent. Choose a left inverse of the matrix obtained
by appending an all-ones row. The extra row and column of the augmented
observation on a line-kernel board are zero by its row and column sums.
Hence the inverse recovers the board.

More generally on a window of length $b\ge2$, put
$L_b=\operatorname{lcm}(1,\ldots,b-1)$. For $m>L_b^2$ the columns are
even linearly independent. For each prime row with a power $p^e>b-1$
dividing a window entry, assign the row to that unique column. Such
a power cannot divide two entries less than $b$ apart. Weight each row
by $\log p$ and add the rows assigned to each column into a square
matrix. In column $i$ the product of the prime powers not assigned to
$i$ divides $L_b$. Thus the diagonal contribution is at least
$\log(m+i)-\log L_b>\log L_b$ and the sum of all off-diagonal entries
is at most $\log L_b$. Strict column diagonal dominance gives the claim.

**FINITE-EXACT remainder.** Here $L_8=420$. For each $1\le m\le176400$
a prime $p>7$ occurs in at most one column, so the corresponding coefficient
in any affine dependence vanishes. Retain only the 7-smooth entries and
perform rational elimination on their vectors
$(1,v_2,v_3,v_5,v_7)$. The complete list of affine deficiencies is

| starts | deficiency |
|---|---:|
| 1,2,3 | 3 |
| 4,5 | 2 |
| 6,7,8,9,14 | 1 |

At these ten starts the checker maps each of the 25 monomials $X^aY^b$
to the ordered reading of $X^aY^b G$. Exact elimination gives the
displayed rank table. The joint ranks use vertical concatenation.
A gcd of 1 among a subset of maximal minors suffices for the integer
left inverse by Bézout and adjugates. The separate mixed determinant
uses the same 25 monomials. This proves the theorem.

**Why the last nine are directed.** Since $G(Y,X)=-G(X,Y)$,
symmetric line-kernel boards correspond to skew $Q$ and have dimension
10. Skew boards correspond to symmetric $Q$ and have dimension 15.
For $m=2$ the primes are $2,3,5,7$. The output splits into symmetric
and skew dimensions 10 and 6. Full rank 16 forces both summands to
be onto. The remaining nine dimensions are all skew. At $m=3$ a
second six skew coordinates are recovered. At $m=5$ the remaining
three are recovered. These three starts are a chosen Fibonacci path. The
[seed calculation](../05-knowledge/results/catalan_moore_fibonacci_20261227/SEEDS.md)
generates $(2,3)\mapsto(3,5)\mapsto(5,8)$ on ordinary labels, while
[the same matrix on log labels](../05-knowledge/results/catalan_moore_fibonacci_20261227/LOGS.md)
gives $(2,3)\mapsto(3,6)\mapsto(6,18)$. We move the position labels
before taking valuations. The table makes clear that other starts
can succeed.

In particular the first 55 measurements already determine **all**
seven [signed comparisons](chan-pak-seven-cut-prefix.md#5-what-the-39-chart-remembers)
and the trace, since every $s^\top K s$ kills the skew part. In the
reverse direction, those comparisons cannot recover individual arrows.
The conclusion assumes access to the line sums and valuation readings.
It supplies no distributional bound on either for actual tournament words.

### A sharp nine-entry completion by changing only one axis

The [translated quartet](../05-knowledge/results/catalan_moore_fibonacci_20261227/QUARTET.md#the-all-translate-rank-theorem)
uses the four positions $0,1,3,5$ of a window. Its exceptional logarithm
ranks occur at starts $3,5,15$. What happens if instead we translate
the **whole eight-position window on just one axis**?

Let $U=A_2$ in prime order $2,3,5,7$, $B_n$ the three rows at $2,3,5$
of $A_n$, padding by zero for absent primes. Work on the 25 coefficients
of $Q$ after taking lines. Keep the sixteen entries of $UKU^\top$ and
add the nine entries of $B_2 K B_n^\top$, in row-major order. Call
the resulting square map $J_n$. Define
$
       W_n=\begin{pmatrix}\mathbf1^\top\\ U\\ B_n\end{pmatrix},
       \qquad \Delta_n=\det W_n.
$
Then for **all positive starts** $n$,
$
             \boxed{\det J_n=-4\Delta_n^3}.
$

**Proof.** Direct elimination gives $\Delta_5=-1$ and $\det J_5=4$.
Thus $W_5$ is an integral basis of rows. Write
$B_n=a\mathbf1^\top+C U+T B_5$ in it. Then $\Delta_n=-\det T$.
In the nine new readings the first term vanishes by the lines and
the second is already known from $UKU^\top$. The remaining term
right-multiplies the three rows of the old mixed reading by $T^\top$.
This multiplies the determinant by $(\det T)^3$, proving the formula
even for singular $T$.

| second start $n$ | 2 | 3 | 5 | 6 | 8 | 15 | 18 | 36 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\Delta_n$ | 0 | $-11$ | $-1$ | $-4$ | $-8$ | $-1$ | 0 | $-5$ |

In particular $5$ and $15$ recover all nine unknowns with minimal
nonzero absolute determinant 4. For 15 the change on the quotient is
$
 T=\begin{pmatrix}11&7&0\\3&2&2\\0&0&1\end{pmatrix},
 \qquad 11\cdot2-7\cdot3=1.
$
The rows of $(a,C)$ are $(0,0,-14,-32,-9)$, $(-2,1,-3,-5,-3)$ and
zero. These identities can be checked directly from the factorizations
of 5 through 12 and 15 through 22. For 18 the row of 2-valuations
already equals the row at 2, since adding 16 to 2 through 9 preserves
each 2-valuation. This explains the loss. For 5 the result persists
at every $n\equiv5\pmod{10800}$, since $10800=2^4 3^3 5^2$
preserves all three valuation rows of 5 through 12.

The lower bound 4 applies even to **arbitrary integer** nine-row
extensions keeping the original sixteen. They have rank 14 modulo 2
and adding nine rows gives at most 23. Any full determinant has at
least two even Smith factors. The completions at 5 and 15 therefore
have exactly two factors of 2 and no other torsion. They determine
integer inputs uniquely on the image, with two parity conditions
on proposed outputs. This explains the distinction from the
unimodular mixed start $(4,5)$, which changes the initial rows.

## 5. What the attached proof adds

The supplied OpenAI manuscript *Schanuel's conjecture*, title page
December 9, 2026, SHA-256
`4b5ca366769736b4180acd575dfda50019d01c17b34af0d052d5cb83a38d7da9`,
states Theorem 1.1 on page 1, the logarithm consequence in Corollary
1.3 on page 3 and the differential formulation in Theorem 1.5 on page 4.
See the [published source directory](https://github.com/openai/math/tree/main/preprints/Schanuels-conjecture-December-11-2026),
[verification scope](https://math.mit.edu/~drew/schanuel/) and
[prior prime-log intake](schanuel-release-audit-and-prime-log-tournament-kernel.md).
This transfer uses only algebraic independence of the real logarithms of
distinct primes as stated in Corollary 1.3. The period estimates and the
Lean proof were not independently rebuilt here.

In the absolute Kähler differentials $\Omega^1_{\mathbb C/\mathbb Q}$ put
$$
 \omega_{m,n}(K)
 =\sum_{i,j}K_{ij}\log(m+i)\,d(\log(n+j))
 =\sum_{p,q} R_{m,n}(K)_{pq}\log p\,d(\log q).
$$
Here $d$ is the universal field derivation. In particular $d(\log q)$
does not mean $dq/q$, which would be zero for rational $q$.
By the stated independence the $\log q$ extend to a transcendence
basis, so their differentials are linearly independent over $\mathbb C$
in characteristic zero. For each fixed $q$, rational independence of
the $\log p$ follows by exponentiating and using prime factorization.
Therefore equality of the one-forms is **equivalent** to equality of
every ordered coefficient. This is an exact mathematical encoding,
without any assumption of finite-precision access to field derivations.

For common starts, exterior differentiation sends one cell to
$d(\log(m+i))\wedge d(\log(m+j))$. Transposing the cell negates that
two-form, and diagonal cells vanish. The symmetric product of the two
logarithms instead forgets the orientation. Thus completing and reversing
doubles in §1 changes a **sign** in an exterior reading when both endpoints
are labelled by independent logs. For prime labels on distinct vertices
this always holds. With actual integer labels $x,2x$ it holds exactly
when $x$ has an odd prime factor, since the wedge reduces to
$d(\log x)\wedge d(\log 2)$. At $x=4$ both ends are powers of two
and the reversal is invisible. This is a concrete limit on recovering
the graph from the arithmetic labels.

The two prime pairs also exhibit three different levels of memory.
The shifted sums of logarithms agree because $4\cdot6=3\cdot8$.
The shifted wedges are $2\,d(\log2)\wedge d(\log3)$ and
$-3\,d(\log2)\wedge d(\log3)$, respectively. The original ascending
pairs have independent wedges, on $\{3,5\}$ and $\{2,7\}$. Shifting
to a common product keeps a signed distinction and reduces the dimension.

## Checks and boundary

Run `python3 -B 04-computation/experiments/zeckendorf_walsh_39.py`
from the root. The [checker](../04-computation/experiments/zeckendorf_walsh_39.py)
and [output](../04-computation/experiments/zeckendorf_walsh_39.txt)
also cover the companion note. The same output was obtained with
`python3 -B -O`. The source and output SHA-256 digests are
`f18dfde3ccd2dff5f0568338e3123e6d6cb7c1ceef54bb0430c510d5b0209df6`
and `140f368d4a80c712fe5dfbfaaaabcb59554707d1211a7eba59806a66ac836bab`.
Direct closure through $ab$ checks both moment formulas
for coprime $2\le a<b\le40$. This is a check on the proof, with no
inference outside that range by extrapolation. Independent elimination
also recovered the cumulative ranks $39,55,61,64$.

The [controlled forgetting card](../00-navigation/META-PATTERNS.md#controlled-forgetting-and-unlabeled-quotients-require-a-sidecar)
led to retaining the co-parent, ordered prime labels and the two
axis orders. The substantive remaining question for Chan–Pak is whether
actual word restrictions give estimates on these readings that force a
positive exact central count. Exact reconstruction alone does not.
