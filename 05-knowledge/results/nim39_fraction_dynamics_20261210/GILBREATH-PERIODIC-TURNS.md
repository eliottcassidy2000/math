# Winners paying little need many independent unpaid patterns

**PROVED with a finite prime rank.** At $0\le x\le16384$ and $t\ge268599296$ on the actual prime half-gap triangle, every path to a source obeys both statements.

* At most 100 positive payments force at least 65 different strings of 66 consecutive unpaid steps at odd active height. Their interior parity rows span all 65 bits. This includes winners from half-gaps at most 102 surviving at height at least two.
* At most ten positive payments force at least **29 disjoint** stretches of 212 unpaid steps each at odd height with **no direction period at most ten**.

At bounded cost, arbitrarily large fixed dimensions and period bounds follow at sufficiently late depths in each fixed strip of columns.

The [delayed interpolation](GILBREATH-TURN-RANK.md) prices turns at odd cells. An alternating path can use the whole budget for free. The [three-tap calculation](GILBREATH-HOT-TURNS.md) handles alternation. Here we construct the least-degree polynomial suppressing every mixed direction pattern of bounded period and allow a different pattern on each stretch.

## A moving code on every single path

Let $n=t+1$, $f_i=(p_{x+i}-1)/2\bmod 2$ for $0\le i\le n$, and $\Delta=1+S$ where $S$ advances the index. Gap parities are $\Delta f$. At step $k$ going backwards, the remaining gaps are $[l_k,l_k+k]$. Delete the left end for $e_k=1$, the right end for $e_k=0$, thus $l_{k-1}=l_k+e_k$. Steps decrease from $n-1$ to 1. A payment is the skipped child's height. A positive winner keeps the larger child.

For $0\le D<B=16384$, take the following rows of $D+1$ bits:
$$
 U_m=(\Delta^m f)_{l_{m+D+1}+1+[0,D]},\qquad 1\le m\le n-D-2.
$$
These are interiors of cuts of length $D+3$ at gap depth $m-1$. The path across the corresponding cone has $D+2$ steps numbered $m,\ldots,m+D+1$ in forward order.

**Distance theorem.** Every nonzero binary mask $F$ on these $D+1$ bits satisfies
$$
 \#\{m:F\cdot U_m=1\}\ \ge\ L_D=\left\lceil (B-D)/2\right\rceil-1.
$$
This is simultaneous over masks and paths. Any smaller certified $B$ with its own column and depth ranges in the [rank table](GILBREATH-TURN-RANK.md#a-prime-rectangle-common-to-every-endpoint-and-direction) works.

Apply $F(S)$ to the prime labels. Use the shorter path on $n-D$ gaps with left endpoints $l'_j=l_{j+D}$. It is legal even if it ceases to be a winner. In the delayed expansion the interior coefficient at $m$ reads
$$
 \Delta^m F(S)f_{l_{m+D}+1-e_{m+D+1}}
 =\Delta^m F(S)f_{l_{m+D+1}+1}.
$$
Use the interpolation without reflection with a virtual first left deletion. Only the first internal coefficient $m=n-D-1$ is outside our range. In each row of the full-column-rank differenced panel take all $B-D$ consecutive filter reads. Their masks are independent by injectivity of multiplication by a nonzero polynomial. Thus the filtered panel has rank $B-D$. It is interior to the shortened word. Row differencing kills the constant and the top impulse misses the panel. Each other coefficient costs at most two dimensions by single-borrow factorization. Allowing one missing coefficient proves the bound.

Let $P$ count positive payments. Delete all windows meeting such steps. At most $(D+2)P$ disappear. On an unpaid window the active height $h$ stays constant. For $h>0$ the entire top row consists of multiples of $h$ by [the gcd cut](GILBREATH-ROUTE-GCD.md). For even $h$, including zero, its binary row vanishes by triangular inversion. For odd $h$ the direction word alone recovers the binary row. Start at 1 and extend by the unique bit keeping each new apex odd. Thus if $(D+2)P<L_D$ the odd unpaid windows span the whole space, since otherwise a nonzero mask would kill them all. At $D=64$ there are at least $8159-6600=1559$ detections of **each** nonzero mask after 100 payments. This gives a binary linear code of dimension 65 and distance at least 1559 on the surviving positions. Different masks can detect the same positions.

**Late version.** The same proof after discarding all $m\le d$ gives minimum distance at least
$$
 \left\lceil (B-D-\lfloor d/B\rfloor)/2\right\rceil-1.
$$
All discarded terms share the vertical span in [the wall calculation, equation (4)](GILBREATH-WALL-RESCUE.md). Its dimension after differencing is at most $\lfloor d/B\rfloor$, also when just the first $B-D$ columns are retained. At $D=64$ one can discard the first **50,331,648** steps. The distance is still at least 6623, greater than $66\cdot100$. Thus even if all the early arithmetic estimates were exhausted on shallow cuts, the 65 independent unpaid words would still have to appear later.

## The exact polynomial of a repeated direction word

**PROVED.** Suppose an unpaid path at positive height $h$ repeats a length-$k$ pattern with $a$ left additions per period, $0<a<k$. Read its top row after dividing by $h$ and reducing modulo two. On every valid consecutive $k+1$ cells this row $u$ satisfies
$$
 G_{k,a}(S)u=0,\qquad G_{k,a}(S)=(1+S)^k+S^a.
$$
The original row thus obeys the binary-coefficient recurrence modulo $2h$. The polynomial depends only on the counts inside the period.

Take the first $k-1$ additions from the singleton. The resulting length-$k$ word is uniquely specified by the active bit one at each stage. Extend that word to a two-sided solution of $G_{k,a}$ using its two nonzero end coefficients. On this solution, increasing the depth by $k$ and moving the start left by $a$ reproduces the same active bit. These are exactly the translations of the repeating path, so every active bit is one. Uniqueness of successive extensions proves the assertion.

**Minimality.** Among polynomials killing all such words of all lengths for this $k,a$, the least monic one is exactly $G_{k,a}$. Take two period words with a common first $k-2$ letters containing $a-1$ left additions and finish by LR or RL. Align their singletons. The extended solutions coincide on the initial $k-1$ sites. They differ on the next added site for either word, since the common width-$(k+1)$ apex is odd and they choose opposite children there. Equivalently, their XOR on that width is $1,0,\ldots,0,1$. A shorter recurrence with nonzero ends could not continue $k-1$ zeroes into a one. Any polynomial killing all finite repeats kills both two-sided solutions since both ends expand without bound. Divide it by $G_{k,a}$ and apply the preceding argument to the remainder, stripping any monomial factor. The remainder is zero.

It follows that the least monic common polynomial for mixed periods at most $K$ is
$$
 F_K=\operatorname{lcm}_{2\le k\le K,\ 1\le a<k}G_{k,a}
 \quad\text{in }\mathbb F_2[S].
$$
Use $F_1=1$. Its degree $D$ is at most $(K^3-K)/3$ and $F_K(1)=1$. It is reciprocal because reversing a polynomial exchanges $a$ with $k-a$. Straight words leave a single endpoint impulse and vanish on the **interior** used here. This also makes $F_K$ minimal for that interior test over all sufficiently long repeats, as sliding interior tests over the two-sided solutions give the same divisibility condition.

## Disjoint alternatives

At each of at least $L_D$ detections of $F_K$, either the window contains a positive payment or it is an odd unpaid window with no period $\le K$. A period is equality at that shift wherever both letters occur. Greedy selection in increasing starting order gives at least $\lceil L_D/(D+2)\rceil$ disjoint windows. Thus if $U_K^*$ counts the maximum disjoint family of the second type, then
$$
 P+U_K^*\ge \left\lceil L_D/(D+2)\right\rceil .
$$

| $K$ | $D$ | steps per window | minimum $P+U_K^*$ |
|---:|---:|---:|---:|
|1|0|2|4096|
|2|2|4|2048|
|3|8|10|819|
|4|18|20|410|
|5|28|30|273|
|6|50|52|158|
|8|122|124|66|
|10|210|212|39|
|12|348|350|23|
|16|856|858|10|
|20|1690|1692|5|

**Unconditional divergence.** For any fixed nonzero filter $F$, the number of detections tends to infinity uniformly over paths and bounded $x$. If $F(1)=1$, the [periodic background and sparse pulse proof](GILBREATH-TURN-RANK.md#an-unconditional-recursive-rate-including-edits) applies to the filtered prime labels. For the arithmetic input take monochromatic prime strings of length $D+q+1$ to contradict a background of period $q$, using [Maynard, Theorem 3.3](https://arxiv.org/pdf/1405.2593#page=3). Increase the constant inside the double exponential there by $D+1$. Each filtered label well inside the string is its common bit. In particular this covers $F_K$.

For a general $F=\Delta^b E$, $E(1)=1$, a bounded pulse expansion for $Ff$ on the interior would give one for $Ef$ there. Indeed each submask column is a generalized binomial $B_j(A-i)$, and $B_{j+b}(A+b-i)$ is its $b$-fold antiderivative. Include the constant as $j=0$. The remaining homogeneous solution has period dividing any dyadic power at least $b$, by $\Delta^q=1+S^q$ for such powers. That fixed background is allowed by the same proof. The initial rank shift $x$ and all translations can be absorbed into the binomial arguments. This contradiction proves divergence. There are finitely many masks at any fixed width, so the distance tends to infinity as well.

**FINITE-EXACT.** Run **python3 -B gilbreath_periodic_turns.py** here. The [checker](gilbreath_periodic_turns.py) computes polynomial degrees and disjoint bounds, tests 2,026 mixed period words through length ten and all 45 swap pairs, and exhausts all unpaid direction windows through $K=4$, including the 1,048,576 length-20 words.

**Boundary.** The observed code is inside a single path's cone. No averaging over paths or restriction on the source is needed. At height one every binary direction word can be free. At height three the same holds on arbitrary tapes scaled by three. The missing arithmetic step concerns the frequency of these different patterns on marked divisible cuts of actual primes at increasing depth. The disjoint alternative alone gives no integer payment floor for an unrestricted surviving winner.
