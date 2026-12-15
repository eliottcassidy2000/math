# What one actual winner must see after the minority count

**PROVED using the [finite prime rank panel](GILBREATH-TURN-RANK.md#a-prime-rectangle-common-to-every-endpoint-and-direction).** Use $A(t,x)=(D^tg)_x$, $Dv_i=|v_{i+1}-v_i|$, $g_i=(p_{i+1}-p_i)/2$ for odd primes from 3. Consider any positive target of height $h\ge2$ at $0\le x\le16,384$ and $t\ge268,599,296$. Backtrack its actual winner by retaining the larger parent. A tie would give zero and cannot occur. Let $s$ be the winning top gap and $\ell=g_s-h$ the sum of all payments on that path.

Use the [positive intervals](GILBREATH-CHAINS.md) with one change. On the last fully positive row before a target, take the **actual winner's position** as the next target, even when another entry in this row is larger. Repeat back to time zero. The stage triangles touch at selected vertices and have disjoint time interiors. In forward order a stage starts at $r$, has span $d$, ends at $r+d$ with height $q$, and has a positive base $v$ of $d+1$ entries. The difference gcd of $v$ is exactly $q$, by the [last positive identity](GILBREATH-POSITIVE-RECORDS.md). The winner pays at least one on the first step of the stage. Thus the stage heights strictly decrease, the number of stages is at most $\ell$, and the number $J$ of stages ending at **odd** height satisfies $J\le\lceil\ell/2\rceil$.

For each stage let $S_i$ be the number of adjacent changes of **parity** on its base. The following hold on this same choice of winner.

* There are at least **2,731 changes** in total and at least **2,219** in stages ending after time 50,331,648. Each change is a distinct comparison with positive payment and odd output at least $q\ge3$. Only one of the first-step comparisons per stage belongs to the selected winner.
* More precisely the number of changes is at least $8,192-2J$. It is the **sum of the numbers of occupied column residues modulo 16,384 across stages** that must attain this bound. Repeats of the same residue in a stage are free.
* Suppose $J=1$. The odd stage alone must give at least 8,190 occupied residues initially. At **each of its first 16,384 output rows**, it must still give at least 8,188 distinct residues carrying odd multiples of $q$. Thus it contains at least **134,152,192 distinct hot cells** on those rows. These are cells, not independent ancestors.

In particular if that sole stage has base in $\{1,4\}$, at least **4,095 separate four-runs** are required and the counted hot cells are threes. This excludes the [single-switch first failures](GILBREATH-MERGED-SPIKE.md) even when their minority count is arbitrarily large. The [exit and merger test](GILBREATH-EXIT-MERGERS.md) explains which of the runs can share an earlier source.

## A bound that survives changes of scale

Let $f_i=(p_i-1)/2\bmod 2$ or any binary labels whose adjacent XOR gives the gap parity. Let $B=2^b\ge2$ be the width of a rectangle of consecutive labels inside the final cone, arranged in row-major order. Write $\rho$ for its binary rank after XOR of adjacent rows. On a stage starting at $r$ define
$$
 U_i(p)=\#\{j\bmod B:(D^{p+1}v)_j\text{ is odd}\},\qquad 0\le p<d,
$$
and set $U_i(p)=0$ for $p\ge d$. Shifting to absolute columns does not change this count. It is zero on every even stage. At $p=0$ it is positive on every odd stage since the gcd is odd. For any $a\ge0$ let $I$ contain the odd stages ending strictly after $a$. Then
$$
 \rho-\lfloor(a+1)/B\rfloor
 \le \sum_{i\in I}(2U_i(0)+4)
 \le \sum_{i\in I}6 S_i .                                             \tag{1}
$$
Independently,
$$
 \rho-\lfloor(a+1)/B\rfloor
 \le \sum_{i\in I}\left(2\min_{0\le p<B}U_i(p)+8\right).               \tag{2}
$$
The minima may occur at different depths. Thus, with $a=0$, the total number of hot cells on the first $B$ output rows per odd stage, truncating at its end, is at least $B(\rho/2-4J)$. In the prime panel $\rho=B=16,384$. Equation (1) with the second cutoff removes 3,072 units of rank.

These tests use the Nim weights exactly. Let $E_i$ be the set of parity changes on $v$, indexed by the left site of each pair. The bit at position $j$ on the row measured by $U_i(p)$ is
$$
                  \bigoplus_{z\subseteq p} 1[j+z\in E_i].             \tag{3}
$$
Here $\subseteq$ denotes binary submask. Each pulse has at most $2^{\operatorname{popcount}(p)}$ descendants in this XOR calculation. Over a full dyadic block the unconstrained mass per pulse is $3^b$. The rank test measures the support **after** cancellation and projection to residues. At $p=B-1$ the bit is the parity of a whole length-$B$ window of changes. Equivalently it compares two base sites exactly $B$ apart.

## Proof by interpolation directly on changes

Use the dyadic interval growth of [the minority proof](GILBREATH-CHAIN-RANK.md). For clarity, $B_k(z)=\binom zk\bmod 2$ for any signed integer $z$, using formal series. In a stage process the binary expansions of the left and right added lengths in decreasing powers $D$. The old interval consists of $R+1$ gaps beginning at $c$, with $R=r+p$ and $D\mid p$. Read its labels in coordinates $z=i-c$ for a right addition or $z=c+R+1-i$ for a left addition. The old interpolant has degree at most $R+1$ in the binomial basis. On enlargement by $D$ positions read the $D$ new bits $w_j=(\Delta_z^{R+2}f)_j$, $0\le j<D$, where $\Delta$ is adjacent XOR. Add to the interpolant
$$
                   \sum_{j=0}^{D-1} w_j B_{R+D+1}(z+D-1-j).           \tag{4}
$$
All terms vanish on $0\le z\le R+1$. Their $(R+2)$nd differences are the singleton indicators on the $D$ new readings, since $B_{D-1}(y)=1[y\equiv D-1\bmod D]$. The old interpolant has zero such difference. Triangularity at the newly added endpoints proves the interpolation. This absorbs both boundary terms of the earlier proof.

For $D\ge B$, each nonzero $w_j$ comes from some actual base change at absolute column $m$. By (3) and $D\mid p$, on a right addition $m\equiv c+j\bmod D$, and on a left addition $m\equiv c-1-j\bmod D$. Reflect the latter term by $B_k(-y)=B_k(y+k-1)$. In either orientation the pair (order, shift) of the term written as $B_k(i+A)$ is
$$
                          (k,A)\equiv (r+1,-m-1)\pmod B .
$$
Each pair costs rank at most two in total. Indeed split the column test according to whether adding the low shift causes a carry. For each carry the low submask test is fixed across all terms with that pair. This costs at most $2U_i(0)$.

The small additions together cost rank at most four by the [vertical calculation](GILBREATH-CHAIN-RANK.md#why-the-charge-is-independent-of-the-length). Their sum vanishes on the old interval and its degree increases by at most $2B-2$. In the binomial expansion around the old left endpoint, the orders run over at most $2B-2$ consecutive integers. On the rectangle, splitting the argument into a multiple of $B$ and a remainder between zero and $2B-2$ therefore uses at most four vertical binomial orders. An even stage contributes nothing since its changes vanish. The interpolant completed through time $a$ costs at most $\lfloor(a+1)/B\rfloor$ after differencing, by the same binomial expansion from degree zero through $a+1$. This proves (1).

Now split each charged stage at any of its first $p<B$ steps, or stop at its end if shorter. Follow the actual path to the split point. The initial piece uses only small additions, costing at most four. The remaining piece, if any, costs at most $2U_i(p)+4$ by the proof of (1), valid on arbitrary interval growth with no positivity condition. Choosing the split separately for each stage proves (2). All readings counted in (2) are multiples of $q$ because the first differences are. The disjoint time interiors prevent double counting, assigning the last row to the ending stage.

## Replay and boundary

**FINITE-EXACT.** Run `python3 -B gilbreath_switch_rank.py` with NumPy here. The [checker](gilbreath_switch_rank.py) tests 28,672 exhaustive and 1,000 seeded dyadic interpolations with 63,496 and 38,897 added terms respectively, including both orientations, the low pairs and the small-power order bounds. Of the 97,650 positive words of lengths 2 through 7 over $1,\ldots,5$, there are 8,544 hot final apices and 6,688 odd stages in their actual winner chains. The test includes the different minimizing splits in (2). The permanent prime claim uses the existing exact panel, not extrapolation from these small tests.

**OPEN.** Large $U_i$ forces many high positions even when the actual winner has few payments. It does not put those payments in series on that winner. A group of fours with a common ancestor, many different ancestors, and several disjoint groups that later meet are different cases.
