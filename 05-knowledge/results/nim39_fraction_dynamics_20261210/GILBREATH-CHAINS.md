# A positive interval for every step of a surviving cone

**PROVED finite reduction.** Each nonzero target has a chain of strictly positive intervals at different times. The intervals partition the time to the target. They also partition the independent input coordinates, even if the location of the highest entry changes direction many times. This yields a harmonic bound, an exact lattice index with fixed comparisons, and a parity test independent of all comparisons.

## The chain

Use $A(t,x)=(D^tg)_x$ for a positive integer word of maximum $G$, with $D$ adjacent absolute difference. Start at any target $A(s,u)=X\ge b\ge2$, $s>0$. Go to its [last strictly positive supporting word](GILBREATH-POSITIVE-RECORDS.md), pick **any** maximum of that word and repeat from this new target until time zero. In forward order we obtain
$$
 0=t_0<t_1<\dots<t_l=s,\qquad
 G\ge h_0>h_1>\dots>h_l=X,\qquad A(t_i,x_i)=h_i,\quad x_l=u.
$$
At each step put $r=t_{i-1}$, $d_i=t_i-r$, $j_i=x_{i-1}-x_i\in[0,d_i]$ and
$$
 v^{(i)}_a=A(r,x_i+a),\quad 0\le a\le d_i .
$$
Then $v^{(i)}>0$ entrywise, $M_i=\max v^{(i)}=h_{i-1}=v^{(i)}_{j_i}$, and
$$
 q_i=\gcd_a |v^{(i)}_a-M_i|=h_i,\qquad
 \bigoplus_{a\subseteq d_i} ((v^{(i)}_a-M_i)/q_i\bmod2)=1.             \tag{1}
$$
Here $\subseteq$ denotes submask. This is the exact positive-row identity, translated by the maximum. Strict height decrease follows from $M_i\ge q_i+1$. The triangles meet only at their common selected vertex for consecutive steps. The chosen maxima need not be the winners of the full comparison paths.

In fact either a single stage is long or many different start times must contribute. Since
$$
 \sum d_i=s,\qquad \sum\log(M_i/q_i)=\log(h_0/X),
$$
for every $0<\eta<1$ the stages satisfying
$$
                 d_i\ge \eta s\frac{\log(M_i/q_i)}{\log(h_0/X)}         \tag{2}
$$
cover at least $(1-\eta)s$ time steps. Sum the reverse strict inequality on the discarded stages. This strengthens the [single record test](GILBREATH-POSITIVE-RECORDS.md) to a statement about an entire chain, at the price of allowing the retained stages to occur anywhere in time.

For a hypothetical first Gilbreath failure the [forecast](GILBREATH-FIRST-FAILURE.md) supplies exactly such a target with $b=3$, $s=N^{1-o(1)}$ for $N$ top gaps. The bound $G\le N^{21/40+o(1)}$ is inherited from [maximum cuts](GILBREATH-MAXIMUM-CUTS.md). For fixed $\eta$, each retained stage either has $M_i\ge2q_i$ and $d_i\ge N^{1-o(1)}$, or has exactly the two values $m,M_i=m+q_i$ and $d_i q_i/m\ge N^{1-o(1)}$. The latter gives $d_i\ge N^{19/40-o(1)}$. On the actual prime tape the first stage has $d_1\le N^{17/30+\epsilon}$ by the [primitive cut result](GILBREATH-ARITHMETIC-TURNS.md) at depth one, with its cited analytic inputs. Thus a sufficiently late prime failure cannot use a single stage.

The positive tape consisting of one 1, then $n-1$ copies of 2 and a final 5, $n\ge2$, shows why arithmetic matters here. At depths $1,\ldots,n-1$ the rows are 1 followed by zeros and a terminal 3. The final entry is 2. The forecast target at $(n-1,1)$ has only one stage and only the top row supplies a positive witness with $q\ge3$. The first *two* half-gaps already differ as a pair from the prime start.

## A height bound that allows many small losses

For a fixed parent-closed set of cells, use every positive nonconstant word supporting a target in the set. Keep it when it passes (1) with $q\ge b$, using its own difference gcd and local maximum $M$. Let $D(M,q)$ be the greatest span $d$ retained, omitting absent edges. Compute in increasing $M$
$$
 P(M)=\max\big(\{0\}\cup\{P(q)+D(M,q): M\to q\}\big).
$$
For every target at time $s$ with height at least $b$, and every $0\le\theta\le1$,
$$
 \boxed{\quad
 s\le \max_{h\le G}P(h)
 \le A_\theta \sum_{h=b+1}^{G} h^{-\theta},\qquad
 A_\theta=\max_{M\to q}D(M,q)\left(\frac M{M-q}\right)^\theta .\quad}     \tag{3}
$$
Empty maxima are zero. The first bound follows along the realized chain. The second holds along **any** decreasing path in the height graph, by
$$
        ((M-q)/M)^\theta\le (M-q) M^{-\theta}
                            \le\sum_{h=q+1}^M h^{-\theta}.
$$
The height intervals on the right are disjoint along the path. $P$ is the smallest nonnegative potential satisfying all the edge inequalities, by induction. In particular it improves on using the largest weighted edge at every height. It forgets whether one can join the stages in space and time.

At $\theta=1$ this replaces the [band-by-band calculation](GILBREATH-CASCADE.md) by a harmonic sum on local maxima. There is a sharp synthetic equality family for **every** choice of integer durations $d_h\ge1$ at the unit drops $h\to h-1$, $h=G,\ldots,b+1$. Take $s=\sum d_h$, a spike of height $G$ and a tail of $s$ bits. Set the left Newton coefficients of the tail to one exactly at the starts of the stages, beginning at time zero. The coefficients are the left XOR values of successive rows. They specify a unique tail by triangularity. To ensure positivity on top, add one to **every** entry including the spike. Then the initial maximum becomes $G+1$ and the first difference is unchanged.

There is an even simpler positive realization with the original maximum $G$. Start with the desired coefficient sequence $c_0,\ldots,c_{s-1}$ and binary tail $z$ as above. Replace every zero in $z$ by 2. Since $z_0=1$, this leaves the first spike comparison unchanged and sends every tail difference to exactly its old value. Thereafter the spike loses one at the prescribed times and the bulk stays binary. At the first stage the $d_G$ leading tail entries are 1, by the initial Newton coefficients, and on later stages the same reasoning gives an initial run of $d_h$ ones. Where another bit exists it is different, since the next payment is at offset $d_h$. All positive words of difference gcd $\ge b$ have to start at the spike, since the bulk uses adjacent differences at most one. On the top, extending past the first run would include both 1 and 2. After that row the first zero stops the word. At intermediate times of a stage the neighbor is zero. Thus the edges are exactly $h\to h-1$ with maxima $d_h$ and the path bound is attained. At $\theta=1$ take $d_h=C/h$ for a common multiple $C$ of the heights to attain both bounds in (3). The examples concern integer tapes, without prime or wheel hypotheses.

For primes, a **sufficient open estimate** for eventual safety is
$$
                         A_{1/5}\le N^{17/30+o(1)}
$$
on the first $N$ half-gaps with $b=3$. Indeed (3) gives $s\le N^{74/75+o(1)}$, impossible for the forecast of a sufficiently late first failure. Equivalently one can restrict the test to the forecast cone of a proposed endpoint. For the statement about eventual safety independent of any earlier failures, use the entire triangle. It reaches cap two by that sublinear time, and the [gap mismatch argument](GILBREATH-MAXIMUM-CUTS.md) rules out a terminal two. An effective starting point is still needed for a proof at every depth.

## An independent coordinate for every step

Fix a chain geometry $(t_i,x_i)$ and choose either orientation at each fold throughout the cone, so each height is now a signed linear form of the original $s+1$ gaps. At ties retain the signed form even though its evaluated value is zero. This is the usual comparison convention with the tie condition kept separately, as in the [rank calculation for fixed masks](../../../research/gilbreath_tie_rank_exact_selection_exponent_20261214.md).

**PROVED.** The following integer change of coordinates has determinant $\pm1$:
$$
        g_{x_0},\qquad
        v^{(i)}_a-v^{(i)}_{j_i}
             \quad(1\le i\le l,\ 0\le a\le d_i,\ a\ne j_i).             \tag{4}
$$
In particular the simultaneous divisibility conditions in (1) define a sublattice of index **exactly** $\prod_i q_i^{d_i}$ before imposing the comparison inequalities, positivity and exact gcds. The factors need not be coprime.

To see this, start at $x_0$. At step $i$ one already has the gap interval $[x_{i-1},x_{i-1}+r]$. Append the left $j_i$ new gaps going outward and then the right $d_i-j_i$ going outward. Take the corresponding coordinates of (4) in that order. The old center uses only previously supplied gaps. Each newly read height at row $r$ involves exactly one new input endpoint with coefficient $\pm1$, because there is only one route to that extreme endpoint. All other inputs have appeared. This proves triangularity and the index claim. In particular the change of coordinates can be inverted without knowing the two sides in advance once the geometry and signs are supplied.

**Comparison-free parity.** Reducing (4) modulo two removes every orientation choice. Even $q_i$ forces its entire $d_i$-block of bits to vanish. Odd $q_i$ forces one affine equation of rank one on that block by (1), because the submasks of positive $d_i$ include both endpoints and removing one pivot leaves at least one. Thus the listed parity equations have exact joint codimension
$$
                \sum_{q_i\ {\rm even}} d_i+\#\{i:q_i\ {\rm odd}\}.       \tag{5}
$$
There can be additional restrictions. For example fixing the starting height fixes the anchor bit too. Unlike the integer index, (5) does not pay for an unknown comparison chamber.

### A dichotomy for the sixes

Let $F$ count the nonpivot sites over all stages where $v^{(i)}_a$ has parity **different from the minimum** of its stage. Every such site has value at least $q_i+1$, since the stage is positive and has difference gcd $q_i$. Even stages contribute none. For odd two-level stages these are exactly the additional maxima besides the selected one.

For any fixed $0<\delta<1/2$, among the $2^{s+1}$ possible input parity strings on one cone with $G\log(s+2)=o(s)$, all but at most
$$
                          2^{h_2(\delta)s+o(s)}                         \tag{6}
$$
have the following property for **every** positive integer lift of maximum at most $G$ and **every** such chain ending at height $\ge3$:
$$
                         F>\delta s .
$$
Indeed the length of the chain is below $G$. Encoding its durations, pivots and the parity of the minimum and pivot in each stage, and one top anchor bit, costs $O(G\log(s+2))$ bits. Given a set of at most $\delta s$ differing nonpivot positions among the $s$ positions, these data recover every bit of (4) and hence the original gap bits. The binomial tail gives (6). The same union bound applied to (5) bounds the number of strings admitting $\sum_{q_i\text{ even}}d_i\ge\delta s$ by $2^{(1-\delta)s+o(s)}$.

For a sufficiently late prime failure the size premise follows from the exponents above. Consequently either its gap parity belongs to an explicit small family, or a chain must carry many other high cells on its strictly positive rows. In the $4\to3$ case each such additional site is another four, available to the [linked prime-sign test](GILBREATH-PRIME-RUNS.md) when its hypotheses hold. Those sites are **distinct cells**. Their ancestors can merge, so this need not force many distinct high input gaps. No uniform or random law for actual prime parity strings is assumed. In particular the exceptional family cannot be discarded by counting alone.

## Computation

**FINITE-EXACT.** Run `python3 -B gilbreath_chains.py` with NumPy here. The [checker](gilbreath_chains.py) constructs the triangular matrix and tests its pivots at 91,952 targets of height at least two on all 19,525 words of lengths 2 through 6 over $1,\ldots,5$. The potential exceeds the last hot depth on 4,012 words, with the last depth taken as zero in the empty case.

The positive spike test constructs 4,092 duration lists (one through five drops, durations 1 through 4, terminal heights 2 through 4) and three additional harmonic equalities at $G=6$. It checks the entire edge set and final height in each case.

For each prime prefix the table uses every positive interval with $q\ge3$ and odd normalized read. Enumeration can stop below height three since maxima never increase. The last column rounds the harmonic upper bound up.

| Half-gaps from 3 | $G$ | Edges | Last depth with height $\ge3$ | $\max P$ | $A_1$ | Harmonic ceiling |
|---:|---:|---:|---:|---:|---:|---:|
|256|17|33|13|31|30|49|
|1,024|17|72|27|54|70|113|
|4,096|36|197|49|120|102|239|
|16,384|43|350|57|193|171|431|
|65,536|57|656|93|289|216|604|
|262,144|74|1,103|109|454|434|1,326|

**OPEN.** The test (3) needs control of the stage lengths, especially odd $q$ and $M=q+1$ far below the top. Another route is to show the exceptional parity families miss consecutive primes and then force depletion from the many high cells. These are distinct missing assertions.

