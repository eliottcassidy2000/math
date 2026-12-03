# Four active marks and two Pythagorean hypotenuses

Write $F(x)=(x^3-x)/6$, with positive tetrahedral rows indexed by $x\ge2$, and $\tau(x)=x(x+1)/2$. The five-row score is $S=\sum F(1+d^+(v))$ over the five chosen vertices. For the two examples all five marks remain positive at all sixteen settings.

## Why the original transfer cannot lift literally

**PROVED.** Suppose two disjoint directed paths of length two are reversed, their four endpoints are marked, and the total cyclic-triple count is preserved. Write the old indices of the two receiving marks as $a,b$ and of the two donating marks as $c+1,d+1$. The two transit degrees remain fixed. Equality of triangle counts gives $a+b=c+d$, using the identity $\binom n3-\sum_v\binom{d_v}2$. The marked gain is $\tau(a)+\tau(b)-\tau(c)-\tau(d)=cd-ab$. For unit gain, $(a-c)(a-d)=1$. Thus $c=d$ and the full old list must be $(x,x+2,x+2,x+2)$ up to order, as in the known 233 and 1,631 witnesses. Even allowing an arbitrary fifth spectator of index $w$, neither
\[
 32768\quad\hbox{nor}\quad229379
\]
is $F(x)+3F(x+2)+F(w)$ for $x,w\ge1$. The finite test needs only values with each summand at most its target. [Earlier two-path construction](../prescribed_start_primegame_f1_20261203/README.md)

There is a stronger **FINITE-EXACT** obstruction for *any* four flips with five strictly positive marks. At either target, the lower and upper five-row diagrams can never preserve both the marked first moment and marked second moment. To reproduce, enumerate sorted positive quintuplets at $N$ and $N+1$. Retain equal first and equal second moments. The sum of positive coordinate increments between the sorted tuples must be at most four, since each flipped arc contributes at most one positive unit and sorted matching minimizes the total displacement. No candidates survive. This argument allows arbitrary incidences of the four arcs. Our solutions below preserve the first marked moment and the complete **global** degree multiset. The marked second moment changes by $-10$ at the prime and $+4$ at its septuple. [Enumeration and labelled checks](synchronized_check.py)

## A geometrical criterion that can be used in other hosts

**PROVED.** Suppose a host physically implements four disjoint adjacent-degree exchanges. In each exchange exactly one endpoint is marked. Let the old indices of its two increasing marks be $a,b$ and the old indices of its two decreasing marks be $c+1,d+1$. The spare index $w$ is fixed. Define
\[
       M(a,b)=a+b+1,\qquad D(a,b)=|a-b|,\qquad
       Q(a,b)=M(a,b)^2+D(a,b)^2 .
\]
Then the move gives a marked unit step **if and only if**
\[
                             Q(a,b)-Q(c,d)=4 .
\]
Indeed $\Delta F(x)=\tau(x)$ and $Q(a,b)=4(\tau(a)+\tau(b))+1$. The source must independently satisfy $2[F(a)+F(b)+F(c+1)+F(d+1)+F(w)]+1=h$. A core arc with ordinary response $h\to h+2$ is an additional graph obligation. Whenever that core arc exchanges adjacent degrees, the other three exchanges may be realized by disjoint adjacent transpositions in transitive prefix or suffix blocks at the required ranks. All sixteen intermediate tournaments then have the same full outdegree multiset. Each flank has a unique Hamiltonian path, so the core alone determines the ordinary count.

When $D>0$, $M,D$ have opposite parity, and $g=\gcd(M,D)$ is odd. Euclid's formula gives a primitive Pythagorean triple with hypotenuse $Q/g^2$. Conversely a choice of generators $M>D\ge0$ of opposite parity gives $a=(M-D-1)/2$, $b=(M+D-1)/2$. This retrieves the actual row positions whenever they meet the positivity and distinct-edge conditions. At $D=0$ the geometric identity persists with a degenerate triangle. The square scale $g^2$ must be retained when $g>1$.

| Host | Increasing indices $(a,b)$ | Decreases use $(c,d)$ | Upper square scale and primitive triple | Lower square scale and primitive triple |
|---|---|---|---|---|
| $65537$ | $10,32$ | $21,26$ | $1\,(1365,1892,2333)$ | $1\,(2279,480,2329)$ |
| $458759$ | $61,73$ | $53,79$ | $9\,(2009,360,2041)$ | $1\,(17013,6916,18365)$ |

Thus $2333-2329=4$ and $9\cdot2041-18365=4$. The first row is a pair of primitive hypotenuses four apart. The second illustrates exactly why a primitive-only equality would give the wrong answer.

**An infinite family of marked moves.** Start with $(M,D)=(43,22),(48,5)$ from the first row. Add $k(17,5)$ to both pairs, for any integer $k\ge0$. Their difference $(-5,17)$ is orthogonal to $(17,5)$, so their squared norms still differ by four. The increasing row indices are $10+6k,32+11k$. The two decreasing rows start at $22+6k,27+11k$. The four corresponding adjacent transpositions are disjoint at every such $k$. They can all be executed on a transitive chain, with an arbitrary available fifth mark. Both Pythagorean triples are primitive for every $k$ divisible by $3\cdot53\cdot5\cdot31$: the gcds divide respectively $|43\cdot5-22\cdot17|=159$ and $|48\cdot5-5\cdot17|=155$, and the vectors are primitive at zero. The geometry supplies infinitely many positive five-row unit steps. A synchronized ordinary prime height additionally needs the source equation and the ordinary arc response above.

## Physical size and labels

At the prime take the converse 16-site core below a 35-site transitive prefix. Core labels are $0,\ldots,15$ and an upstream vertex of global index $j$ is labelled $j-1$. The four initial arcs are $9\to8,\ 21\to20,\ 26\to25,\ 32\to31$. The five labels are $8,21,26,31,50$. They give
\[
 (10,22,27,32,51)\ \longrightarrow\ (11,21,26,33,51).
\]
At the septuple place the 16-site core above a 75-site transitive suffix. A suffix vertex of index $j$ is labelled $15+j$. The four arcs are $8\to12,\ 69\to68,\ 77\to76,\ 89\to88$. The marks are $60,69,76,88,8$. They give
\[
 (45,54,61,73,80)\ \longrightarrow\ (45,53,62,74,79).
\]
The four signed score contributions are respectively $(55,-231,-351,528)$ and $(-3160,-1431,1891,2701)$. Every proper subset misses the final marked score. Reversing the core arc alone already changes $H$ by two. The four reversals together are needed for the specified joint endpoint on these labelled hosts. These support claims refer to the displayed four arcs; absolute vertex minimality is open. The two hosts use the same arrangement of four disjoint exchanges. The two certified 16-vertex cores differ from the earlier core that connected $p$ to $7p$. [Source masks and cut sets](LIFTS.md) · [Earlier 16-vertex sector](../prescribed_start_primegame_f1_20261203/FERMAT.md)

Both examples can also be placed on the *same* labelled ground set with the same five marked labels and the same four unordered pairs of flip sites, if the source orientation is allowed to depend on the target. Add 40 upstream transitive vertices to the smaller host; then identify the four edges as a matching with one marked endpoint per edge and identify the spectator. Upstream padding does not change any recorded outdegree, path count or triangle count. The two sets of initial arcs need not have the same direction relative to the common marked endpoint, and the entropy decoders below are certified on the original hosts.

Use the [checker](synchronized_check.py) with the optional argument **--walks** for a second computation of both ordinary rungs by inclusion–exclusion over omitted vertices, independent of the rooted profile search and the subset path dynamic program.

## How far the rank criterion gets on other primes

**FINITE-EXACT.** For odd primes $p\le10^6$ ask for the two numerical moves at $N=(p-1)/2$ and $(7p-1)/2$. Require exactly five positive rows on both sides, allowing repeated values. First allow any five terms at $N,N+1$. Requiring both height pairs excludes exactly
\[
 3,5,7,11,13,17,19,23,29,31,37,41,43,61,67,73,79,107,113,313
\]
in this finite range. For example 6 has no representation by five positive tetrahedral numbers. This is a stricter budget than Pollock's “at most five.”

Next test the numerical effect of four disjoint arc flips, each exchanging two adjacent outdegrees. A flip with just one marked endpoint changes one positive index by one; a flip with two marked ends exchanges their two values and contributes zero to the multiset. Thus at most four of the five slots change by one. The balanced column asks specifically for two increases and two decreases. The final column allows every possible sign pattern and up to four active slots. Both columns count **primes passing the numerical condition at both heights**. A pass still requires a tournament realization and the correct Hamiltonian response.

| Prime limit | Odd primes after excluding $3,5,7,19$ | Two increases and two decreases | Any signs, at most four active |
|---:|---:|---:|---:|
| 1,000 | 163 | 21 | 108 |
| 10,000 | 1,224 | 275 | 1,027 |
| 100,000 | 9,587 | 2,807 | 8,713 |
| 1,000,000 | 78,493 | 25,801 | 73,980 |

For $p=999563$ the normalized prime start fails even the last column despite five positive representations existing at all four individual heights. At $p=999983$ the normalized septuple fails the balanced test and both targets pass the arbitrary-sign test. Thus the physically successful adjacent-degree method cannot extend to every large-looking prime even after the two forbidden ordinary counts have been removed. The evidence stops at the stated finite range. Overlapping flips and flips with nonadjacent endpoint degrees can implement other index changes.

For completeness of the sieve enumerate all pairs of triangular jumps $\tau(a)+\tau(b)$. For four active slots match a pair to another pair at distance one, or match a triple sum to a single jump at distance one. For three slots compare a pair to a single jump. At one or two active positive slots the minimum positive jump is three, and distinct triangular numbers with indices at least two are separated by at least three, so no unit is possible. Decreasing rows begin at index $j+1$ and increasing rows at $j$, where $j$ is the index of the jump. Add one or two free tetrahedral summands to fill the unused slots. The checker compares this procedure against direct signed edits of all five-row lists through 260 before scanning primes. [Exact prime sieve](prime_sieve.py)
