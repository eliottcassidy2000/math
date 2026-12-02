# The first literal Fermat hits from either side

**FINITE-EXACT.** On the $q=65537$ clock of the $-17$ cycle, a single arc reversal on consecutive circuit samples first reaches $65537$ at window length **17**. The first strict subtraction to $65537$ occurs at length **18**. The upper boards use only the sampled sites. No single reversal on a literal window of at most 20 samples reaches $458759=7\cdot65537$.

| Window | Displacement | Chronological arc reversed | Original height | Paths lost | Paths gained | Final height |
|---:|---:|---|---:|---:|---:|---:|
| 17 | 219 | $8\to6$ | 49,151 | 8,192 | 24,578 | **65,537** |
| 18 | 4,737 | $9\to16$ | 98,303 | 32,767 | 1 | **65,537** |

At order 17 the edited board leaves the circular class. At order 18 it remains circular and is isomorphic up to converse to the unedited literal window at $d=6340$. Scanning all 65,536 nonzero displacements finds zero copies of the edited order-18 board with the original chronological labels. The distinction matters for interpreting the geometric intervention as an operation on a sampled tournament.

The clock has multiplier $61090$. Up to the common translation $-17$, sample $j$ has residue $d\,61090^j\bmod65537$. The half-circle test orients $i\to j$ when the positive displacement of $j$ from $i$ is at most 32768. The positive starts for the two rows are $32659\cdot2^{177}-17$ and $10255\cdot2^{188}-17$. The former follows 16 complete seven-step circuits and the latter follows 17. For each circuit the exponent of two in the shadow word sums to 11. Starting with these integer multiples of the sufficient power of two guarantees the specified valuations at every step. [Shadow congruence and positive trajectory construction](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md)

## Two infinite families with the same target

**PROVED.** Write $C(X,Y,Z)$ for the cyclically oriented join of three transitive blocks. With $|X|=m$, $|Y|=2$, $|Z|=1$, its height is $3\cdot2^m-1$. A Hamiltonian path can have one or two nonempty runs in each of $X,Y$ and exactly one in $Z$. One run in each contributes three possible starting blocks. When only $X$ has an extra run its two ordered nonempty parts contribute $2^m-2$ ways. When only $Y$ does, it contributes two. An extra run in both contributes $2(2^m-2)$ ways. In each of the last three cases the allowed succession of the runs determines their order uniquely.

There are two physical edits, in the indicated choices of cyclic orientation.

- **Downward for $m\ge2$.** Take $X\to Y\to Z\to X$. Reverse the edge from the source of $Y$ to $Z$. This source becomes the last element of $X$ in a new cyclic join with block sizes $(m+1,1,1)$. The same run count gives $2^{m+1}+1$, and the switch loses $2^m-1$ paths and gains one.
- **Upward.** Take $Y\to X\to Z\to Y$, with $m\ge3$. Reverse the edge from the source of $Y$ to the second element of $X$. The new height is $2^{m+2}+1$. The switch loses $2^{m-1}$ paths and gains $3\cdot2^{m-1}+2$.

Consequently for every $k\ge5$, circular tournaments admit an increasing intervention to $2^k+1$ on $k+1$ vertices and a decreasing one on $k+2$ vertices. The order claims in this general statement give constructions. Minimality on the fixed clock was computed for $k=16$.

Here is a finite coefficient proof for the upward formula and both exact path exchanges. In the upward case retain the first two sites of $X$, both sites of $Y$ and $Z$ as five exceptional sites. The other $b=m-2$ sites make one transitive module. In the downward case use $Y\cup Z$ as the three exceptional sites and let $b=m$. Order the exceptional sites in every possible way. Each ordinary site must choose a gap between them or at an end. A gap accepts all of the transitive module precisely when the left endpoint, if present, beats the module and the module beats the right endpoint, if present. A gap is compulsory when its two exceptional endpoints have their direct arc backward. If any compulsory gap is ineligible this order contributes zero.

For each subset $J$ of compulsory gaps, exclude those gaps and give this term sign $(-1)^{|J|}$. With $r$ eligible gaps still available the contribution is $r^b$, since the sites assigned to a gap have exactly one admissible increasing order. To count lost or gained paths, require the marked exceptional vertices to be consecutive in the specified order and forbid their intervening gap. Summing over at most $5!=120$ orders gives the following coefficients of $0^b,1^b,2^b$. All higher coefficients vanish. Here $b\ge1$.

| Arrangement | Original | Edited | Lost | Gained |
|---|---|---|---|---|
| Upward, $b=m-2$ | $(0,-1,12)$ | $(-2,1,16)$ | $(0,0,2)$ | $(-2,2,6)$ |
| Downward, $b=m$ | $(-1,-1,3)$ | $(0,1,2)$ | $(0,-1,1)$ | $(1,1,0)$ |

The gap coefficients and the literal board heights are checked independently. In the increasing example, $Y=(8,13)$, $Z=(11)$ and $X$ starts $(7,6)$. In the decreasing example, $Y=(9,1)$ and $Z=(16)$. Since the increasing change edits a non-neighbor in its projective circle, its output has a forbidden induced four-site configuration. [Single-reversal geometry](DIRECT.md)

## Complete finite search and its scope

Up to relabeling and taking the converse, a circular board is encoded by its odd subset of marked edges on the projective $n$-cycle. On the clock, sort the sites by their doubled residues $2d\,61090^j\bmod q$ and record the lift bit according to which half of the ordinary circle contains the site. Mark a consecutive pair when its lift bits differ, with the rule complemented on the wraparound edge. Minimize this binary word over all rotations and reflections. Relabeling maps edited pairs bijectively and converse preserves every directed Hamiltonian height. Thus taking all pairs of one actual chronological representative per word is exhaustive. Negating $d$ gives the converse, so displacements $1,\ldots,32768$ cover every possible outcome. [Signed-circle representation](../fermat_signed_collatz_triangle_probe_20261202/ROUND.md)

| $n$ | Literal types | All odd bracelet types | Representative pairs tested in the full census | Edited hits $65537$ | Edited hits $458759$ |
|---:|---:|---:|---:|---:|---:|
| 7 | 9 | 9 | 189 | 0 | 0 |
| 8 | 12 | 12 | 336 | 0 | 0 |
| 9 | 23 | 23 | 828 | 0 | 0 |
| 10 | 34 | 34 | 1,530 | 0 | 0 |
| 11 | 63 | 63 | 3,465 | 0 | 0 |
| 12 | 102 | 102 | 6,732 | 0 | 0 |
| 13 | 190 | 190 | 14,820 | 0 | 0 |
| 14 | 325 | 325 | 29,575 | 0 | 0 |
| 15 | 612 | 612 | 64,260 | 0 | 0 |
| 16 | 1,088 | 1,088 | 130,560 | 0 | 0 |
| 17 | 2,055 | 2,056 | 279,480 | 1 increase | 0 |

All circular types occur through order 16, so the exclusion there also holds at every half-circle sampling clock. Orders through six satisfy the elementary bound $H\le6!$. The order-17 table covers the literal fixed clock and omits one abstract bracelet. No baseline in the displayed search has either target.

For the unrestricted census at orders 7–17, subset DP computes $E_i(S)$, the paths on $S$ ending at $i$, and $S_j(R)$, the paths on $R$ starting at $j$. Summing $E_i(S)S_j(S^c)$ over complementary sides gives the multiplicity for a forced consecutive pair. Removing the old multiplicity and adding the reversed multiplicity gives the new height. The sum of the old-arc multiplicities is checked against $(n-1)H$ for every representative. Each target hit is verified again by rebuilding the edited adjacency and running the Hamiltonian DP directly.

The order-18–20 census uses the following exact exclusion. Any fixed Hamiltonian path of an induced subtournament extends over a new site by insertion. If neither end accepts the site, the sequence of comparisons along the path must change from an admissible predecessor to an admissible successor. Deleting the inserted site recovers the original path, proving monotonicity of $H$ under induced inclusion. If $H(T-i)>458759$, no flip incident with $i$ can give a target at most $458759$. When fewer than two single-site deletions have height at most the bound, the entire board can be skipped. Deleting a site from its circular representation merges the two adjacent mark bits by XOR. This gives a recursive cached lower bound by induced inclusion, with unresolved deletion heights calculated by ordinary DP. At order 17 this route reproduces the full-pair census independently.

| $n$ | Literal types | Types surviving the deletion bound | $65537$ hit addresses | Of these strictly downward | $458759$ hit addresses |
|---:|---:|---:|---:|---:|---:|
| 17 | 2,055 | 58 | 1 | 0 | 0 |
| 18 | 3,765 | 65 | 17 | 1 | 0 |
| 19 | 6,976 | 70 | 5 | 3 | 0 |
| 20 | 11,812 | 67 | 3 | 0 | 0 |

The separate long-window test selected every realized bracelet having at most four sites outside its largest run of identical lifts, merging across the cut according to the wrap convention. Such a run forms a transitive module. For orders 21 through 30 the numbers of selected types were $2,2,2,1,1,0,0,0,0,0$. None has a reversal to $458759$. To test a reversal, move its two endpoints to the exceptional set. Each gap between exceptional sites now accepts an interval of the remaining ordered chain. Assign its sites independently to the permitted gaps with the same inclusion-exclusion. For $k$ original exceptions this takes at most $(k+2)!\,2^{k+1}O((k+3)n)$ operations per edited pair.

One pruning rule in this last search also follows from induced inclusion. If a nontransitive circular board has a transitive module of size at least 20, collapsing this module to a site gives a nontransitive locally transitive tournament. This quotient is strong, since across two unequal strong components any cyclic triangle in one and site in the other would be forbidden. Every vertex of a strong tournament lies in a cyclic triangle, as follows by taking a shortest directed cycle through it. Consequently each deletion inside the module still contains a cyclic three-block join of sizes at least $(19,1,1)$, of height at least $2^{19}+1$. Such a deleted site cannot be an endpoint for either target. The selected-template search is a bounded additional check beyond length 20.

Build and run the [C++17 replay for Clang or GCC](window_check.cpp) from this directory.

~~~sh
c++ -O3 -std=c++17 window_check.cpp -o /tmp/shadow-window-check
/tmp/shadow-window-check strict
/tmp/shadow-window-check 7 17
/tmp/shadow-window-check filtered 17 20
/tmp/shadow-window-check sparse 7 8 4
/tmp/shadow-window-check sparse 18 30 4
~~~

The following Python calculation independently follows each positive trajectory using exact integer arithmetic.

~~~python
q = 65537
for n, d, multiplier in [(17, 219, 32659), (18, 4737, 10255), (18, 6340, 35903)]:
    x = multiplier * 2**(11*(n-1)+1) - 17
    for j in range(n):
        assert (x+17) % q == d*pow(61090,j,q) % q
        if j+1 < n:
            for _ in range(7):
                y = 3*x+1
                x = y // (y & -y)
~~~
