# The 7-free reroute: synchronized witnesses and the torus inside the fourth-power lift

**Proved and finite-exact, 2026-12-01.** This reduces the remaining absolute-value questions to two prime targets and supplies an exact simultaneous construction on an infinite family. It does not prove that every odd prime other than 7 is a tournament count. Here a count means the number of directed Hamiltonian paths, not the number of their automorphism orbits. [Chan–Pak, §6.5](https://arxiv.org/abs/2308.10214).

## 1. Exact prime reduction

If $U\Rightarrow V$ is the ordered join, every spanning path traverses all of $U$ first and all of $V$ last, so $H(U\Rightarrow V)=H(U)H(V)$.

* Every odd integer coprime to 7 is realized **iff** every odd prime other than 7 is realized. In particular, if this first goal fails, its smallest counterexample is a prime, not a composite.
* There are explicit witnesses for $35,49,63,343$ (below). Thus every pure power $7^e$ with $e\ge2$ is realized: write $e=2a+3b$. If $w$ is realized, so is $7^ew$ for every such $e$.
* Assuming the first goal, the only additional prime targets needed are $7p$ for primes $p\ge11$. Indeed, write $n=7w$ with $(w,7)=1$. A factor 5 of $w$ is handled by 35, a factor 9 by 63. Any prime $p\ge11$ dividing $w$ can instead use $7p$, followed by $w/p$. The leftover cases $w=1,3$ are exactly the known gaps. Without assuming the first goal, each such ordered join still works whenever its actual remaining factor is realized.

So the paired target for each $p\ge11$ is $(p,7p)$. The progression $7,21,63,\ldots$ has no further gaps because 63 can be followed by arbitrary copies of the directed triangle. This does **not** propagate horizontally from the powers of 3 to arbitrary $w$.

## 2. A marked vertex that scales both targets together

Replace a marked vertex $v$ by a transitive chain of $m\ge1$ vertices with identical external neighbors. If $v$ has exactly one outneighbor (or one inneighbor), a Hamiltonian path can visit the chain in at most two runs: each nonfinal run needs a distinct original outneighbor immediately afterward (or use the reversed argument). Collapse its one or two runs to placeholders. A one-run skeleton has one realization; for two ordered runs one freely chooses a nonempty proper subset of the $m$ slots for the first run, with each run internally sorted. Therefore
$$H_m=H_1+(2^m-2)B,\qquad B=(H_2-H_1)/2.$$
In particular, matching $H_1,H_2$ in ratio 7 is sufficient, not just experimental agreement at two chain lengths.

Use vertex labels starting at zero. Unlisted arcs point from the smaller label to the larger; each pair listed below is an actual backward arc.

| Marked seed | Backward arcs | Mark | $H_1$ | $H_2$ | $B$ |
|---|---|---:|---:|---:|---:|
| 5 vertices | $2\to0,\ 3\to1,\ 4\to0$ | 2, one inneighbor | 13 | 25 | 6 |
| 7 vertices | $2\to0,\ 3\to1,\ 4\to0,\ 4\to2,\ 6\to0,\ 6\to1$ | 5, one outneighbor | 91 | 175 | 42 |

Thus for **every** $m\ge1$, we get tournaments on $m+4$ and $m+6$ vertices of counts
$$n_m=6\cdot2^m+1,\qquad 7n_m=42\cdot2^m+7.$$
The first three pairs are $(13,91),(25,175),(49,343)$. The last proves the two exponent generators in §1 using the same marked construction. A finite scan of all fixed-path boards up to seven vertices, retaining marks of in- or outdegree 1 and positive $B$, finds 238 distinct $(H_1,B)$ and just one ratio-seven pair: the one displayed. This census is specific to the marked-degree restriction.

For the other seeds, a seven-vertex board with backward arcs $2\to0,3\to0,3\to1,5\to0,6\to0$ has 35 paths. An eight-vertex board with backward arcs $3\to0,4\to0,7\to0$ has 63 paths. These counts and the four marked base counts use the exact endpoint recurrence $D(S,j)=\sum_{i\in S-\{j\}}D(S-\{j\},i)[i\to j]$ from singleton value 1. Run the accompanying replay.

## 3. All 7-adic precisions, with an actual companion

There is no congruence obstruction even if one demands a synchronized witness for multiplication by seven. Put $m=j+3u$, with $j=1,2,3$ and $u\ge0$. The three branches occupy residues $6,4,0$ mod 7 respectively. For any $r\ge1$, adding $7^{r-1}$ to $u$ changes $n_m$ by a quantity of valuation exactly $r$, since $8=1+7$ and $v_7(8^{7^{r-1}}-1)=r$. The latter follows by binomial expansion at each powering by 7. Consequently each branch fills its entire residue ball: as $u$ ranges over $0,\ldots,7^{r-1}-1$, it gives all lifts of the displayed residue to mod $7^r$, each once.

Take the $j=3$ branch for targets divisible by 7. For a unit target, use $j=1$ and multiply both counts by one of $1,9,3,11,5,13$, a witnessed unit in each nonzero residue class mod 7. For the small additional witnesses, 3 is the directed triangle, 9 its ordered square, and 5 and 11 are fixed-path masks 2 at size 4 and 6 at size 5 in the replay convention. This proves: for each $a\bmod7^r$, a *positive odd* $n\equiv a$ has both $n$ and $7n$ realized. Also every consecutive valuation pair $(v_7(n),v_7(7n))=(e,e+1)$ occurs. This proves local surjectivity, not an exact inverse for a prescribed integer: each fixed doubling family supplies only $O(\log X)$ candidates up to $X$, and composing by ordered joins cannot produce new prime counts unless a factor is already that prime.

## 4. The fourth-power lift is a thickened torus; it also contains a genuine cover

Inherit the [fourth-power contact graph](../zsigmondy_quartic_tetrahedral_63_20261201/README.md) on $N=7\cdot3^k$ residues, $k\ge1$. The arcs have differences $1,2,4\bmod7$ and $1\bmod3$. Set $t=3^{k-1}$. The underlying graph (forgetting directions) is the independent $t$-fold blowup of the 21-site graph. Consider its **flag complex**: a simplex is a pairwise adjacent set. All edges join distinct mod-3 colors, and every triangle is a directed triangle before directions are forgotten.

At $N=21$ the directed steps are exactly $1,4,-5$. Use the planar triangular tiling with directed steps $e_1,e_2,-e_1-e_2$ on $\mathbb Z^2$. The projection $(u,v)\mapsto u+4v\bmod N$ sends these steps to $1,4,-5$ at every level; all three stay fourth-power contacts. Its kernel $L_N$ is a full lattice of index $N$. The quotient triangulation is the flag complex of this three-step subgraph: the six signed differences are distinct, and the only triples of directed steps summing to zero mod $N$ are permutations of $(1,4,-5)$, because all possible sums lie between $-15$ and 12 and the only zero sum uses each step once. The quotient is therefore a torus; for example $L_N$ is generated by $(N,0),(-4,1)$. Reduction at the next level gives the actual 3-sheeted torus cover from the subgraph, with kernel inclusion of index three.

The full lift is not that cover. Its flag complex $X_t$ has
$$(f_0,f_1,f_2)=(21t,63t^2,42t^3),\quad
X_t\simeq\mathbb T^2\ \vee\ \bigvee^{42t^3-63t^2+21t}S^2.$$
To prove the latter, duplicate one vertex at a time. A new copy attaches the cone on its link, which is a partially inflated hexagon graph, hence connected (every original slot is present). The link inclusion is nullhomotopic because its old copy already cones it off. Attaching its cone by a nullhomotopic inclusion wedges on the suspension of the link, a bouquet of 2-spheres. Start at the torus and use the face numbers to count the spheres. In particular the 63-site full graph has $b_2=631$, including one torus class and 630 extra sphere classes, while its spanning torus subgraph has $b_2=1$. The number 631 is also both centered triangular and centered hexagonal in the [earlier Pell calculation](../hexagon_twelve_nineteen_20261201/README.md); that numerical identity does not prove a count construction.

Thus the same repeated factor 3 distinguishes two topological operations: taking a cover refines positions without changing the Betti numbers, while filling every inter-fibre contact keeps the fundamental group but creates a cubic number of 2-dimensional classes. Neither topology forces count 63. In fact even the sparse spanning torus contains disjoint directed triangles $(3i,3i+1,3i+5)$ mod $N$, covering all vertices because their three positions have different residue colors. Every tournament completion has at least $3^{N/3}$ paths by the [odd-cycle packing formula](https://arxiv.org/abs/2307.05569), already far above 63 at $N=63$. The new exact count route instead keeps the number of chain runs bounded and controls two integer coefficients. The unresolved task is varying the marked cores or gluing rule to make those coefficients depend constructively on an arbitrary prime target.
