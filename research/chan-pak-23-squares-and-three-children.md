# A common exit for the three routes at 23, and the asymmetric 8–9 finish

**PROVED, with a finite base case.** In the graph on positive integers joining distinct labels of square sum, there is an infinite induced chain of blocks. Every prefix of $k\ge1$ complete blocks has the following two possible finishes.

* Omit the last exit. The remaining $24k-1$ vertices have exactly $3^k$ undirected Hamilton paths. Every path has a unique extension across the next exit and then three choices in the next block, giving a rooted ternary tree of paths.
* Keep the exit and attach a fresh 15-vertex block. The resulting $24k+15$ vertices have exactly $3^k$ undirected Hamilton paths **with a common pair of endpoints**. The terminal block enters at a scaled 8 and ends at a scaled 9.

These are induced graphs on sparse integer labels. The theorem counts all spanning paths on those sets. It does not concern arbitrary consecutive prefixes.

## The least square scale

Let $Q_n$ be the graph on $1,\ldots,n$. The [23-vertex theta calculation](../05-knowledge/results/square_sum_23_theta_nested_f1_projective_gate_20261208.md) gives three Hamilton paths from the leaf 18, ending once each at $2,9,22$. Also $Q_{15}$ has the unique path with endpoints 8 and 9. A simultaneous exit from the three endpoints exists at square scale $12^2$,

$$
553+144(2,9,22)=(29^2,43^2,61^2).
$$

No other $144j$ for $1\le j\le23$ meets 553. Moreover 12 is the least positive integer scale root $s$ allowing a common positive integral neighbor of $s^2(2,9,22)$. Indeed if the first two roots are $a,b$, loop over divisors $d=b-a$ of $7s^2$ up to $\sqrt7s$. Set $a=(7s^2/d-d)/2$, retain positive integral $a$ with $x=a^2-2s^2>0$, and test $x+22s^2$ for squareness. For $s\le12$ the only pair $(s,x)$ is $(12,553)$.

Put $B=144[1,23]\cup\{553\}$, with $144[1,23]$ denoting the multiples $144j$. Use entry $E=2592=144\cdot18$ and exit $H=553$. Requiring the exit as last vertex gives exactly three paths through $B$. Without that condition there are **twelve** from $E$. Thus a physical edge to the next block is essential. Once supplied, each exit is a vertex of degree four with three incoming options and one compulsory onward neighbor.

## Joining blocks without accidental contacts

Take $B$ first. Suppose the last block has scale $h^2$ and exit $h^2H$, and let $X$ be all labels already used divided by $h^2$. Earlier scales will be smaller by factors of more than 10 in their square roots, so all earlier normalized labels are below $3312/100$.

Write
$$
a_n+b_n\sqrt E=(205+4\sqrt E)(19601+385\sqrt E)^n.
$$
The second factor has norm one and $a_n^2-E b_n^2=H$. Append $h^2 b_n^2 B$. The required bridge exists since $h^2(H+b_n^2 E)=(ha_n)^2$. The small solution $b_0=4$ overlaps labels and adds many unwanted edges. The first clean one for the initial block is $b_1=157329$.

For **any** finite prefix, a density-one set of indices $n$ adds no other cross-edge. To prove this, fix $x\in X$, $y\in B$ and consider
$$
z_n^2=x+y b_n^2,\qquad z_n\in h^{-1}\mathbb Z_{>0}.
$$
If $y/E=r^2$ for rational $r$, then $z_n-r a_n$ tends to zero along any infinite set of solutions. Both terms lie on a fixed rational grid, so infinitely many solutions require $x=r^2H$. The only such $y$ are $144j$ for $j=2,8,18$. The corresponding $x$ are $H/9,4H/9,H$, and only the last is present. This is the intended bridge.

If $y/E$ is not a rational square, put $\lambda=19601+385\sqrt E$. For any fixed gap $d>0$, two solutions at indices $n,n+d$ give a determinant
$$
z_{n+d}b_n-z_nb_{n+d}
\ \longrightarrow\ 
\frac{x}{2\sqrt y}(\lambda^{-d}-\lambda^d)
$$
as $n$ tends to infinity through such pairs. This follows by expanding $z_n=\sqrt y\, b_n+x/(2\sqrt y\, b_n)+O(b_n^{-3})$. The left side lies on $h^{-1}\mathbb Z$, but the limit is irrational since $\lambda^d-\lambda^{-d}$ is a nonzero rational multiple of $\sqrt E$. Thus each fixed gap occurs only finitely often. The bad indices have gaps tending to infinity, hence density zero. A finite union still has density zero. Choosing a clean index with $b_n>10$ makes the labels disjoint and proves the induction.

The useful invariant here is the determinant along two separated Pell indices. Testing a single Pell identity alone only establishes the intended edge.

## Why the 8 and 9 finishes differ

Use $C=144[1,15]$ as the last block. On even indices $n$, $b_n$ is even and $q_n=3b_n/2$ is integral. The identity
$$
144\cdot8\,q_n^2=144\cdot18\,b_n^2
$$
gives the desired contact with $h^2q_n^2 C$. In the preceding determinant argument replace $y$ by $9y/4$. The rational-square exceptions now correspond to $j=2,8$ and require $x=H/4,H$, respectively. Again only the intended one occurs. Clean even indices are therefore available at every stage.

Conversely, an integer enlargement of the last scale by $q>1$ cannot attach this block at 9. It would require $(a-36q)(a+36q)=553=7\cdot79$. The two factor pairs give $q=23/3$ or $1$. This asymmetry is for the specified integer enlargement.

All cross-edges are bridges. The initial 18 is a leaf, so orient from it. Each completed block must run from entry to exit. Deleting the exit from such a route gives exactly one of the three original paths, and appending it reverses that deletion uniquely. The incomplete final block gives the same three options, while $C$ gives one. This proves both counts and the parent map by prefix restriction.

## Scope for Chan–Pak

An ordinal sum of $k$ directed triangles also realizes the $3^k$ words by choosing a starting vertex in each triangle. Name its three vertices by $2,9,22$ to obtain a bijection preserving the ordered choices and prefix deletion. It forgets the undirected edges and the square labels. In either grammar the forced joins multiply counts. They cannot produce primes greater than three or $7p$ by themselves. An additive correction needs to release a compulsory join while retaining control of which extra paths then become legal.

**FINITE-EXACT.** Run the [integer replay](../04-computation/experiments/chan_pak_23_squares.py) with Python 3. It checks the least-scale search, the small endpoint counts by exhaustive path extension, all cross-edges through eight attachment stages and both capped counts for $k=1,2$. The proof does not assume a fixed Pell index stays clean forever.
