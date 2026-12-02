# Eight is the sharp planar order for a tournament split

**PROVED with a finite exact classification.** The largest tournament whose split admits an injective planar unit-distance realization has eight vertices. Among the 6,880 tournament isomorphism classes of order eight, exactly six admit such a realization. Exactly four admit a realization with no additional unit distances.

For a tournament on labels $0,\ldots,n-1$, place $2n$ distinct plane sites $X_i,Y_i$ and require $|X_i-Y_j|=1$ for every arc $i\to j$. Call this a *weak* realization. An *exact* realization additionally requires every other pair of sites, including same-shore pairs, to have distance different from one. Geometric edge crossings are allowed. The count identifies tournaments under simultaneous relabeling of both shores and counts a nonisomorphic dual separately. Every split is bipartite, so the order bound by itself gives no new lower bound for the ordinary plane chromatic number.

![A planar drawing of the sixteen sites of class 3300 beside its eight-by-eight tournament incidence matrix. Three highlighted unit segments share source X0.](split-eight.png)

*Class 3300 at the sharp order.* The plane drawing uses the certified realization below, with both coordinate axes drawn at the same scale. The highlighted segments join $X_0$ to $Y_1,Y_2,Y_3$, the three marked columns in the first row of the matrix.

| Zero-based row in the order-eight corpus | Dual row | Planar outcome |
|---:|---:|---|
| 3279 | 6557 | Exact realization for both |
| 3300 | 4940 | Exact realization for both |
| 3299 | 4939 | Weak realization for both, extra unit distances forced |
| 5936 | 5936 | Forced extra unit edges yield three common neighbors |
| All other 6,873 | | Three common neighbors or two coincident sites |

## Why nine sites per shore are impossible

Two distinct unit circles meet in at most two points. If $X_i,X_j$ have the two common neighbors $Y_a,Y_b$, their perpendicular bisector passes through both intersection points and their chord midpoint equals the midpoint of the centers. Thus

$$X_i+X_j=Y_a+Y_b.$$

The same argument bounds codegrees on both shores. Apply these tests to all order-eight tournaments. After rejecting a codegree at least three, encode every displayed midpoint identity as an integer row with entries $1,1,-1,-1$. Anchor $X_0=0$ and form the matrix $P$ whose columns are a rational nullspace basis. If $P$ has $k$ columns, every possible placement relative to $X_0$ has the form $PU$ for a $k\times2$ real matrix $U$. Equal rows force a site collision for every $U$.

**FINITE-EXACT.** Of 6,880 inputs, 30 pass the codegree test and seven pass the midpoint test. Every realizable order-nine tournament restricts to a realizable order-eight tournament by deleting one matched pair $X_i,Y_i$. Extend each of the seven by all $2^8$ orientations of its eight new arcs. Of these 1,792 presentations, eight pass the codegree test and every one forces a site collision. Deletion rules out all greater orders as well. The input is the repository's [order-eight class list](../../../session212/cycle-spectrum/tournaments8.txt), reproducible by successive exhaustive extensions and [exact canonicalization](../../../session212/cycle-spectrum/generate_classes.py). The result uses both the split distance and the common tournament labeling across vertex deletions.

## Which survivors actually fit?

For an edge difference $v=P_i-P_{8+j}$ the remaining equation is $vGv^{\mathsf T}=1$, where $G=UU^{\mathsf T}$. It is linear in the entries of the symmetric matrix $G$. A nonedge whose augmented coefficient row belongs to the row span of the edge equations necessarily has length one in every weak realization. Exact rational elimination gives the following forced pairs, listing $(i,j)$ for $X_i,Y_j$.

| Class | Forced nontarget incidences from this linear test |
|---:|---|
| 3299 | $(1,5),(2,6),(3,4)$ |
| 4939 | $(0,6),(1,7),(2,5)$ |
| 5936 | $(0,5),(3,0),(5,6)$ |

Adding the forced incidences in class 5936 creates a pair with three common neighbors. Class 3299, on the other hand, embeds in the graph of the four-cube. The four-bit integer addresses of its sites in order $X_0,\ldots,X_7,Y_0,\ldots,Y_7$ are

$$0,10,12,9,6,5,3,15,\quad 7,1,2,4,11,14,13,8.$$

Every arc changes exactly one bit. Map an address to the sum of the planar unit vectors corresponding to its set bits. Choose the four vectors successively, avoiding coincidences among subset sums. At each stage each possible new coincidence excludes at most one direction. This realizes every prescribed edge with all 16 sites distinct. Interchanging shores realizes the dual.

For the two positive representatives 3279 and 3300, the midpoint coordinates give respectively six and eight free plane vectors. The 28 edge equations reduce, after identifying differences up to sign, to respectively nine and thirteen quadratics

$$F_v(z)=\Big\|\sum_i v_i z_i\Big\|^2-1=0,\qquad z_i\in\mathbb R^2.$$

The [replay](split_limit_replay.py) supplies two integer lists for each representative. One gives a rational center $c$ with denominator $10^{10}$. The other selects as many scalar variables as there are equations. Freeze the remaining variables at their center values and write $M$ for the inverse of the resulting square Jacobian at $c$. In both cases exact rational arithmetic gives

$$\|M\|_\infty<7,\qquad \|F(c)\|_\infty<10^{-9},\qquad
\max_v 4\Big(\sum_i |v_i|\Big)^2\le100.$$

The last term bounds the sum of all absolute Hessian entries in each scalar equation. On the closed sup-norm cube of radius $\rho=10^{-6}$ about $c$, the map $z\mapsto z-MF(z)$ therefore has Lipschitz constant at most $700\rho$. Its displacement at the center is less than $7\cdot10^{-9}$. The map preserves the cube and contracts it, so a fixed point exists and satisfies every unit equation.

For each of the 120 site pairs, let $(x,y)$ be its displacement at the center and $w$ the corresponding row difference in $P$. Each component changes by at most $d=\rho\sum_i |w_i|$. The squared-distance error is at most $2d(|x|+|y|)+2d^2$. At either certified solution every squared distance exceeds $1/200$, and every nonedge squared distance differs from one by more than $1/40$. Thus both realizations are injective and exact. The verified dual permutations give the remaining two exact classes.

## Reproduction

From the repository root, run the following with Python 3 and SymPy. The replay verifies the input SHA-256, enumerates extensions, checks rational row spans and dual permutations, and verifies both contraction certificates. It uses no numerical solver.

```sh
python3 -B 05-knowledge/results/prime_clocks_plane_tournaments_20261201/split_limit_replay.py
```
