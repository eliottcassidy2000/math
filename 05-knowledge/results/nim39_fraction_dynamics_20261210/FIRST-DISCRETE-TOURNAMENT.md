# How many directed triangles first make a tournament topology discrete?

Let the vertex sets of the directed triangles of a tournament generate a topology as a subbasis. A vertex is open by itself exactly when its incident triangles intersect in that vertex, with the empty intersection interpreted as the whole space. Discreteness therefore measures how well triangles separate vertices. The [joint spectrum of triangles and strong components](TOURNAMENT-TOPOLOGY.md) gives the strong minimum without this separation requirement.

**PROVED.** In a strongly connected tournament of order $b>1$, the first triangle count at which the triangle topology can be discrete is
$$
\begin{array}{c|cccccc}
 b & 2,3,4&5&6&7&8&9\\ \hline
 \text{minimum}&\text{impossible}&5&8&11&12&14
\end{array}
\qquad m(b)=b+4\quad(b\ge10).
$$
Thus from order ten, requiring every individual vertex to be open costs exactly six triangles above the unrestricted strong minimum $b-2$. The maximum grows as $b^3/24$.

### Lower bound from the strong-component score inequalities

Every vertex needs at least two in-neighbors and two out-neighbors inside its component. With a unique neighbor on one side, all its triangles contain that neighbor. For increasing scores $d_1,\ldots,d_b$ in a strong component, each proper prefix of length $k$ has sum at least
$$
 L_k=\max\left(2k,\binom{k}{2}+1,\binom b2-(b-k)(b-3)\right).
$$
The three bounds use minimum score, an arc leaving every proper subset, and maximum score. Set $L_0=0,L_b=\binom b2$. At $b\ge10$ the sequence of successive differences is
$$
  (2,2,2,2,3,\;5,6,\ldots,b-6,\;b-4,b-3,b-3,b-3,b-3).
$$
The middle is empty at ten. Indeed $2k$ dominates up to $k=4$, the strict prefix bound dominates for $5\le k\le b-5$, and the terminal bound gives the reflected end. This vector majorizes every candidate in descending order. The triangle identity $c=\binom b3-\sum_i\binom{d_i}2$ and convexity now give $c\ge b+4$. Equivalently the unrestricted extremal strong sequence starts with $1,1,2,3,4$ and ends with its reflection. Replacing each end by the displayed bound costs three triangles.

For orders five through nine, convexity with $2\le d_i\le b-3$ alone suffices. The most spread sequences with the correct total are respectively $2^5$, $2^3 3^3$, $2^3 3 4^3$, $2^4 5^4$, and $2^4 4 6^4$, where exponents are multiplicities. Substitution gives the five lower bounds in the table.

### Extremizers and their separation witnesses

For $b\ge10$, take two five-vertex circular tournaments with forward steps one and two. Place $s=b-10$ ordered singletons between them, with every cross edge directed forward. Choose $a$ in the left group and $z$ in the right group. Reverse the successive arcs of the list $a,v_1,\ldots,v_s,z$. The two marked outer vertices each change score by one, in opposite directions, and every intervening vertex keeps its score. The resulting sorted scores equal the lower-bound vector. Its strict prefix bounds imply strong connectivity, since a terminal strong component would otherwise give a proper subset with no outgoing edge.

Within either five-vertex group, each vertex has two triangles meeting only at that vertex (at zero use $013$ and $024$). For an interior singleton use the three consecutive entries ending there and the three beginning there. Each such triple is cyclic because its two short arcs went backward and the long arc stayed forward. At $v_1$ replace the missing left triple by $v_1,a,a'$ with $a\to a'$ within the left group. At $v_s$ use the reflected construction with $z'\to z$ in the right group. At $s=1$ these two boundary witnesses serve the same vertex. This isolates every vertex.

For the five small orders, a string below gives the upper triangle of a labeled adjacency matrix in row order, with one meaning $i\to j$ for $i<j$. These explicit examples attain the matching lower bounds. The checker verifies strong connectivity and every singleton neighborhood directly.

| Order | Upper triangle |
|---:|---|
| 5 | 1100110111 |
| 6 | 110011110110111 |
| 7 | 111001111101111111101 |
| 8 | 1100111111011111111111100101 |
| 9 | 110101111111011111111111111100111101 |

### Dropping the strong connectivity assumption

**PROVED.** On $n>1$ vertices a discrete example exists exactly when $n\ge5$. Its minimum triangle count is $m(n)$ through order nine. For $n\ge10$ the exact unrestricted answer is
$$
 n+\begin{cases}0& n\equiv0\pmod5,\\2&n\equiv1\pmod5,\\4&n\equiv2,3,4\pmod5.\end{cases}
$$
A one-point space is discrete with zero triangles. In a larger discrete tournament every vertex lies on a triangle, all of whose vertices are in its strong component. Hence each block has size at least five and must be discrete internally. An ordered sum of such blocks works, so the minimum is the minimum of $\sum m(b)$ over partitions of $n$ into parts at least five. Only a five-block has zero excess $m(b)-b$, and only a six-block has positive excess below four. This gives the lower bounds by residue. For equality use fives, together with one block of size $6,7,8,14$ for residues $1,2,3,4$ as needed.

**FINITE-EXACT checks.** Run `python3 -B tournament_separation.py` here. It tests each short witness and the construction through 80, and independently minimizes the component sum through 200. The formulas for arbitrary order follow from the inequalities and constructions above.

### Which levels just above the minimum are holes?

**FINITE-EXACT.** In every order $5\le n\le16$ the strong discrete triangle counts fill $[m(n),M(n)]\cap\mathbb Z$ except for exactly three holes: $13$ at order eight, $16$ at nine, and $15$ at ten. At order ten the only smaller discrete disconnected level is $10$ (two five-blocks), so all of $11,12,13,15$ are absent globally. For instance at eight the signed scores are $\pm1,\pm3$; the score formula makes $c=13$ require seven scores of magnitude three and one of magnitude one, inconsistent with zero sum modulo three. At nine, $c=16$ would require $\sum(d_i-4)^2=28$ with $|d_i-4|\le2$, forcing seven entries of magnitude two and two zeros, again incompatible with zero sum. At ten a one-triangle increase from the majorizing vector would have to smooth a pair of scores differing by two: every nontrivial integer balancing transfer costs at least one triangle. Its score values $2,3,6,7$ contain no such pair. The general finite certificate enumerates every nondecreasing degree vector in $[2,n-3]$ with the correct total and strict proper-prefix cut bounds. These supply an upper set of counts. For every count in this set the checker constructs a tournament and directly verifies discreteness, strong connectivity and the triangle count. Run `python3 -B last_nondiscrete_tournament.py --discrete`. [Verifier](last_nondiscrete_tournament.py)

**PROVED.** For every $n\ge10$ the strong discrete spectrum contains the whole interval
$$
 [n+4,\ n+4+\lfloor(n-10)/3\rfloor]\cap\mathbb Z .
$$
Indeed, in the two five-block construction above, partition the interior singletons into consecutive triples, with at most two left over. In any chosen triple $i,i+1,i+2$ reverse its long arc. Its endpoints' degrees differed by two, so this increases the triangle count by one. Chosen long arcs have disjoint endpoints. Along the path let $p$ be the predecessor of $i$ and $q$ the successor of $i+2$, using the marked group vertices at the ends. The only old triangle lost is $\{i,i+1,i+2\}$. The new triangles $\{p,i,i+2\}$ and $\{i,i+2,q\}$ give the endpoints new witnesses on the opposite side from their surviving outer witnesses. The middle vertex retains its left and right witnesses. Each chosen triple has its own endpoints, and no three-set contains two changed arcs, so these certificates work simultaneously. Strong connectivity also persists: reversing a game that smooths two scores increases the lower prefix sums and preserves their strict cut bounds. Thus for every fixed excess $e\ge4$, the level $c=n+e$ occurs strongly for all $n\ge10+3(e-4)$.

**PROVED.** Globally, for $n\ge5$, the exact first six excesses $e=c-n$ obey the following rules. Excess $0$ occurs precisely when $5\mid n$. Excesses $1$ and $3$ never occur. Excess $2$ occurs precisely at $n\equiv1\pmod5$. Excess $4$ occurs precisely at $n=7,8$ and $n\ge10$. Excess $5$ occurs precisely at $n=7,9$ and $n\ge11$. To see this, excess adds across strong blocks. Only a five-block has excess zero, only a six-block can contribute two, and no block contributes one or three. The strong minima supply excess four, the interval just proved supplies five from order thirteen, and the finite certificates settle the remaining orders. The first and last discrete/nondiscrete levels therefore do not generally describe the whole spectrum. [Last nondiscrete levels](LAST-NONDISCRETE-TOURNAMENT.md)
