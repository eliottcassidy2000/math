# The line counts forced by strong components

**PROVED.** At every order $n\ge3$ the total number of merged nodes determines the order, and hence the exact tiling and line totals. Moreover, the total tiling counts at smaller orders alone determine how many blue and black lines meet a decomposable tournament. The coloring preserves enough of the component order to give separate recursions for the two counts.

## Recovering the order

Every tournament has a unique ordered sequence of strongly connected components. Converse reverses the sequence and takes each component to its converse. For a nontransitive tournament write this sequence as $\mathbf{1}^{\ell}W\mathbf{1}^r$, with both ends of $W$ nonsingletons. Here $\mathbf{1}$ is a singleton strong component. On a merged class, attach a new singleton on the end with the longer singleton run. For a tie choose one of the two possible extensions by any fixed canonical representative. Extend the transitive class to the transitive class. On the image one recovers the merged input by removing a singleton from its uniquely longer end, or simply reducing the order of a transitive class. This is an injection from order $n$ to $n+1$. It misses every strongly connected tournament on $n+1\ge3$ sites. For example replace one site of a directed triangle by a transitive block of size $n-1$. Hence the merged count increases strictly for $n\ge2$. For ordinary nodes, adjoining a source gives the analogous injection directly.

## Peeling the outer components of a blue tiling

Let $A_n$ be the total number of fixed-spine tilings and $F_n$ the number fixed by positional reflection. Use $A_0=F_0=1$, and for $n\ge1$ use $A_n=2^{\binom{n-1}{2}}$ and $F_n=2^{\lfloor(n-1)^2/4\rfloor}$. Let $a_n$ count strongly connected tilings, with $a_1=1$. Each directed Hamiltonian path visits the strong components consecutively in their unique order. The bits between them are forced. Removing the first component of a decomposable tiling gives
$$
a_n=A_n-\sum_{k=1}^{n-1}a_k A_{n-k}.
$$
For a blue tiling, the final strong component is the reflected converse of the first. If it has more than one component, freely choose its first strong tiling on $k$ sites; the final one is forced. The intervening $n-2k$ sites support an arbitrary blue tiling. Conversely, every such choice gives a distinct blue tiling. Thus the numbers of decomposable tilings in total and in blue are exactly
$$
D_n=A_n-a_n,\qquad D_n^{\rm blue}=\sum_{k=1}^{\lfloor n/2\rfloor} a_k F_{n-2k}.
$$
For $k=1$ this is precisely the operation of adding a source and a sink simultaneously. Its iteration removes mirrored component pairs of any size. At the level of a fixed class a mirrored pair of components $C,C^{\rm op}$ contributes $h(C)/|\operatorname{Aut}(C)|$ choices to the blue count. The two components contribute the square of that number to the total tiling count. A self-converse middle component contributes its own fixed count. [Ordered-component presentation formula and prior sources](../presentation_counts_single_view_classes_rotation_inequality_20261020.md)

## Which lines can meet the decomposable nodes?

The closed member of any complementary pair has the arc from the last site to the first, hence a spanning directed cycle. Every line therefore has at least one strongly connected endpoint. It follows that exactly $D_n^{\rm blue}$ blue and $D_n-D_n^{\rm blue}$ black lines meet a decomposable node, even after merging converse classes while retaining literal multiplicities. All remaining lines have two strongly connected endpoints.

| Order | Blue touching a decomposable node | Black touching one | Blue with two strong ends | Black with two strong ends |
|---:|---:|---:|---:|---:|
| 5 | 2 | 12 | 6 | 12 |
| 6 | 5 | 116 | 27 | 364 |
| 7 | 17 | 1,978 | 239 | 14,150 |
| 8 | 70 | 64,578 | 1,978 | 981,950 |
| 9 | 519 | 4,163,460 | 32,249 | 130,021,500 |

The source–sink layer accounts for almost all decomposable blue tilings as the order grows. For a uniform blue tiling its contribution is exactly $F_{n-2}/F_n=2^{-(n-2)}$. The next layer is one mirrored pair of triangles, since $a_2=0$ and $a_3=1$. Its probability is $2^{-(3n-12)}$ for $n\ge6$. The remaining terms total $O(n2^{-4n+23})$ as $n\to\infty$. Indeed the term of index $k\ge4$ is at most $A_kF_{n-2k}/F_n=2^{-kn+3k^2/2-k/2+1}$. The exponent is convex in $k$, and its maximum over $4\le k\le\lfloor n/2\rfloor$ occurs at 4 for large $n$.

**FINITE-EXACT check.** Through order eight the checker independently classifies every census node by testing whether any spine cut has all its chords forward. It checks both recurrence totals and that no line joins two decomposable nodes. The ninth row follows from the all-order recurrence. Run the histogram command in the [research guide](README.md). [Checker](counts.py)
