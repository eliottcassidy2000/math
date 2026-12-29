# Fixing the four erased coordinates costs at least 7,420 edge changes

**PROVED conditional on two Moore completions, with a FINITE-EXACT inequalities check.** Keep the root, all labeled branches, the four erased branches with their internal edges, and the entire exterior incidence $N$ fixed. Two distinct completions $L,L'$ of the 53 retained branches must replace at least **7,420** old undirected edges. This counts differing input positions summed over the $\binom{53}2=1378$ matching permutations, taking each branch pair once.

Equality requires all 2,968 exterior vertices to lose five neighbors and gain five. At **each** vertex, the old five and the new five then have a Latin square of order five between them. The five symbols are the retained branch and the four erased labels. No equality example is asserted.

The extra fixed data matter. Compare the [1,597 bound after minimizing over leaf labels on the entire tree](../moore57_energy_20261227/NORMS.md). The present result uses the same short-path constraint in a different regime and does not assume an optimal labeling. Changing a shell assignment together with the tables, without fixing $N$, is treated in [the histogram distance](DISTANCE.md).

## Five coordinates for one move

Write $n=2968$, let $S$ be the vertices touching a removed edge, $k=|S|>0$ and $D$ the number of removed edges. Each vertex $x\in S$ loses and gains $d_x$ contacts. The other vertices retain all contacts. Write $r_x$ for the number of neighbors of $x$ in $S$, the same in the two graphs, and use $r=L1_S$ on all vertices.

Consider one removed neighbor $y$ of $x$. Exactly one added neighbor has the same branch as $y$, since branch contacts are matchings. Also for each of the four erased labels of $y$ exactly one added neighbor has that label. Indeed $LN=J-N(I+D_0)=L'N$ where $D_0$ denotes erased adjacency, and all entries on the right are zero or one. These five witnesses are different since two common coordinates would give two common neighbors. Thus $5\le d_x\le52$. When $d_x=5$ every removed-added pair has exactly one common coordinate, giving the Latin square by reading its type.

For a removed edge $xy$,
$$
                      r_y\ge57-d_x,\qquad r_x\ge57-d_y .              \tag{1}
$$
For each of the $52-r_y$ unchanged vertices $t$ adjacent to $y$, the old path $x,y,t$ must be replaced by a path through an added neighbor of $x$. Indeed $t$'s entire neighborhood is unchanged and its old unique common neighbor with $x$ was $y$. The five witnesses already share a neighbor with $y$ outside the exterior and so cannot use $t$ as another. Each remaining added neighbor can serve at most one $t$ since both contacts at any such $t$ are unchanged. This gives $52-r_y\le d_x-5$. Exchange $x,y$.

## A bound using the variance of the number of touched neighbors

The erasure identity $L^2+L=56I+J-HH^t-NN^t$, with $H$ the retained branch incidence, bounds every eigenvalue on the orthogonal complement of the constants between $-8$ and 7. In particular, with $\mu=52k/n$,
$$
                 \sum_{x}(r_x-\mu)^2\le64k(1-k/n).                  \tag{2}
$$
For an interval $l\le k\le u$ put
$$
 h=52u/n,\qquad V=64(1-l/n).
$$
Then $\sum_{x\in S}[r_x-h]_+^2\le kV$, since $h\ge\mu$.

For $\lambda\ge0$ put $p(a,b)=[\max(a,57-b)-h]_+$ and take the maximum
$$
 C=\max\left(0,\max_{5\le a\le b\le52}
    \left\{\frac{1-\lambda p(a,b)^2}{a}+
                    \frac{1-\lambda p(b,a)^2}{b}\right\}\right).
$$
At the ends of each removed edge, (1) and $r_x\ge d_x$ allow us to replace $p$ by the actual positive deviations in this upper bound. Sum over the $D$ edges. The denominators cancel multiplicity at each vertex, yielding
$$
            k(1-\lambda V)\le
            \sum_{x\in S}(1-\lambda[r_x-h]_+^2)\le CD .
$$
For each of the 28 consecutive intervals of length 100 from 1 through 2800, [the exact checker](trades.py) gives a rational $\lambda$ with $l(1-\lambda V)>7420 C$. This excludes all these $k$ if $D\le7420$. The universe is 1,176 unordered endpoint types including equal pairs per interval. Run `python3 -B trades.py | diff -u trades.out -`. The [receipt](trades.out) gives $\lambda$ in units of $10^{-4}$ and rounds each positive margin down in units of $10^{-3}$.

## When almost all the rows change

Suppose $2801\le k<n$ and let $l'=n-k$. The edge boundary from $S$ to its complement has size at least $45k l'/n$ by the upper eigenvalue 7 applied to $1_S-k/n$. By (2) applied to the complement,
$$
          \|L1_{S^c}\|^2\le l'(64+52^2l'/n).
$$
By Cauchy–Schwarz the number $b$ of vertices of $S$ touching the complement is therefore at least
$$
              b\ge l'\frac{(45k/n)^2}{64+52^2l'/n}>6l'.
$$
At each of those $b$ vertices every removed neighbor must have $d\ge6$ by (1). Counting oriented removed edges gives
$$
  5b\le\sum_{d_x\ge6}d_x\le6\sum_{x\in S}(d_x-5)=6(2D-5k).
$$
Hence $2D>5(k+l')=5n$. If $k=n$, simply sum $d_x\ge5$. This proves the bound and the equality condition.

The surviving equality problem requires a compatible Latin square at every row, with the same five named coordinates. Even excluding equality alone would leave completions farther apart and would say nothing against a unique completion.
