# All binary matrices at a prescribed Hamiltonian path count

**PROVED.** There is a finite inverse for *all* labelled matrices at a fixed order $n\ge1$ and height $h$. The [binary spine construction](DIGRAPHS.md) gives a small witness at every positive height. This inverse instead describes the whole family, at the cost of enumerating subsets of permutations. Diagonal entries are free throughout.

For a permutation $\pi$ of $[n]$, let $P_\pi$ be the set of its $n-1$ directed consecutive arcs. Choose $h$ permutations $F$, and make their arc union $U$ mandatory. If some $\sigma\notin F$ already has $P_\sigma\subseteq U$, discard $F$. Otherwise use $U$ and any additional set of arcs, provided the zeros meet every nonempty difference
$$
                        P_\sigma\setminus U\quad(\sigma\notin F).
$$
In words, keep every chosen path and block each unchosen path in at least one place. This describes exactly the matrices with Hamiltonian paths $F$: necessity follows by reading their arcs, and the stated blocking condition is sufficient. Families with different $F$ produce disjoint outputs. The union over $|F|=h$ is therefore exhaustive and duplicate-free on the off-diagonal. Loop choices multiply labelled matrix counts by $2^n$. One can also enumerate the maximal allowable boards by taking inclusion-minimal hitting sets of the displayed differences as their zeros.

To obtain tournaments, discard $F$ whenever $U$ uses opposite arcs on a pair, then choose exactly one direction on each undecided pair subject to the same blocking constraints. This shows the two independent feasibility tests. Even a consistent mandatory orientation can force a forbidden path once every pair receives a direction.

An equivalent counting identity quantifies both inverse problems at every order. For $\mathcal C$ either all loopless binary digraphs or all tournaments on the fixed label set, put $w_{\mathcal C}(U)$ equal to the number of completions of $U$ in the class. Then
$$
  \sum_{D\in\mathcal C}z^{H(D)}
     = \sum_{F\subseteq S_n} (z-1)^{|F|}w_{\mathcal C}\!\left(\bigcup_{\pi\in F}P_\pi\right).
$$
Indeed expand $[1+(z-1)]^{H(D)}$ by subsets of the paths in $D$ and interchange the finite sums. For binary digraphs the weight is $2^{n(n-1)-|U|}$. For tournaments it is zero when $U$ conflicts on a pair and otherwise $2^{\binom n2-|U|}$. Coefficient extraction gives the number at any specified height. Neither formula promises efficient enumeration at large orders.

**FINITE-EXACT.** All loopless binary matrices through order three were recovered exactly once, including zero-height matrices. At order four there are 120 labelled loopless digraphs of height seven. The 64 tournaments have heights $1,3,5$ with multiplicities $24,16,24$. Run `python3 -B matrix_fibers.py` for the [exhaustive family check](matrix_fibers.py).
