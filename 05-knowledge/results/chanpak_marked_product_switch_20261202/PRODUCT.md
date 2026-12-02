# One arc subtracts a product of two marked endpoint counts

**PROVED.** For every positive even integer $d$ there is a strongly connected tournament $C$ with marked vertex $t$ such that $S_t(C)=d$. Given *any* disjoint nonempty tournament $B$ with marked vertex $b$, construct two tournaments $T_0,T_1$ on the same labelled vertices, both containing $C$ and $B$ as induced subtournaments. They differ at a single internal arc and
$$
             H(T_0)-H(T_1)=S_t(C)S_b(B).
$$
Here $S_v$ counts Hamiltonian paths whose first vertex is $v$. If $S_b(B)>0$, both outputs are strongly connected, even when $B$ itself has more than one strong component. The five-vertex switch uses $|B|+10+\operatorname{bitlength}(d/2)$ vertices. Using the six-vertex variant costs one more vertex and avoids an automatic factor of three in the lower height. Inputting the converse of an ending-marked tournament reads its ending count as a starting count. The positive even restriction is sharp for a construction that accepts every right input, since $S_b(B)=1$ is possible and any two tournament heights differ by an even number.

## A general rule for multiplying marked starts

Suppose $C$ has distinct vertices $r,z$, with $g$ the sole in-neighbor of $z$. Attach a disjoint marked tournament $(B,b)$ by putting **all cross arcs from $B$ into $C$, except $z\to b$**. Call the result $W$. Then
$$
                  S_r(W)=S_r(C)\,S_b(B).
$$
In a path starting at $r$, the only entrance to $B$ is $z\to b$. All of $B$ therefore occurs in one run, starting at $b$. The site before $z$ must be $g$, because the path has yet to enter $B$. Removing the $B$ run gives a path of $C$: if there is a next site after the run, $z$ beats it since $g$ has already been used. Conversely take any path of $C$ starting at $r$ and insert any $b$-starting path of $B$ after $z$. Every exit to the remaining sites is available. These operations are inverse. This multiplication applies to any such $C$, including ones with no binary presentation.

## A left input measuring exactly twice the working start

Write $k=d/2$ in $\ell$ binary digits, and let $Q\subseteq\{1,\ldots,\ell\}$ select the ones from most significant to least. Make a transitive spine $1,\ldots,\ell,g$. Add $z,w$ with $g\to z$, $z\to i$ for $i\le\ell$, and $g,z\to w$. Put $w\to i$ exactly when $i\in Q$. Let $D$ be this tournament. A path starting at $w$ must visit $g,z$ consecutively since $z$ has exactly one in-neighbor. Its first spine point is some $j\in Q$. Every later spine site can go before $g$ or after $z$, independently. Every earlier one has to follow $z$. Both parts are increasing. Consequently $S_w(D)=\sum_{j\in Q}2^{\ell-j}=k$. This is the same least-index binary choice used by the [digraph inverse](DIGRAPHS.md), now measured at a designated start in a genuine tournament.

Add two vertices $r,t$ with $t\to r$, $r\to w$, $t\to w$. Every site of $D-w$ beats both $r$ and $t$. This is $C$. A path starting at $r$ must begin $r,w$, after which $t$ can occur only last. Hence $S_r(C)=k$. A path starting at $t$ either begins $t,r,w$, or begins $t,w$ and ends at $r$, since $r$'s only out-neighbor has then been used. Each choice gives precisely $k$ paths. Thus $S_t(C)=2k$ is an actual marked count of the unchanged left input. The vertex $z$ retains its unique predecessor. The spine with $z$ has a spanning cycle, $w$ has a neighbor in each direction there, and each new marked vertex is reachable from and can reach $D$. Thus $C$ is strong.

Form $W$ using the gate rule. It has $S_r(W)=kS_b(B)$. When $S_b(B)>0$, $C$ reaches $b$ via $z$, $b$ reaches every vertex of $B$, and every vertex of $B$ can return to $C$. Thus $W$ is strong.

## The actual subtraction and its absolute heights

Take one of the marked kernel pairs $(K_0,p),(K_1,p)$ below. Join $K_i$ to $W$ with all arcs pointing to $W$, except $r\to p$. In each row the two kernel choices differ at just one arc, and all arcs on or between the supplied inputs are identical. Write $R'_r(W)$ for the number of partitions of $W$ into two ordered paths, the first ending at $r$ and the second possibly empty. The [one-arc join proof](ONE-ARC.md) gives the two actual totals as
$$
    H(T_i)=H(K_i)H(W)+R_p(K_i)R'_r(W)-E_p(K_i)S_r(W).
$$
Here $E_p$ counts paths ending at $p$ and $R_p$ has the reversed slot convention. The first two kernel readings stay fixed and the third increases by two.

| Order and mark | Kernel outgoing masks before the flip | Reversal | $H(K)$ | $R_p(K)$ | $E_p(K_0)\to E_p(K_1)$ |
|---|---|---|---:|---:|---:|
| 5, $p=4$ | increasing order with $4\to0$ | $0\to2$ becomes $2\to0$ | 9 | 9 | $1\to3$ |
| 6, $p=0$ | $(2,28,57,49,33,3)$ | $1\to4$ becomes $4\to1$ | 23 | 24 | $8\to10$ |

Both kernels in each row are strong. Subtracting the two displayed heights gives $2S_r(W)=S_t(C)S_b(B)$. These are counts of paths in the two disjoint physical inputs, even when they have many other possible starts. For example the four-vertex tournament with outgoing masks $(6,12,8,1)$ has two paths from vertex 1. Take $k=3$, so the left mark reads six. The five-vertex version produces actual strong heights **148,575 and 148,563**, with one arc accounting for $6\cdot2=12$.

A second example lands on both infinite families needed in the [prime and septuple reduction](../chanpak_prime_atoms_paired_septuples_20261202/README.md). Use $k=30$ and the strong right tournament with outgoing masks $(6,4,8,3)$, marked at 0. The left start count is 60 and the right start count is two. The six-vertex kernel gives
$$
              20,387,249\ \longrightarrow\ 20,387,129=7\cdot2,912,447.
$$
The upper count and $2,912,447$ are both prime by trial division. The two ordinary 20-vertex counts are independently recomputed directly from the arcs by the [C++ subset replay](literal_check.cpp). This witnesses a transition between two of the required forms. It does not assert that either number was previously absent from the spectrum.

In the first row the lower height is always a multiple of three. In the second row the coefficient triple $(23,24,10)$ has gcd one. The arithmetic of the upper height still involves $H(W)$ and $R'_r(W)$. In particular a prescribed downward gap does not prescribe either endpoint height. A single universally faithful operation on two arbitrary pointed tournaments with both endpoint counts odd is impossible by parity. This construction realizes every numerically permitted positive even loss and preserves the supplied right input without computing its count. A direct one-flip construction preserving arbitrary supplied left *and* right inputs whenever their product is even remains open here.

## Programming both factors and activating the switch

The [concurrent five-site calculation and logarithmic endpoint construction](../chanpak_endpoint_product_tournament_switch_20261202/README.md) use the same five-vertex kernel, with the relabelling $i\mapsto4-i$. They give a strong right input with any specified positive start count $s$ on $\operatorname{bitlength}(s)+3$ vertices. Equivalently use the tournament $D$ in our binary construction before adjoining $r,t$, with $k=s$. In particular **both physical factors can be independently programmed**. For any positive $d,s$ with $d$ even, a single arc in a strong tournament on at most $\operatorname{bitlength}(d/2)+\operatorname{bitlength}(s)+13$ vertices subtracts the labelled product $ds$. If the desired factors have the other parity ordering, interchange them before construction. An odd product is impossible as a raw one-arc difference.

There are also two disjoint physical control arcs for this product. Let $x$ select the internal kernel flip and $y$ activate the backward interface $r\to p$. At $y=0$ the height is $H(K_0)H(W)$ at both settings of $x$. At $y=1$ the internal flip subtracts $S_t(C)S_b(B)$. Thus the mixed difference of these four heights is exactly the negative product as well. Only the active-interface side is asserted to be strong. This extends the concurrent gated five-site calculation to two disjoint, independently programmable marked inputs.

**FINITE-EXACT.** From this directory run `python3 -B product_switch.py`. The [constructor and replay](product_switch.py) include the two labelled boards, direct counts for the displayed examples, and the gate test for all rooted tournaments through order three.

To count the 20-vertex example directly, run these commands in this directory. The input to the second command contains only the outgoing rows of the two tournaments.

```sh
c++ -O3 -std=c++17 literal_check.cpp -o /tmp/chanpak-marked-product-count
python3 -B product_switch.py --prime-witness | /tmp/chanpak-marked-product-count
```
