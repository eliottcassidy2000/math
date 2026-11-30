# What changes when one comparison is left open

**PROVED with a FINITE-EXACT census.** Starting from one labelled tournament with 23 Hamiltonian paths, vertex additions produce two boards with 121 paths. Opening a single specified comparison admits precisely three extra vertex orders on one board and five on the other. **No tournament of any order with 121 Hamiltonian paths permits both gains** by choosing between two comparisons on that same board. The minimum orders for the separate gains are nine and seven.

## A common seed for the three decompositions

For an arc $a\to b$, keep all other comparisons and allow either orientation of that pair. Partition the admitted Hamiltonian vertex permutations into three sets. Let $c$ count those avoiding the pair consecutively, $l$ those using $a\to b$, and $g$ those using $b\to a$. The original tournament has $c+l$ paths, its flip has $c+g$, and the union has $c+l+g$. Thus the full flip changes the path count by $g-l$. Leaving the comparison open adds $g$ new orders. This open count is the size of a set on the edge between two tournaments in the flip graph. In particular it can be even. Repeated orders are counted only once.

All rows below are zero-based outgoing masks. The common seed is $(14,60,56,48,33,1)$ from the [physical 23–25 reversal](../three_chains_and_group_arc_orbits_20261129/README.md). The first two boards add vertex 6 to that labelled seed. In the last board take the old sites in order $(0,1,3,4,6,7)$, then add $2,5,8$. The successive heights are $23,37,73,121$.

| Outgoing masks | Old arc | Common $c$ | Old only $l$ | New only $g$ | Ordinary $H$ before and after flip | Open count |
|---|---|---:|---:|---:|---|---:|
| 78,60,56,48,33,65,30 | $6\to2$ | 79 | 26 | 30 | $105\to109$ | 135 |
| 14,60,120,112,33,65,19 | $6\to1$ | 64 | 57 | 5 | $121\to69$ | 126 |
| 314,508,505,496,480,448,385,1,128 | $0\to3$ | 100 | 21 | 3 | $121\to103$ | 124 |

For instance, allowing $3\to0$ in the last row admits precisely the following three orders.
$$
 (1,2,3,0,4,5,6,8,7),\quad
 (2,3,0,1,4,5,6,8,7),\quad
 (3,0,1,2,4,5,6,8,7).
$$
So $109=105+(30-26)$ occurs on an ordinary edge reversal. The two even counts $121+3$ and $121+5$ occur on marked open comparisons reached from the same starting board. The three figures are verified by listing every permutation on each board and independently by contracting the specified oriented consecutive pair. The contracted vertex inherits the permitted entering arcs of the first mark and the permitted outgoing arcs of the second. [Exact replay](open_comparison.cpp) · [Prior arc-increment formula, THM-4876](../../../01-canon/theorems/THM-4876-deletion-and-flip-increments-of-the-hamiltonian-path-count-an-increment-of-two-forces-at-most-three-paths-the-increment-ladder-thm-013-for-all-orders-and-what-extension-spectra-forbid-for-chan-pak.md)

The Zeckendorf representations record different additions on these exact path counts. The ordinary flip replaces $105=89+13+3$ by $109=89+13+5+2$. At $121=89+21+8+3$, adding five first combines $8+5=13$ and then $21+13=34$, giving $126=89+34+3$. Adding three first combines $3+3=5+1$ and then makes the same two carries, giving $124=89+34+1$. Thus several Fibonacci digits change even when only one comparison is opened. The path partition in the table supplies the missing combinatorial meaning of the added integers. [Prior marked Zeckendorf selections and ordinary path counts](../gauss_zeckendorf_sevenfold_20261129/README.md)

## Opening a comparison across strong components

**PROVED.** Suppose the strong components of a tournament $T$ occur in their dominance order. If $a\in A$, $b\in B$ belong to distinct components with $A$ before $B$, opening $a\to b$ admits at least
$$
             H(T)\prod_{A<C<B} (|C|+1)
$$
new orders. The empty product is one. For each original Hamiltonian word, its restriction to every component is a consecutive word. In $A$, cut just before $a$, writing the original word as $A_1 A_2$. In $B$, cut just after $b$, giving $B_1 B_2$. In each intervening component $C$ choose any of its $|C|+1$ cuts, giving $C_1 C_2$. Replace the original interval by
$$
 A_1\ (\text{all }C_1\text{ in order})\ B_1\ A_2\
 (\text{all }C_2\text{ in order})\ B_2.
$$
Every jump between components is forward except the consecutive $b\to a$ at the junction $B_1 A_2$. Restriction to each component recovers its original word, and the position of the junction recovers every chosen cut. This proves injectivity, including empty parts. The bound $g\ge H(T)$ is sharp for arbitrary attainable $H(T)$ by placing two consecutive singleton components before the whole tournament and opening their mutual arc.

For an arc *inside* a component $C$, every new order still visits components consecutively, so $g(T)=g(C)\prod_{D\ne C}H(D)$. In particular large tournaments with a small gain cannot hide that gain by inserting arbitrary components.

## The obstruction at 121

Every strong nonsingleton component has at least three Hamiltonian paths. The path counts multiply over components, and $121=11^2$. With two nonsingleton components both have height 11, forcing every internal gain to be a multiple of 11. Every external gain is at least 121 by the preceding injection. Therefore gains three and five can only occur in a unique nonsingleton component of height 121. Removing singleton components around it leaves the internal gains unchanged. Busch's sharp strong-tournament bound is already 125 at order ten and grows thereafter, so orders three through nine suffice for all tournaments. [Busch, Theorem 1 and Corollary 1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf)

The entries below count strong isomorphism classes. Test every arc of every height-121 class by contracting the newly allowed orientation. The ambient generator visits every strong class, with respective populations $1,1,6,35,353,6008,178133$ at orders three through nine. The first four orders have no height-121 class.

| Order | Neither gain | Gain 3 only | Gain 5 only | Both |
|---:|---:|---:|---:|---:|
| 7 | 2 | 0 | 2 | 0 |
| 8 | 0 | 0 | 4 | 0 |
| 9 | 2 | 2 | 0 | 0 |

The last column proves the all-order obstruction. The explicit seed extensions attain both first possible orders. [Twelve outgoing-row certificates](strong121.txt) · [nauty tournament generator](https://pallini.di.uniroma1.it/)

To replay from this directory with a C++17 compiler and nauty's `gentourng` on the executable path, run

```sh
c++ -std=c++17 -O2 open_comparison.cpp -o /tmp/h23-open
/tmp/h23-open
for n in 3 4 5 6 7 8 9; do gentourng -qc "$n"; done | /tmp/h23-open --census > /tmp/h23-cores.txt
diff -u strong121.txt /tmp/h23-cores.txt
```
