# Circular edit distances at exponents 17 and 18

**PROVED with finite-exact cases.** Write $H(B)$ for the number of directed Hamiltonian paths of a tournament $B$. Minimize the number of arc reversals over all locally transitive (circular) parents of arbitrary finite order and all landings of height $7(2^k+1)$. The minimum is **three at $k=17$** and **two at $k=18$**. For either target, two arcs sharing an endpoint cannot suffice. In particular every optimal solution at $k=18$ edits disjoint pairs.

Both upper bounds occur on 13 consecutive observations of positive integer trajectories realizing the $-17$ shadow modulo 65,537. For displacement $u$, compare the residues $-17+u(61090)^j$ by the forward half-circle relation, with times $j=0,\ldots,12$.

| $k$ | Displacement $u$ | Pairs of observation times reversed in order | Successive Hamiltonian path counts |
|---:|---:|---|---|
| 17 | 278 | $(8,10),(3,2),(3,12)$ | 1,535,635 → 1,108,687 → 1,038,971 → **917,511** |
| 18 | 201 | $(0,12),(4,9)$ | 1,879,211 → 1,648,797 → **1,835,015** |

The first witness decreases strictly at every edit. The second witness, previously found by the direct two-arc census, also admits the other order, whose intermediate count is 2,089,057. [Clock realization](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md) · [Direct two-arc census](double_spectrum.cpp)

## All incident placements

Fix the vertex $x$ incident to every edited arc, the other $d$ sites $D$, and target $N=7(2^k+1)$. Every path of an induced subtournament extends by insertion to a spanning path, so $H(D)\le N$. A nontransitive circular $D$ has $H(D)\ge1+2^{d-2}$. For transitive $D$, remove forced exterior sources and sinks from the landing. The same deletions preserve circularity of the original parent and can only reduce the number of edits. A trimmed body of size $d\ge2$ has its first vertex beaten by $x$ and its last vertex beating $x$. Assign every intervening body site independently to one of the two increasing runs on opposite sides of $x$, fixing the last body site just before $x$ and the first body site just after $x$. This gives $2^{d-2}$ paths. Thus both types of body reduce to $d\le k+4$ at these targets. The smaller bodies of sizes zero and one give height one. [Circular lower bound](../shadow_entropy_prescribed_switch_20261202/CIRCULAR-HEIGHTS.md) · [Transitive trimming](../shadow_entropy_prescribed_switch_20261202/ONE-EDIT.md)

The exhaustive downset of circular bodies of height at most $N$ has **422** dihedral representatives of sizes 2–21 at $k=17$ and **500** of sizes 2–22 at $k=18$, including the transitive ones. For every representative form all circular insertions of $x$ and toggle zero, one or two distinct incidences. In both censuses there were **zero** target hits even modulo $2^{32}$. Absolute height equality would imply the observed modular equality. These two censuses prove the one-edit lower bounds as well as the two-incident exclusions.

## Computing the marked coefficients on transitive modules

Let $Q$ be the out-neighborhood of $x$. Write $E_i,S_j$ for full-body paths ending at $i$ or starting at $j$. Write $B_{ij}$ for the number of ordered covers of $D$ by two nonempty vertex-disjoint directed paths, the first ending at $i$ and the second starting at $j$. Deleting $x$ from a spanning path gives the quadratic formula
$$
 H(Q)=\sum_{i\notin Q}E_i+\sum_{j\in Q}S_j+
 \sum_{i\notin Q,\ j\in Q} B_{ij}.
$$
The mixed two-bit difference is $-(B_{ij}+B_{ji})$ for bits initially equal, and its negative for bits initially unequal. This allows all incident pairs to reuse the coefficients. [Apex formula](../shadow_entropy_prescribed_switch_20261202/ONE-EDIT.md)

Here the two-path coefficients can themselves be computed using the transitive twin modules of the body. This saves the large labeled tables on 21 and 22 sites. Group consecutive twin vertices as in the [single-path recurrence](BOUNDARY.md), with module sizes $n_a$ and transitive ranks starting at zero. For a fixed multiplicity vector $U$, let $L_a(U)$ count ways to arrange its prescribed vertices into one path whose last module points to $a$, and $R_a(U)$ the analogous paths whose first module is beaten by $a$. Set both to one on the empty vector. A path ending in module $c$ has a unique final uninterrupted run of some length $t\ge1$. Choose its vertices in $\binom{U_c}{t}$ ways, put them in increasing order, and count the prefix with $L_c(U-t e_c)$. Reversing the construction at the starting end yields $R$. Summing over incident terminal or initial modules gives both tables recursively.

Fix distinguished sites $i,j$ in modules $a,b$, with ranks $I,J$. Distinguish the last run of the first path, of length $l$ ending at $i$, and the first run of the second path, of length $r$ starting at $j$. After choosing two disjoint runs, the remaining vector is $W=n-l e_a-r e_b$. Allocate $U$ of it to the prefix of the first path and the rest to the suffix of the second. The common factor for these run lengths is
$$
 K_{ab}(W)=\sum_{0\le U\le W}
 \left(\prod_c\binom{W_c}{U_c}\right)L_a(U)R_b(W-U).
$$
For distinct modules, or for $a=b$ and $I<J$, the number of admissible distinguished runs is $\binom{I}{l-1}\binom{n_b-1-J}{r-1}$. For $a=b$ and $I>J$, some ranks could be used by either run. If the first run uses $t$ sites strictly between $J$ and $I$, the disjoint choices number
$$
 \sum_t\binom{I-J-1}{t}\binom{J}{l-1-t}
                 \binom{n_a-J-2-t}{r-1}.
$$
Both distinguished endpoints are excluded from the competing choices. Multiplying the appropriate factor by $K_{ab}$ and summing over feasible lengths gives $B_{ij}$. The single-run analog computes $E_i,S_j$. The modular recurrence uses only sums and products. The independent coefficient controls compare all $E_i,S_j,B_{ij}$ with literal subset DP on every odd projective word of sizes 2–8, both before and after reversing the pair of extreme labels.

## Disjoint edits at exponent 17

Of the four ways to delete an endpoint of each edit, a nontransitive surviving body forces $1+2^{n-4}\le917511$ and hence parent order $n\le23$. If all four bodies are transitive, the landing either has at most five paths after removing its forced transitive prefix and suffix, or is within two reversals of a transitive tournament. In the latter case a height divisible by seven must be $1\bmod4$, whereas 917,511 is $3\bmod4$. The tied-gap argument and congruence proof apply unchanged at this target. [Four cross-deletions](BOUNDARY.md) · [Two-chord congruence](CHORDS.md)

For each odd projective word up to rotation and reflection, the replay visits every disjoint pair of edits. It retains a pair if all four cross-deletions have height at most $N$, at least one is nontransitive, and the four one-endpoint deletions pass the marked one-edit filter. A residue above $N$ safely rejects a marked one-edit height, because an actual height at most $N$ equals its residue. All final candidates undergo an exact integer test capped at $N+1$.

| Parent order | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Final candidates evaluated | 206,147 | 121,487 | 52,533 | 52,982 | 54,041 | 54,696 | 41,639 | 19,241 | 3,689 | 12 |
| Hits | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The [direct contact-table enumeration](double_spectrum.cpp) independently covered every order 4–13 with a ceiling of $7(2^{19}+1)$ and found no disjoint hit at $k=17$. The order-13 row gives the displayed $k=18$ upper bound. The small-order calculation, the table, and the two reductions exhaust all finite orders at $k=17$.

## Reproduction

Run from this packet. The control reads both explicit witnesses directly from their chronological tournaments. The last command covers every relevant order for the disjoint exclusion. An interval can also be run on its own, for example with final arguments `21 23`.

```sh
c++ -O3 -std=c++17 next_check.cpp -o /tmp/septuple-next
/tmp/septuple-next --controls
/tmp/septuple-next 17 incident
/tmp/septuple-next 18 incident
/tmp/septuple-next 17 disjoint 4 23
```
