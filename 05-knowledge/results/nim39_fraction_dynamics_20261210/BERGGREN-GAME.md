# A pairing strategy at every depth of the prime Berggren tree

At an odd prime $p$, a projective Berggren parent loses the locally folded branch-cutting game at **every** positive depth exactly in these cases: every parent at $p=3,5$, and the two square roots of $-1$ at primes $p>5$ where those roots exist. An involution exchanges the two branches surviving at an imaginary-unit parent. The same involution makes the game at its own fixed parents equal to one ordinary heap of size equal to the depth. The depth-two spectrum distinguishes 59 from 61 even though each has 56 parents with three distinct children.

## The game on finite branches

The parent $x=[m:n]$ ranges over the actual reduced Euclid addresses in $\mathbf P^1(\mathbf F_p)$. Write $x=m/n$ in the affine chart. The three children are
$$
 A(x)=2-1/x,\qquad B(x)=2+1/x,\qquad C(x)=2+x.
$$
Use their projective matrix values at a pole. At each node keep one outgoing edge per distinct child address. Expand each retained branch independently down to depth $h$. In particular, equal labels encountered under *different* parents at the same level occupy different tree vertices. From this finite grounded tree a player cuts one edge, deleting the entire part it supported. The last player to cut wins. This uses the actual three branches and the local equality relation from the [octahedral sibling determinant theorem](../prime_cycle_surfaces_20261207/OCTAHEDRAL-FORKS.md). A globally identified modular graph would have cycles and different legal moves.

Write $g_h(x)$ for the initial Grundy value. A forest sums by XOR, and placing one stem below a game of value $s$ gives value $1+s$: cutting the stem yields zero, and the other options have values one larger than the corresponding options above it. Induction by mex proves this rule for every finite forest. Thus
$$
 g_0(x)=0,\qquad
 g_{h+1}(x)=\mathop{\bigoplus}_{y\in\{A(x),B(x),C(x)\}}(1+g_h(y)).
$$
The sum takes distinct addresses, even if different addresses have the same game value. Their equal values cancel by XOR.

## Two all-depth protected pairs

**PROVED.** Let $J(x)=(x+1)/(x-1)$. The projective involution has determinant $-2$, so it acts at every odd prime. Matrix multiplication gives $JAJ=C$, $JBJ=B$, and $JCJ=A$ in the projective group. Thus $J$ carries the entire labeled tree at $x$ to the tree at $J(x)$ with $A,C$ interchanged. It respects the local folds. In Euclid coordinates the transformation is $(m,n)↦(m+n,m-n)$; its two Euclidean legs are the original two legs interchanged and multiplied by two.

* If $x^2=-1$, its two distinct children are $2+x$ and $2-x$. The identity $J(2+x)=2-x$ pairs their rooted subtrees isomorphically at every remaining depth. Copying a cut in its partner restores equality and wins as second player. Hence $g_h(x)=0$ for all $h$.
* The fixed points of $J$ satisfy $x^2-2x-1=0$. At each such $x$ the $B$ child is $x$, while $A,C$ are distinct and interchanged by $J$. To see distinctness, a colliding parent belongs to $S=\{0,\infty,1,-1,i,-i\}$, retaining rational elements, by the inherited determinant. $J$ exchanges $0,-1$, exchanges $1,\infty$, and exchanges $i,-i$, so none is fixed. Cancellation leaves $g_{h+1}(x)=1+g_h(x)$ and hence $g_h(x)=h$ for every $h$. This pair exists exactly when 2 is a square modulo $p$.

At $p=3,5$ the set $S$ is the whole line. Every node has precisely two distinct children, so induction shows all modular parents have value zero at every height. At larger primes the depth-two proof below exhausts all common zeroes. A fixed point is sufficient for the height value. At 23 there are further height-value parents, described below.

## Complete census at depth two

**PROVED.** Let $N_j$ count parents of value $j$ at depth two. The table covers every odd prime.

| Prime level | $N_0$ | $N_1$ | $N_2$ | $N_3$ |
|---|---:|---:|---:|---:|
| 3 or 5 | $p+1$ | 0 | 0 | 0 |
| 7 | 0 | 2 | 2 | 4 |
| $p≡3$ mod 4, $p>7$ | 0 | 6 | $p-9$ | 4 |
| 13, 17, 29 | 2 | 4 | $p-9$ | 4 |
| $p≡1$ mod 4, $p>5$, outside the preceding row | 2 | 12 | $p-17$ | 4 |

At depth one, a parent in $S$ has value zero and any other parent has value one. For a parent with two distinct children the two contributions at depth two are 1 or 2, giving zero for an even number of children in $S$ and three for an odd number. For a parent with three distinct children, an odd number in $S$ gives one, an even number gives two. If $p>5$, the children of $0,\infty$ are $2,\infty$, and the children of $1,-1$ are $1,3$. In each pair exactly one lies in $S$, so precisely these four parents have value three. The remaining collision parents are the imaginary units, already paired to zero. This proves the all-depth zero classification.

To count value-one parents outside $S$, put $X=S-2$. The three inverse images of $S$ are $-1/X,1/X,X$. From the target points $\infty,1$ these lists contribute only $0,\infty,±1$. The remaining target points produce $X_0=\{-2,-3,-2+i,-2-i\}$, with nonrational entries omitted, and the multisets $X_0,1/X_0,-1/X_0$. A point outside $S$ has value one exactly when it appears an odd number of times in these lists. At $p>5$ these are the roots, with their multiplicities, of
$$
 P(z)=(z+2)(z+3)(4z^2-1)(9z^2-1)
       ((z+2)^2+1)(5z^2+4z+1)(5z^2-4z+1).
$$
No such root belongs to $S$: the leading coefficient has prime factors only 2, 3 and 5, and $|\operatorname{Res}(P,z(z^4-1))|=2^{34}3^4 5^{10}$. The discriminant is
$$
 \operatorname{disc}(P)=-2^{76}3^8 5^{16}7^4 13^8 17^8 29^8.
$$
Both identities follow by taking pairwise resultants of the displayed linear and quadratic factors and multiplying by the quadratic discriminants. For $p>5$ outside $7,13,17,29$ the roots are simple. Six are always rational. The remaining six are rational exactly when $-1$ is a square, since each of the last three factors splits over the Gaussian field. Direct substitution at the four exceptional primes gives the following sets of odd-multiplicity roots; all other roots there have multiplicity two.

| $p$ | Odd-multiplicity roots |
|---:|---|
| 7 | 2, 3 |
| 13 | 2, 3, 7, 10 |
| 17 | 2, 3, 6, 15 |
| 29 | 2, 3, 14, 19 |

Subtracting the three known counts from $p+1$ gives $N_2$. Thus the 18 slopes at 17 give spectrum $(2,4,8,4)$, while the 20 at 19 give $(0,6,10,4)$. At 59 and 61 the spectra are respectively $(0,6,50,4)$ and $(2,12,44,4)$. The first-fork survivor count 56 agrees in that pair of prime levels. The next layer retains which sibling subtrees can cancel.

## What survives at arbitrary fixed depth

**PROVED.** For each fixed $h≥1$ there is a finite set of bad primes outside which all counts of values other than $h$ are constant separately in the split and inert prime classes of $\mathbf Q(i)$. One explicit sufficient condition is $p>4·3^{4(h-1)}$.

Over $\mathbf Q(i)$ collect the set $S_h$ of inverse images of the six octahedral roots under all branch words of length strictly less than $h$, including the empty word. A parent outside $S_h$ has three distinct children at every fork visible to depth $h$, hence value $h$ by induction. For two genuinely different points of $S_h$, choose integral Gaussian representatives by applying inverse branch matrices to $(x,1)$ or $(1,0)$. Their entries have absolute value at most $3^{h-1}$ because the inverse matrices are unimodular with maximum absolute row sum at most 3. Thus their nonzero determinant has norm at most $4·3^{4(h-1)}$. Omitting prime divisors of these finitely many norms ensures that reduction identifies no two different points. The representatives stay unimodular.

For a parent in $S_h$, whether each child lands in a specified exceptional set $S_j$ at the next level is determined by membership of the parent in that branch's inverse image of $S_j$, already in $S_h$. Local equality of two children is determined by the original octahedral set and its three pair labels. Hence the reduced games have the same values at all exceptional points as in characteristic zero, by induction on the remaining depth. A split prime retains every exceptional point. At an inert prime, only the rational exceptional points descend: each nonreal point and its conjugate are distinct in $S_h$ and remain distinct after reduction. The generic root count then supplies the rest of the $p+1$ parents. This theorem is levelwise; it gives no uniform prime threshold over unbounded depths.

### Exact stable spectrum from three disjoint regions

**PROVED.** In the good-prime range above define $c_0=0$ and $c_j=j⊕(1+c_{j-1})$, using ordinary addition inside parentheses. The complete multiset of values different from $h$ consists of the following families; equal numerical values from different rows have their multiplicities added.

| Parents in the characteristic-zero model | Value at depth $h$ | Multiplicity at a good prime |
|---|---:|---:|
| Four real collision parents | $c_h$ | 4 |
| First hit of $0$ or $-1$ after $d$ moves, $1≤d<h$ | $d+c_{h-d}$ | $2·3^d$ |
| First hit of $i$ or $-i$ after $d$ moves, $0≤d<h$ | $d$ | $2·3^d$ if $-1$ is a square, otherwise 0 |

In particular exactly $3^h+1$ parents differ from height $h$ at a good inert prime, and exactly $2·3^h$ at a good split prime. For example $c_1,c_2,c_3,c_4=0,3,7,12$. At depth three the inert exceptional spectrum is 18 copies of 2, six of 4 and four of 7. A good split level has two additional zeroes, six additional ones and eighteen additional twos.

For the proof, work on the complex sphere before reduction. The open half-plane $H=\{\operatorname{Re}x>1\}$ is forward invariant: $|1/x|<1$ there, and all three children remain in $H$. No parent in $H$ is a collision point. All its depth-$j$ games therefore have value $j$. For an input $y$ with $\operatorname{Re}y<1$, its three inverse branches land in the following disjoint regions:
$$
 C^{-1}y=y-2\in\{\operatorname{Re}x<-1\},\qquad
 A^{-1}y=1/(2-y)\in\{|x-1/2|<1/2\},\qquad
 B^{-1}y=1/(y-2)\in\{|x+1/2|<1/2\}.
$$
These are exactly the three preimages of the open left half-plane $\operatorname{Re}y<1$. Their closures touch only at boundary points (on the sphere). For any site in one of the three open regions, its two other children lie strictly inside $H$. Thus only one branch can carry the defect of its selected descendant, and the two full neighboring branches have equal values and cancel. The new site has value one plus that of its exceptional child.

The four starting defects with real part less than one are $0,-1,i,-i$. None lies in the three open inverse regions. Their distinct inverse branches therefore generate four disjoint rooted ternary trees with precisely $3^d$ sites per root at distance $d$. This argument both rules out loops and separates different first hitting times. The only remaining collision roots are $1,\infty$, and their one-step inverse images are entirely among the four real collision roots. At $0,\infty$ the two children are $2,\infty$; at $1,-1$ they are $1,3$. Each has one child among the four real roots and one in $H$, hence all four have the common value $c_h$. The nonreal seed games have value zero at every depth by the leg-swap pairing. Adding one per unique incoming stem proves all entries of the table. Because $c_j=j$ would force $1+c_{j-1}=0$, no site counted there has the generic value. Every other site has a full ternary tree to the measured depth. Finally reduce the diagram by the injectivity argument above; only the two real trees and the real core descend at an inert prime.

**FINITE-EXACT boundary at 23.** The following partition has a constant multiset of child classes on each row, directly from the three branch formulas.

| Class | Addresses | Child classes with repetition after local address folding |
|---|---|---|
| I | $0,1,22,\infty$ | I, II |
| II | 2, 3 | III, III, III |
| III | 4, 5, 10, 13, 14, 17 | IV, IV, V |
| IV | 6, 7, 9, 16, 18, 19 | IV, V, V |
| V | 8, 11, 12, 15, 20, 21 | I, III, III |

Thus all six sites of IV have $g_h=h$ for all $h$, although only 6 and 19 are fixed by $J$. Here the unmarked local child counts provide additional cancellation not forced by the single projective involution.

Run the independent physical-edge mex checks and the arithmetic replay from the repository root:

```sh
python3 05-knowledge/results/nim39_fraction_dynamics_20261210/check_berggren.py
```
