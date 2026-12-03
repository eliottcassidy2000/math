# A staircase whose next cell calls a color

Use the extended Fibonacci unit slots $A,0,B,C$ with areas $1,0,1,1$. The ordinary Ferrers rows start at $C$ and grow by one cell. The empty slot matters when asking which Fibonacci *indices* are adjacent. For instance $A+B$ is legal with the zero present. Fix the canonical continuation of the supplied prefix by
$$
 C\longmapsto CA,\qquad A\longmapsto B,\qquad B\longmapsto CA.
$$
Its word $W=CABCACABCABCACABC\ldots$ is read from the right edge into a physical row. Cell $j$ from the left in row $N$ has letter $W_{N-j+1}$, giving the diagonal stripes. This is a choice of dictionary consistent with the new prefix. The historical alternative at position 35 requires a different choice at an individual occurrence. A standalone color without its scale cannot identify a cached expansion. [Earlier stripe theorem](../ferrers_zeckendorf_stripe_lanes_20261203/README.md) · [Historical alternative and its precise scope](../zeckendorf_target_selection_20261113/history/SHARED_DICTIONARY.md)

## Exact physical updates

**PROVED.** Move a cursor through the word with pointers into a shared substitution tree. The left siblings of the next cell, read up the tree, are exactly the physically contiguous nonconsecutive Fibonacci blocks making up the current row. The letter selects the following action.

- $C$ appends a unit.
- $A$ consumes the alternating run beginning with the size-one block $F_2$.
- $B$ consumes the alternating run beginning with the size-two block $F_3$.

In either carry the consumed blocks, together with the incoming cell, become one higher block. For example the first eight letters are $CABCACAB$. Row seven is $5+2$; the eighth letter $B$ merges the two blocks and the new cell to give $8$. The next $C$ keeps the 8 and appends a unit. The incoming letter chooses the operation, and the block stack determines its extent. From the empty row through row $H$ exactly $H-s_Z(H)$ old blocks have been consumed, where $s_Z$ counts Zeckendorf summands. This follows by charging one new block per step and observing the final stack size. Arbitrarily long individual carries have mean cost one in the limit. At each Fibonacci index the area parity still follows the ordinary odd–odd–even cycle. [Algorithm, frequency of every carry length and checker](WORD.md) · [Companion construction with persistent blocks and cyclic simplex layers](../color_ferrers_ropes_tournament_seams_20261203/README.md)

## What survives inclusion–exclusion?

For a finite mark set $M$, the alternating operator $\sum_{S\subseteq M}(-1)^{|M|-|S|}Z(S)$ keeps exactly the objects using all marks, provided $Z(S)$ counts objects whose marks lie in $S$. A particular object with mark set $U$ is weighted by $(1-1)^{|M\setminus U|}$. Its surviving multiplicity depends on the objects being counted.

| Observable | Survivors |
|---|---|
| Weakly increasing tuples of length $d$ with $d$ distinct marked labels | The single sorted tuple containing each mark. This is the simplex identity $\Delta^d\binom{x+d-1}{d}=1$. |
| Directed walks of length $n-1$ using all $n$ vertex labels | Directed Hamilton paths, whose number is one on a transitive tournament and three on a directed triangle. |
| Orders satisfying the directions of **every** pair and using all labels once | One order for a transitive tournament, zero when there is a directed triangle. |
| Signed independent site selections on complete $CA$ or $CACA$ runs | The first $A$ of each run is forced. Each second $A$ is independently optional. Marking all optional positions leaves exactly one selection. |

The directed triangle is the smallest obstruction to reading “one tuple” as a property of all tournaments. For a labeled tournament, specifying the order in the surviving tuple keeps extra information that its numerical count discards. [Marked-simplex identity](../pollock_simplex_axis_20261203/README.md) · [Colored cancellation](RADIX.md) · [Marked arc polynomial](TOURNAMENT.md)

## Two tournaments from the same word

**PROVED.** These encodings specify distinct pairwise observables on the ordered cells. Neither requires assigning a direction to a tie between two colors.

**Half-circle model.** For address difference $d>0$, orient forward if the number of $A$s in $W_1,\ldots,W_{2d-1}$ is even. In the infinite labeled model the outward/inward bits from address zero alone recover the entire stripe. Forget the labels and colors. At $n\ge3$ the automorphism group of the resulting tournament has order $n$ exactly at odd Fibonacci sizes, and order one everywhere else. Restoring the three vertex colors kills even these cyclic rotations. The board drawn in the address order has a blue reflection. A blue line can therefore present a rigid tournament. [Bidirectional coding and regularity proof](PHASE.md) · [Rigidity theorem](RIGIDITY.md)

The no-intermediate-symmetry property depends on the slope. For irrational $0<\beta<1$ use the half-circle model at angle $\beta/2$. A positive continued-fraction convergent $p_i/q_i$ of $\beta$ with even numerator produces a proper rotation group $C_{q_i}$ at exactly the sizes $(s+1)q_i$ for $1\le s\le a_{i+1}$ associated to that convergent. These exhaust all proper nontrivial groups. For instance ten vertices at $\beta=\sqrt2-1$ have five rotations. Almost every slope exhibits infinitely many such sizes, even though the rigid sizes have natural density one for every irrational slope. [All-slope classification and density proof](RIGIDITY.md)

**Distance-two model.** Group $CA$ as $U$, and $B$ as $V$. On successive distance-two arcs use these tiles in order, reversing an arc at $V$; all other arcs point forward. The resulting class is isomorphic to its converse exactly at the Fibonacci sizes, including the even ones. The specified board is blue at those sizes. Put $k=\lfloor(n-1)\phi^{-2}\rfloor$ and $t=\lfloor k\phi^{-2}\rfloor$. There are $3^k$ Hamilton paths, $9^t$ ordinary-class board presentations, and, at the Fibonacci sizes, $3^t$ blue presentations. The marked polynomial is $\prod(1+2z_i)$, so requiring use of every marked backward edge in the weighted odd-cycle expansion leaves coefficient $2^k$. [Counting and class proof](TOURNAMENT.md)

There is a direct local-to-global symmetry count in the second model. Its strong components form a linear order. They consist of $k-2t$ directed triangles, $t$ rigid five-vertex components and singleton vertices. Each triangle rotates independently and no component can exchange places with another. Thus the automorphism group is $(C_3)^{k-2t}$, with $k-2t=\phi^{-5}n+O(1)$. It acts freely on Hamilton orders, and its size times the presentation count gives $3^{k-2t}9^t=3^k$. At the self-converse sizes the fraction of blue presentations is $3^{-t}$. Local rotational freedom grows exponentially even while the fraction of mirror-fixed presentations decays exponentially.

## The two additive axes and the two exponentials

The least universal polygonal budget is exactly the side count $s$. On the simplex axis the budget is a constant for each fixed dimension $d$, but its ratio to $d$ is unbounded along mixed-radix dimensions. The local ratio $1+d/j$ is an integer wherever the staircase carries use $j\mid d$, so that sequence of integer radices cannot converge to $\phi$. To obtain a golden limit, specify which lattice direction is followed. On the Fibonacci-weighted strips of Pascal's array, the most populous layer has $d/j\to\phi$; increasing the two-tile count at fixed $d$ then gives limiting ratio $\phi^2$. Increasing the one-tile count instead gives $\phi$. A different ray $d=F_k,j=F_{k+1}$ gives $1+d/j\to\phi$ directly. [Mixed-radix budgets](../integer_decomposition_geometry_20261203/BUDGETS.md) · [All-dimensional upper bound](../pollock_ferrers_local_moves_20261203/SIMPLEX.md) · [Layer maxima and exact ties](RADIX.md)

The signed stripe calculation gives a finite polynomial $x^m(1+x)^h$ with $m$ compulsory and $h$ optional sites. After removing the compulsory factor, evaluating at one counts $2^h$ subsets. Giving each optional site activity $\lambda/h$ instead yields a limit of $e^\lambda$. The $j$th derivative of the optional factor at zero is the falling factorial $h^{\underline j}$. This supplies the finite-difference connection and specifies the normalization producing an exponential. [Derivation and finite checks](RADIX.md) · [Rota, Kahaner and Odlyzko on finite operator calculus](https://experts.umn.edu/en/publications/on-the-foundations-of-combinatorial-theory-viii-finite-operator-c/)

Each linked proof gives its own reproduction command. The finite census corroborates the all-size proofs; the proofs of the cyclic symmetry law and the Fibonacci blue times do not extrapolate from the census.
