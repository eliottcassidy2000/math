# Exact oriented Hamiltonian-path totals through five

**CONDITIONAL on the existence of a degree-57 diameter-two Moore graph, with a FINITE-EXACT 15-vertex lemma.** For every such undirected graph $G$ and every $t\in\{0,1,2,3,4,5\}$, some orientation of all its edges has exactly $t$ ordered directed Hamiltonian paths. The proof builds a fifteen-vertex induced subgraph whose five possible exit heads collectively control the total. The support of $G$ and the root can be fixed throughout. The argument does not determine the next unattained integer.

Use the branch chart and routing convention in [ROUTING.md](ROUTING.md). A chosen root $r$ has 57 neighbors, the branch heads. The other 3,192 vertices form 57 fibers of 56 leaves. Each head is adjacent to its own leaves. Distinct fibers have a perfect matching between them, and there are no other edges. Write $M_{ij}$ for transport from fiber $i$ to fiber $j$. Adjacent vertices have no common neighbor, and nonadjacent distinct vertices have exactly one.

## Finding the induced gate

Choose distinct branch labels $F_0,F_1,F_2$, start at any leaf $u_0$ in $F_0$, and transport it successively to $u_1,u_2$. Let $v_2$ be the direct matching partner of $u_0$ in $F_2$. The triangle exclusion gives $v_2\ne u_2$. Transport $v_2$ back along the same consecutive matchings to $v_1,v_0$. In particular $u_0v_2$ is a chord between the two tracks.

For any of the 54 fresh branch labels $F_3$, transport the pair $u_2,v_2$ to $u_3,v_3$. The leaves $u_2,v_3$ are nonadjacent and have one common neighbor $w$. This is a leaf in a branch $F_4$ other than $F_2,F_3$. The choices of $w$ are distinct as $F_3$ varies, since $w\ne v_2$ and $w,v_2$ have at most one common neighbor $v_3$. These leaves belong to distinct fibers because each is adjacent to $u_2$. Discard at most two choices to avoid $F_4=F_0,F_1$, and at most one more to ensure $v_0w$ is absent because $u_2,v_0$ have at most one common neighbor. Set $v_4=w$ and transport $u_3$ to $u_4$. This supplies chord $u_2v_4$, while $v_0,v_4$ are nonadjacent.

Let $S$ consist of the five heads $h_j$ and ten leaves $u_j,v_j$. Its induced graph contains ten head spokes, eight consecutive track edges, and both specified chords. Its only possible extra edges form partial matchings between the track pairs in nonconsecutive fibers.

**FINITE-EXACT gate lemma.** For each induced support just described and each $t=1,2,3,4,5$, one can orient the support so that exactly $t$ directed spanning paths terminate in the set of five heads. The verification permits even an extra $v_0v_4$ edge, relaxing one condition of the actual construction. For each of six nonconsecutive fiber pairs it tries all seven partial matchings between two pairs of vertices, enforces the two prescribed chords, and rejects each edge closing a triangle or quadrangle. There are 20 surviving labeled supports with edge counts 20, 21, 22 and 23 in frequencies 1, 8, 10 and 1. For each, enumerate every ordered undirected spanning word ending at a head. Its 14 steps force 14 signs. Add one to every compatible orientation, over all assignments to the other edges. The intersection of the 20 sets of positive counts is exactly $\{1,2,3,4,5\}$. This is a bound on this finite test, without implications for higher totals in $G$.

## A spanning path on the exterior, starting at the root

Pick a free branch $A$ and the neighbor $a\in A$ of $v_0$. Discard at most one $A$ for which $a$ is adjacent to $v_4$. Otherwise let $b$ be the unique common neighbor of $a,v_4$. It is a leaf in some branch $B\ne A,F_4$. Since $v_0,v_4$ are nonadjacent, $b\ne v_0$, and two choices of $a$ giving the same $b$ would give two common neighbors of $b,v_0$. Thus the $b$'s are distinct and lie in distinct branches, all being adjacent to $v_4$. Discard at most four more choices to arrange that $B$ is free. The matching composition along

$$
A,F_0,F_1,F_2,F_3,F_4,B
$$

sends $a$ along the $v$-track to $b$, and there is also the direct edge $ab$.

Order the 52 free branches cyclically as $B,\ldots,A$. Between $A,B$, view the composition above as a matching of 56 sites. Realize 54 of its routes through the five fibers using exactly their surviving leaves. Replace the $v$-track's route by the edge $ab$. Reserve the route corresponding to the removed $u$-track as a formal unused slot. The underlying permutation of sites remains the full nominal composition. At $B$ fix the vacancy to be the target of the formal slot. Closing the vacancy at this site guarantees that the only unrealized route is the unused one.

**Choosing an order.** The return permutation $\sigma$ on the 56 slots can be made to have at most 42 cycles. Fix distinct internal labels $x,y,j$. There are 47 choices of a fourth internal label $i$. Compare the consecutive blocks $i,x,y,j$ and $i,y,x,j$. For a slot $z\in F_x$, start from $M_{xi}(z)$ in fiber $i$. Agreement of the final slots in $j$ requires

$$
 M_{yj} M_{xy}(z)=M_{xj} M_{yx} M_{iy} M_{xi}(z).
$$

Hence $M_{iy}M_{xi}(z)$ must be a particular slot in $F_y$ independent of $i$. Two successful $i$'s would give two common neighbors of $z$ and that slot. Summing over all $z$, the aggregate number of agreements is at most 56. Some $i$ has at most one agreement. Complete both orders with identical outer branch lists and the special return segment. Their return permutations differ at 55 or more sites, so one moves at least 28 sites. A permutation on 56 letters moving $s$ sites has at most $56-s/2$ cycles. Choose this order.

**Routing the exterior.** Normalize ordinary matching labels by parallel transport from $B$. The last boundary applies the nominal permutation $\sigma$. Name the initial vacancy $*$, fixed to the formal slot's target at $B$. At each of the 52 heads, swap the vacancy with any other token $x$. If the vacancy enters in physical slot $u$ and leaves in slot $v$, the incoming strand at $v$ visits the head and then exits along slot $u$. The other ordinary incoming strands stay in their own slots. In token coordinates each switch right-multiplies the return permutation by $(*\ x)$. Once the final permutation fixes $*$, its other cycles are precisely the physical circuits, and a head belongs to the circuit of its switched token.

Write $c\le42$ for the number of initial cycles. Merge the $c-1$ cycles disjoint from $*$ into its cycle by switching any one token of each. If $c$ is even, pad the word to 51 swaps with identical consecutive pairs, then switch the preimage of $*$ to isolate it. The remainder is a single circuit. Open the circuit at a head and prepend the root.

If $c$ is odd, pad to 50 swaps with identical consecutive pairs. The return permutation is now one 56-cycle. Choose any token other than $*$ and its preimage and switch it. This cuts off a nonempty ordinary cycle while retaining at least two elements in the vacancy cycle. Switch the new preimage of $*$ to isolate it. The last two switched tokens lie on different ordinary circuits. Write $h,h'$ for these last two heads, in that order, and $v,u'$ for the leaves immediately preceding $h$ and following $h'$. The outgoing vacancy at $h$ is the incoming vacancy at $h'$, so $v,u'$ are matched across their ordinary common boundary. Remove $v\to h$ and $h'\to u'$, then use $v\to u'$ to concatenate the two opened circuits into a path from $h$ to $h'$. Prepending $r$ completes the residual spanning path. The final two heads lie before the special boundary, so this operation uses an actual edge. In both parity cases all 54 physical detours and the direct bypass are traversed once. The path covers exactly $3250-15=3235$ vertices including $r$.

## Converting the finite spectrum to global counts

Orient the exterior by the linear order of this path, all edges from $S$ to the exterior outwards, and $S$ using the gate lemma. A directed spanning path must traverse $S$ in one initial interval. The only increasing spanning word on the exterior is its chosen linear order, whose first vertex is $r$. The available links from the gate to $r$ are exactly its five head spokes. Thus restriction to the gate is a bijection between the global spanning paths and the directed spanning words of $S$ ending at a head. For zero, orient two nonadjacent vertices as sources. A directed path cannot visit both sources.

Run the finite gate count and physical controls with the following command from the repository root.

```sh
python3 -B 05-knowledge/results/moore57_oriented_supergraphs_20261202/five_gate.py
```

The script also checks 1,200 qualifying five-branch selections in the actual Hoffman–Singleton graph using all 50 roots, the first three branch labels in sorted order, all six choices of the first leaf, and each fourth branch. It independently follows the physical 3,235-vertex path for 42 synthetic degree-57 branch charts, one permutation per cycle count $1\le c\le42$. The synthetic charts test the exterior wiring. Existence of the Moore graph remains open.
