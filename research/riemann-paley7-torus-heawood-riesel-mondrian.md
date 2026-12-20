# The seven-vertex Paley torus: a literal triangular/hexagonal bridge

## 1. The cyclic triangles are the faces of a torus

Orient $i\to j$ on $\mathbb Z/7$ when $j-i$ is $1,2,$ or $4$. Take the full graph as the one-skeleton and fill **only cyclic triples**. The only multiset of three allowed steps summing to zero mod 7 is $\{1,2,4\}$. The faces are therefore the translates of $F=\{0,1,3\}$ and $G=\{0,1,5\}$; taking an arbitrary clique complex would give a different answer.

Here is an explicit geometric realization. Give $\mathbb Z^2$ its triangular tiling with directed edge steps $(1,0),(0,1),(-1,-1)$. Take the quotient by the index-seven lattice
$$
L=\{(s,t):s+2t\equiv0\bmod 7\}=\langle(7,0),(-2,1)\rangle.
$$
The three directed steps descend to 1,2,4. The two triangular face orbits descend to $F,G$ (the other prototype can be written $\{0,2,3\}$, a translate of $G$). There are 7 vertices, 21 edges, and 14 faces, with each local link a 6-cycle. Thus this is a triangulated torus, not just a graph with Euler characteristic zero. Its dual is a hexagonal torus map. In fact it is the **Heawood graph**: $F+i$ is adjacent to $G+i+\{0,2,3\}$ (one edge for each shift); the six ordered differences of $\{0,2,3\}$ are precisely the six nonzero residues. Consequently any two same-shore vertices have exactly one common neighbor, the cyclic Fano incidence construction.

This extends the archive's [marked tournament topology](../05-knowledge/results/tournament-refinement-mobius-three-cycle.md) in a different direction. The reachability topology retains only the ordered strongly connected components: a strong tournament gives the indiscrete topology, and a transitive full tournament gives a chain topology, **not** the discrete topology. To see the full discrete-to-indiscrete spectrum, add arcs one at a time starting with the empty digraph, using the topology of upward-closed reachable sets. Topologies coarsen as arcs are added; the final Paley tournament is indiscrete in this model. Thus the same tournament gives a torus by marked triangles and a one-point Kolmogorov quotient by reachability. Neither can substitute for the other.

## 2. A checkerboard of elliptic traces, and a two-step symmetry stabilization

For each marked root triple $R$ take $E_R:y^2=\prod_{r\in R}(x-r)$ over $\mathbb F_7$. In the archive's [marked Paley formula](cauchy-bsd-paley-marked-triples-local-euler-factor.md), $a_7=4(I-O)$, where $I$ counts vertices dominating every root and $O$ counts vertices dominated by every root. Translation preserves both counts. Directly $F$ gives $a_7=+4$ and $G$ gives $a_7=-4$. Every one of the 21 transitive triples has trace 0: for a transitive triple the formula reads $a_7=-8O$, and Hasse's bound forces $O=0$. So the local trace colors **exactly the two shores of the Heawood dual**. The two face types give inverse Euler factors $1\mp4X+7X^2$. This is local over $\mathbb F_7$, not a global rank or RH result.

The order-21 affine group $H=\mathbb F_7\rtimes\{1,2,4\}$ acts on the directed tournament. There cannot be more automorphisms: the stabilizer of a vertex acts on its three out-neighbors, which form a directed 3-cycle. If it fixes them individually, the three in-neighbors have distinct adjacency fingerprints to those out-neighbors, so it is trivial. The abstract automorphism group of $H$ is $\operatorname{AGL}_1(7)$, of order 42: its characteristic 7-translation subgroup is sent by any automorphism to itself via a scalar; the scalar action on that subgroup forces the quotient action to be trivial; changing the lift of an order-three scalar is achieved by a translation. The same argument with the full scalar group shows $\operatorname{AGL}_1(7)$ is centerless and all its automorphisms are inner. Thus the tournament's group has a literal tower $21\to42\to42$, unlike the [divergent tower](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf) from the preceding note. Its newly admitted nonsquare scalars reverse all arcs and exchange the $+4$ and $-4$ face types. This sign is erased by every even symmetric power, as in the [preceding note](riemann-riesel-obstinate-divergent-tower-symmetric-sign.md). The topology that forgets reachability marks all the way to indiscrete forgets even the order-21 symmetry group: every permutation preserves that topology.

## 3. The 3-to-5 winding needs a real order-five clock

For a Euclidean regular incidence type $\{p,q\}$, $1/p+1/q=1/2$, giving $\{3,6\},\{4,4\},\{6,3\}$. Above this line the five spherical types are $\{3,3\},\{3,4\},\{4,3\},\{3,5\},\{5,3\}$. The *valency versus girth* distinction matters: the diameter-two Moore transition is from $C_5$ (valency 2) to Petersen (valency 3), both of girth 5. A pentagonal skeleton can acquire an extra spoke per vertex without its girth changing. The dodecahedron is an actual Platonic bridge: the antipodal quotient on the dodecahedral skeleton $G(10,2)$ is $G(5,2)$, Petersen, as seen directly by reducing the outer and inner subscripts modulo five (outer step 1, inner step 2, plus the spokes). See the archive's [projective Petersen face pools](petersen-face-pools-all-fixed-fault-budgets.md) and [Frucht–Graver–Watkins](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/groups-of-the-generalized-petersen-graphs/33EC7C273E8897088CEE71060A3659CD). The flat torus above uses $(3,6)$ and its hexagonal dual, not the positive-curvature pair $(3,5)$.

In the [Riesel wheel](riemann-riesel-obstinate-divergent-tower-symmetric-sign.md), divisor 7 gives an actual period-three phase, while divisor 5 gives period **four**, not five. Divisor 31 gives an actual period five. Overlay the two clocks as the marked curve $t\mapsto(t/3,t/5)\bmod \mathbb Z^2$ in a torus with chosen meridian and longitude. As $t$ runs modulo 15 it makes one embedded primitive $(5,3)$ curve, giving the $(3,5)$ torus knot up to exchanging names of winding coordinates. This embeds the *phase model*, not the Riesel graph as a canonical knot. The [Catalan torus-knot archive](../05-knowledge/results/catalan_torus_knot_fixed_field_20261129/README.md) uses the different link-of-a-singularity construction: $y^2=x^3$ has trefoil link, and the compact smoothing $y^2=x^3+c$ is elliptic for $c\ne0$. Replacing $(2,3)$ by $(3,5)$ changes the smoothing genus to four: the three-sheeted map to the fifth-power coordinate has five finite points of index 3 and one at infinity, so Riemann–Hurwitz gives $2g-2=-6+6(2)=6$. This is why the same torus-knot language does not identify a $(3,5)$ smoothing with an elliptic curve.

There is an exact arithmetic limit to the new clock. The four-clock tower subwheel leaves classes 11 and 19 modulo 24. Each has five lifts modulo 120; a prime-31 congruence, when active, hits exactly one lift of each because $\gcd(5,24)=1$. So 8 of the 10 holes still survive (all ten if that guard is inactive). The period-five coordinate changes the marked geometry but cannot repair the two original holes by itself.

## 4. Mondrian: a second, literal forgetting map

The [24-tile square](https://github.com/platers/mondrian-problem) uses an equal-area and shape-distinctness certificate in the square coordinate model. The [hexagon construction](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon) instead maps three squares by affine maps into rhombi in a triangular lattice; its 126-tile witness uses three disjoint 42-shape inventories. The affine area scaling is controlled, but shape distinctness across the three rhombi is an extra condition, not a consequence of torus duality or the Euler relation.

The [42-rectangle four-way example](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/four-way-junction) supplies a local invariant: keep only contacts of positive edge length among tiles 12, 13, 35, 39 and their induced graph is $C_4$ in the witnessed quadrant order. Allow point contact and it becomes $K_4$; in the intersection nerve all four have the same common point, so the four vertices span a 3-simplex. This is not a change to the geometric tiling. It is a change to what the observer retains. The construction's exact alignment is the arithmetic identity $(5/24)(24/25)=1/5$ between its named inside/outside cuts; neither contact graph proves that equality. This is the square-grid analogue of keeping the Paley trace color or the Riesel guard phase instead of trying to recover it from an unmarked quotient.

### Short replay of the Paley counts

```js
const e=(i,j)=>[1,2,4].includes((j-i+7)%7);
const A=[...Array(7).keys()], census={};
for(const i of A) for(const j of A) for(const k of A) if(i<j&&j<k){
  const r=[i,j,k];
  const a=4*A.filter(x=>!r.includes(x)).reduce((t,x)=>t+
    Number(r.every(y=>e(x,y)))-Number(r.every(y=>e(y,x))),0);
  const cyc=Number(e(i,j)&&e(j,k)&&e(k,i)||e(j,i)&&e(k,j)&&e(i,k));
  const key=[cyc,a]; census[key]=(census[key]||0)+1;
}
if(census["0,0"]!==21||census["1,4"]!==7||census["1,-4"]!==7||
   Object.keys(census).length!==3) throw Error(JSON.stringify(census));
```
