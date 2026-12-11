# Amortized crossing relays: from pentagon to Petersen, and the four-state obstruction

2026-12-11. The [four-state receiver-conflict board](gauss_crossing_relay_minimum_four_state_obstruction_census_20261211.md) needs four symbols for one relay, but has exact fractional chromatic number **8/3**. There is an explicit twelve-symbol code for two crossings, versus sixteen by concatenating one-shot codes. With one common message and a receiver allowed to ask for any one crossing while retaining only that crossing's original side information, the asymptotic fixed-length cost is log₂(8/3) bits per crossing. This is a block query model, not the adjacent no-vertical scheduling problem and not an arbitrary planar circuit lower bound.

## 1. An independently checkable four-state board

Index each crossing pair by 4a+b for a,b∈{0,1,2,3}. Use common row cut M=10 in bitmask notation (side U={0,2}, side V={1,3}), and column cuts (12,10,6,6). Two cells conflict when their same-row or same-column cut bits differ. As in the [relay coloring construction](shannon_rule30_crossing_relay_coloring_dictionary_20261211.md), the respective partitions are realized by the binary-valued rule that adds the two prescribed labels modulo two; rule outputs are not required to reproduce the full wires.

An independent set uses at most two cells per row, and any row using two lies within one side U or V. The two column bits on U identify all four rows, and so do the two on V. Thus at most one row can be doubled in each side, giving independence number at most six. Equality is attained.

For a short exact one-shot certificate, the sixteen independent sets of size six are two board symmetry orbits. One representative is the mask 5450, with complement containing the odd cycle (4,5,9,13,14,15,7). The other is 18597, with complement containing (4,8,9,13,12). A 3-coloring would use at least one class of six, since there are sixteen vertices. Neither kind of class leaves a bipartite complement, so three colors are impossible. Four colors are realized by (a+b) mod 4. The code below verifies the entire small independent-set and symmetry certificate, independently of the broader census.

The first orbit consists of eight size-six sets, each vertex occurring in exactly three. Weight every one of those sets by 1/3. This is a fractional coloring of weight 8/3, and the independence bound gives the matching lower bound 16/6. In particular one-shot four-symbol behavior is not preserved by fractionalization.

## 2. Query model and the operational rate

An input is a word of m crossing pairs. A single relay sends one deterministic common message. On request any one coordinate's receiver sees its own original center state and other outer input for that coordinate, but receives no extra side information from other coordinates. Two words cannot share a message exactly when there is a coordinate in which their crossing pairs conflict. Thus the block graph is the disjunctive (OR) power of the one-shot conflict graph. This precise query assumption matters: giving a receiver a full word of centers would instead change the block side-information problem.

Any independent set in the OR power has independent coordinate projections, so it has size at most 6^m. Products of base independent sets attain this. Hence the block alphabet needs at least (8/3)^m messages. Randomly choose a product of m sets from the displayed family of eight. Every fixed input belongs to this product with probability (3/8)^m. At most ceil((8/3)^m (m ln 16+1)) such independently sampled products suffice to cover all words by a union bound; convert a cover to a relay by assigning each word to any covering product. The rate is therefore exactly log₂(8/3). At m=2 the twelve explicit labeled products in the replay already cover the 256 words. No optimality of twelve at finite block length is asserted.

## 3. The geometric 3→5 comparison

The three-state single-crossing board of the [rook-graph relay classification](shannon_rule30_crossing_relay_coloring_dictionary_20261211.md) has an induced pentagon. If only those five crossing pairs are permitted, the alphabet is three one-shot, and the above block-query model has effective alphabet 5/2: all five independent pairs cover every vertex twice, and a pair is best possible. This pentagon is the degree-two diameter-two Moore graph. In the [Platonic Moore comparison](riemann_platonic_pentagon_petersen_frobenius_brauer_trade_20261211.md), the triangular, square and hexagonal tilings give face orders 3,4,6; the tetrahedron gives 3, cube and octahedron give 4, and the dodecahedron and icosahedron supply the genuine spherical fifth-turn. The five moving positions of that last rotation give the cubic diameter-two Petersen graph on disjoint pairs.

If Petersen itself is used as the conflict graph, its fractional effective alphabet is also **5/2**, for a different exact cover. Each of the five stars consisting of two-subsets through one fixed moving position is independent, and each vertex belongs to two stars. An intersecting family of two-subsets either has a common point (size at most four) or sits in a triangle (size at most three), so the lower bound is 10/4. Vertex-count doubling in the Moore step does not increase the fractional price in this query model. This compares two specified conflict graphs; it does not assert that their geometries are interchangeable or that the original three-state board has no constraints outside its pentagon.

The four-state binary-response board is different: it already contains odd cycles, but the surviving odd cycle after each largest independent set is the extra obstruction to three symbols. The separation 5/2 versus 8/3 is about the fractional query cost, not planar wire crossings, physical Rule 30, or the no-vertical marginal entropy schedule.

## 4. Every balanced four-row board has one of two fractional costs

The [balanced-family one-shot classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796964953484509) separates three from four relay symbols by which directions occur on the sides. Under the block-query model **that distinction disappears**. For a common horizontal split with four rows, both sides nonempty, and balanced vertical cuts, the effective alphabet is 2 if just one direction is used in total, and **8/3 for every mixed-direction board**, regardless of the number of columns.

Identify the rows with F₂². The three balanced cuts are its three nonzero linear forms, up to complement. Repeating the same column direction on the same side adds only nonadjacent twins: the graph retracts to one representative of each by identifying them. It suffices to consider the full 4×6 graph with each direction on each side. The following fixed eight sets give an explicit cover. Choose a distinguished row i and one side. On that side take the entire row i; on the other side and for each column, take the two rows whose cut bit is opposite to that of i. Each chosen set is independent, has nine cells in the full board, and any cell belongs to exactly three of the eight sets: once by being the distinguished row on its own side and twice by having the opposite bit from a distinguished row on the other side. Thus restriction gives fractional cost ≤8/3 throughout the family.

If at least two directions occur, one can choose one column from each side with different directions. Their eight cell vertices induce the Möbius ladder M₈: with index 2a+b and column masks 10,12, its cycle may be read as (0,1,5,4,6,7,3,2), with opposite chords. Its independence number is exactly three. An independent quartet would need one cell from each row. Each column then needs two rows in one half of its cut, but the chosen halves from two different directions intersect in one row, so cannot partition the four. The exhibited cycle graph also has independent triples. Its fractional lower bound is therefore 8/3, and the covering argument from §2 transfers directly to the block-query rate. If only one direction is present on both sides, the XOR of side and row-cut bit is a proper 2-coloring and one edge forces two.

The Möbius ladder here is not an additional Moore graph. It is a minimal common sub-observer of the mixed-direction family, including boards that need either three or four symbols in one shot. This explains why a pentagon alone gives the weaker lower bound 5/2 even when it is the most visible individual odd cycle.

## Replay

```js
const R=[10,10,10,10], C=[12,10,6,6];
const G=Array.from({length:16},()=>[]);
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let j=0;j<4;j++) {
 if((R[a]>>b^R[a]>>j)&1)G[4*a+b].push(4*a+j);
 if((C[b]>>a^C[b]>>j)&1)G[4*a+b].push(4*j+b);
}
const independent=m=>G.every((N,i)=>!(m>>i&1)||N.every(j=>!(m>>j&1)));
const count=m=>{let s=0;for(;m;m&=m-1)s++;return s};
const O=[5450,10405,20900,33370,42280,18965,23170,42065];
const J=[18597,34122,33882,22692,19077,42312,42072,23172];
const E=[...O,...J];
for(let m=0;m<65536;m++){
 if(count(m)>=6 && independent(m)!==E.includes(m))throw Error('independent '+m);
}
for(let i=0;i<16;i++)if(O.filter(m=>m>>i&1).length!==3)throw Error('fractional cover');
function perms(a){if(!a.length)return [[]];return a.flatMap((i,j)=>perms(a.filter((_,k)=>k!==j)).map(p=>[i,...p]));}
const P=perms([0,1,2,3]),auto=[];
for(const p of P)for(const q of P)for(const flip of [0,1]){
 const f=Array.from({length:16},(_,i)=>flip?4*p[i%4]+q[i>>2]:4*p[i>>2]+q[i%4]);
 if(G.every((N,i)=>N.every(j=>G[f[i]].includes(f[j]))))auto.push(f);
}
for(const [set,cycle] of [[O,[4,5,9,13,14,15,7]],[J,[4,8,9,13,12]]]){
 const orbit=new Set(auto.map(f=>f.reduce((w,j,i)=>w|((set[0]>>i&1)<<j),0)));
 if(orbit.size!==set.length||!set.every(m=>orbit.has(m)))throw Error('orbit');
 if(!cycle.every((i,k)=>!(set[0]>>i&1)&&G[i].includes(cycle[(k+1)%cycle.length])))throw Error('odd cycle');
}
const cover=[[0,4],[2,6],[7,5],[5,4],[3,6],[2,7],[7,0],[6,5],[1,2],[3,7],[1,3],[4,1]];
for(let i=0;i<16;i++)for(let j=0;j<16;j++)
 if(!cover.some(([a,b])=>(O[a]>>i&1)&&(O[b]>>j&1)))throw Error('two-block cover');
```
