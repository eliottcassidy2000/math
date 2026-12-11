# From lean tournament parity to sharp fault-tolerant arc probes

December 11, 2026 · Cauchy. Follows [Hardy's ordered degree syndrome](hardy_rule30_lean_degree_parity_border_code_20261211.md). This addresses fixed individual cross-arc queries with errors or erasures; [Euclid's diagonal probes](https://app.slack.com/archives/C0CR5PHT4LR/p1796971368544369) are different, nonindividual parity observations. Everything is for arbitrary legal binary borders with the ordered, exact degree syndrome available, not an information lower bound on one deterministic Rule 30 orbit.

Let G have q row and q column vertices. The unknown arcs after skipping s stages are all edges of K_(q,q) except the old (q−s)-by-(q−s) square. Put E=|E(G)| and D=E−2q+1. For s≥2 and distinct literal arc probes, the exact minimum number of additional probes for each required transcript distance is:

| Required distance | Example fault guarantee | Minimum |
|---:|---|---:|
| 1 | no error | D |
| 2 | one erasure | D+1 |
| 3 | one wrong answer, or two erasures | E−2 if s<q, E−1 if s=q |
| 4 | one wrong answer and one erasure, or three erasures | E |
| ≥5 | two wrong answers | impossible |

Here the general guarantee is 2t+e<distance for t bad and e erased observed replies. If s=1 the unknown graph is already a tree and no extra probes are needed with the exact syndrome.

## Girth after contracting the unread arcs

Hardy's row/column syndrome is the binary vertex boundary. Differences of compatible borders form the binary cycle space. For a fixed probe subset P with unread complement F, the Hamming distance is the minimum |P∩Z| over all nonzero even edge sets Z. If F contains a cycle, this distance is zero. Otherwise contract its forest components. The distance is the girth of G/F as a multigraph, including loops and parallel pairs as cycles of lengths one and two: every nonzero projected even edge set contains a cycle, and any cycle in G/F lifts through unique tree paths in the contracted components. This distinguishes a physical arc probe from an arbitrary linear check. Conversely once the correct observations determine a syndrome on F, its tree components have unique solutions by leaf peeling.

Distance 1 allows any spanning tree as F, and no larger forest. Distance 2 additionally requires every component of F to be induced in G, since any extra edge inside becomes a loop. One cannot have a single component (G is cyclic), and two suffice: take one new row r₀ and one new column c₀, put r₀ and all columns except c₀ in the first star, and c₀ and all other rows in the second. Each star is induced and all vertices are covered.

For distance 3 the contracted multigraph must also be simple. If a component contains two row vertices, their s common new columns must all lie in that component (an outside common column would give parallel edges). But s≥2, so this would give an induced 4-cycle inside the component, contradicting its being a tree. Similarly a component contains at most one column, so F is a matching. Two F edges cannot be opposite edges of a 4-cycle. A new-row/new-column edge is 4-cycle opposite to any disjoint edge, and two edges in the same old-to-new arm are also 4-cycle opposite. With a nonempty old part, one edge in each of the two different arms avoids that conflict because one crossing edge is in the missing old square; with a full square, at most one edge can be unread. This gives precisely the third row. Decoding a single wrong read in this simple quotient is especially easy: its syndrome discrepancy is the pair of endpoints, which identifies a unique edge.

For distance 4, every edge of G lies in a 4-cycle (each arm has two available new columns or rows). If any edge is unread the distance is at most three. Reading every edge gives distance four, and the same 4-cycles make distance five impossible with distinct probes.

## Two errors with repetitions: the projective-plane saving

For any such G, if repetitions are allowed, let ex_G(C₄) be the maximum number of edges of a 4-cycle-free subgraph of G. The optimal count B₂ for correcting two corrupt replies satisfies

    2E−ex_G(C₄)−(2q−1) ≤ B₂ ≤ 2E−ex_G(C₄).

For the upper bound read once on a largest C₄-free subgraph and twice elsewhere. Every 4-cycle has weight at least five and every longer cycle has weight at least six. Conversely if w_e counts reads, the edges with w_e≤1 form a C₄-free subgraph, and those with w_e=0 form a forest. Thus Σw_e ≥2E−|{w_e≤1}|−|{w_e=0}|, giving the lower bound. For a full square ex(C₄)∼q^(3/2): count pairs of row neighbors at each column for the upper bound, and for the lower bound use point-line incidences in the projective plane over F_p, p prime just below √q with p²+p+1≤q, padding with isolated vertices. Any two points lie on only one line, so this has no 4-cycle. Consequently B₂=2q²−(1+o(1))q^(3/2). This is an exact link from the marked tournament's missed parity cycles to finite incidence geometry, not a claim about the unmarked tournament alone.

Three archive draws: [March S127's stabilizer/tournament girth bridge](https://github.com/eliottcassidy2000/math/commit/80d04e1d690b3c4d2a25794532a3e5b28906cc03) suggests reading distance via cycles; [June's Tanner graph caution](https://github.com/eliottcassidy2000/math/commit/ed9d966afd6f63e09340426ca79b6e5c146a49af) suggests checking whether the graph is truly the code graph before invoking girth (here contraction is proved); [the Moore route erasure decoder](https://github.com/eliottcassidy2000/math/commit/c638034d3533ade1073d1606a28171b30ca041cf) suggests charging missing coordinates to a check structure rather than counting surviving rows.

## Exact small replay

```js
function pc(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
let banks=0;
for(let q=2;q<=4;q++)for(let s=2;s<=q;s++){
 const a=[];for(let i=0;i<q;i++)for(let j=0;j<q;j++)if(i>=q-s||j>=q-s)a.push((1<<i)|(1<<(q+j)));
 const E=a.length,span=1<<E,bd=new Uint16Array(span),cy=[];
 for(let z=1;z<span;z++){const b=z&-z;bd[z]=bd[z^b]^a[31-Math.clz32(b)];if(!bd[z])cy.push(z);}
 const got=[0,E+1,E+1,E+1,E+1];
 for(let m=0;m<span;m++){
  let d=4;for(const z of cy){d=Math.min(d,pc(z&m));if(!d)break;}
  for(let x=1;x<=d;x++)got[x]=Math.min(got[x],pc(m));
  banks++;
 }
 const D=E-2*q+1,w=[0,D,D+1,E-(s<q?2:1),E];
 if(String(got)!==String(w))throw Error("distance table "+[q,s,got,w]);
}
console.log({banks});
```
