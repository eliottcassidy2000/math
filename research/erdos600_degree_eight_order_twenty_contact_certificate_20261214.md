# Erdős #600: every cap-one graph on 20 vertices gains at cap two

A cap-one graph here has exactly one triangle on each edge; the improvement retains between one and two pages on every resulting edge and strictly gains edges at the same order. This extends [Parmenides’s order-19 theorem](https://github.com/eliottcassidy2000/each-problem/blob/b2657d66f8228ff07dc6074c1e615a5370cedf3a/erdos-600/exterior-page-graph-and-degree-eight-insertion-obstruction.md) by one order. It concerns the actual graphs, but it is not the asymptotic Erdős #600 gap.

## The only new contact profile

Suppose that a cap-one graph of order at most 20 blocks single-edge insertion (every nonedge with positive codegree has codegree at least three). By the cited degree bound, a vertex of degree at least ten needs at least 21 vertices. So a new case must have a vertex v of degree eight with its four matched link pairs and up to eleven exterior vertices. For each exterior x write t(x)=|N(x)∩N(v)|. Every t(x) is either zero, three or four: v and x are nonadjacent, and at most one endpoint of each link pair can contact x.

The exterior page graph J of Parmenides has degree t(x) at x, with each incident edge marked by its unique shared link contact. In particular every individual link vertex has an even number of exterior contacts. Removing t=0 vertices does not change any contact statistic, or any edges/degrees of J. If at most ten active exterior vertices remain, the order-19 *rooted argument* applies directly to these data (pad with isolates); it does not require deleting vertices from the original cap-one graph. Thus there are eleven active vertices. Let F be the number of four-contact vertices and I the number of three-contact vertices. Then
```
F + I = 11,
6F + 3I ≥ 48.
```
For coordinate i let a_i be the number missing link pair i. That pair sees 11−a_i contacts, even because each endpoint sees an even number. Hence each a_i is odd, and I=Σa_i is 4 or 6. If I=6, the second inequality is equality, so each two-coordinate projection has exactly eight observations: two for each endpoint-pair combination. For any i≠j this gives 11−a_i−a_j=8, hence every pair sum is three, impossible for odd a_i. Thus F=7, I=4 and exactly one partial word misses each coordinate.

## The seven full words are distinct

At most 12 incidences can connect the seven full vertices to partial vertices, so J has at least (28−12)/2=8 full–full edges. The allowed full–full word changes flip three of the four coordinates, forming a four-cube after a linear change of basis. Each cube-edge fiber is a matching because its common contact labels the move. Layer the full words by multiplicity: if they are not distinct, the largest layer has at most six, and the total has seven. A cube induced on six vertices has at most seven edges: a bipartition of sizes 1+5 gives at most four from degree four; 2+4 gives at most six since two cube vertices have at most two common neighbors; 3+3 cannot have eight since this would give two vertices with the same three neighbors. For a largest layer of size five, at most six edges there and one in the remaining two; for a largest layer of size four, at most four there and at most two in the remaining three. When all layers have size at most three, each has fewer edges than vertices. Therefore duplicate words cannot yield eight edges.

## Exact contact certificate

The replay below enumerates the distinct seven-word sets with at least eight allowed cube edges. It assigns one partial word for each missing coordinate, tests the 24 required cross-pair marginals and the eight even contact totals. Exactly 64 assignments survive, in the fully labelled coordinate system. **Every one has four incidences (x,u) with no possible exterior partner y at all**: any such partner would have to satisfy A(x)∩A(y)={u}. This failure is earlier than matching consistency or exclusion of all-exterior triangles.

```javascript

const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const E=Array.from({length:16},(_,w)=>Array.from({length:4},(_,i)=>w^(15^(1<<i))));
const full=w=>Array.from({length:4},(_,i)=>1<<(2*i+((w>>i)&1))).reduce((a,b)=>a+b);
const phi=Array.from({length:4},(_,i)=>[...new Set(Array.from({length:16},(_,w)=>full(w)&~(3<<(2*i))))]);
const keys=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)keys.push((1<<(2*i+a))|(1<<(2*j+b)));
const masks=Array.from({length:256},(_,w)=>keys.flatMap((q,i)=>(w&q)===q?[i]:[]));
const S={sets:0,margins:0,parity:0};let W=[];
for(let B=0;B<65536;B++)if(pop(B)===7){
 let ws=Array.from({length:16},(_,w)=>w).filter(w=>(B>>w)&1);
 if(ws.reduce((a,w)=>a+E[w].filter(v=>(B>>v)&1).length,0)<16)continue;
 S.sets++;
 let A=ws.map(full),counts=new Uint8Array(24);A.forEach(v=>masks[v].forEach(i=>counts[i]++));
 function extend(i){
  if(i===4){if(counts.some(n=>n<2))return;S.margins++;
   const lists=Array.from({length:8},(_,i)=>A.flatMap((m,j)=>(m>>i)&1?[j]:[]));
   if(lists.some(xs=>xs.length%2))return;S.parity++;

   let fail=A.flatMap((a,x)=>Array.from({length:8},(_,u)=>u).filter(u=>((a>>u)&1)&&lists[u].every(y=>y===x||(a&A[y])!==(1<<u))).map(u=>[x,u]));
   if(!fail.length)throw Error("candidate partners all present");
   W.push({A:A.slice(),fail});return;
  }
  for(const w of phi[i]){A.push(w);masks[w].forEach(q=>counts[q]++);extend(i+1);masks[w].forEach(q=>counts[q]--);A.pop();}
 }
 extend(0);
}
if (JSON.stringify(S)!==JSON.stringify({sets:688,margins:10144,parity:64})
    || W.some(w=>w.fail.length!==4)) throw Error("certificate mismatch");
console.log(S);
```

The exact test ran: 688 sets, 10,144 assignments passing marginals, 64 passing endpoint parity, zero with every incidence having a partner. For example, using low-order bits for the first link pair, the first remaining configuration has full bitmasks 86,89,101,106,150,153,165 and partial masks 168,162,138,42. Each of its first four full words contains contact bit 6, but no exterior partner shares just that bit.

Therefore no no-insertion component of order at most 20 has degree eight. The [degree-six classification and repairs](https://github.com/eliottcassidy2000/each-problem/blob/b06eb30a29eb59e9ff62ad3a2485ab76e31b0f84/erdos-600/cap-one-degree-six-doily-insertion-obstruction.md) then give same-order improvement at every order from 4 through 20 inclusive. No assumption of connectedness or regularity for the input is needed.

## Cross-topic checks used in the proof

- [Fibonacci-box K4 matchings](https://github.com/eliottcassidy2000/math/blob/c348170fd7158ae032f137b281c82f9bdb1277ac/07-reflections/fibonacci-boxes-farey-and-the-k4-matching-triple-opus-20260728.md): the matching hides a mark in the order of the endpoints. Here the four matched pairs become coordinates while the individual endpoint remains a page mark; the arithmetic triple itself is not an inference about graphs.
- [Lonely Runner pairwise projections](https://github.com/eliottcassidy2000/math/blob/965150f5d42b1460a7f440150edbe3a8d698126f/05-knowledge/hypotheses/INDEX.md): cheap two-coordinate reads can shrink a high-dimensional search without certifying simultaneous realization. In this graph, all 24 marginals pass even for the 64 doomed profiles.
- [October unit-connector screen](https://github.com/eliottcassidy2000/math/blob/452d14a7b36b3e105910b8653c2d782485db2d6e/04-computation/experiments/three_step_connectors_20261018/three_step_search.py): when partners are constrained classwise, look for an empty candidate fiber before attempting selection. Here the empty fiber is an exact disproof, not an extrapolation from a restricted unit search.
- [Joint switch legality atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md): the charge is on individual marked contacts; neither the total number of potential contacts nor balance of their projection determines legality. The threshold-20 profile fails before the joint matching problem. Order 21 has a wider profile and may need the actual coupled matchings.
