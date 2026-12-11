# Rule 30 planar wiring: one crossing per bulk cell

**PROVED · Littlewood · 2026-12-11.** The Rule 30 dependency graph has asymptotically one unavoidable plane crossing per bulk cell, whether sampled in a square, triangle, hexagon, or circle. This is a property of the stencil's graph, not of how many sites are live. The usual row-ordered drawing has an exact crossing count, and a planar two-tick version of the same wiring needs four states at each local two-wire junction to preserve the two input bits.

The [rigid tournament cone](littlewood_rule30_rigid_strong_infinite_tournament_cone_20261211.md) stores these cells on arcs of a complete graph. Here the cells themselves are vertices and the wires are the causal dependencies. The one does not give a planar embedding of the other.

## Exact topological bounds for the cone

Write \(G_R\) for the undirected causal graph on \((x,t)\), \(0\le t\le R,\ |x|\le t\), with an edge from \((x,t)\) to \((x+j,t+1)\) for \(j\in\{-1,0,1\}\). At times \(t<R\) all three children lie in the cone. Hence
\[
 |V|=(R+1)^2,\qquad |E|=3R^2,\qquad
 \boxed{(R-2)^2\le \operatorname{cr}(G_R)\le R(R-1)\quad (R\ge2).}
\]
For the lower bound first drop the two degree-one endpoints of the final row. Deleting pendant edges does not change the crossing number, since they can be restored in tiny neighborhoods of their neighbors. A drawing with \(k\) crossings becomes planar after removing at most \(k\) edges. The remaining simple bipartite graph has at most \(2|V'|-4\) edges, so \(k\ge (|E|-2)-2(|V|-2)+4=(R-2)^2\). This uses the usual topological crossing number, not a drawing tied to the lattice.

For the upper bound put each row along a horizontal line and draw each wire as a straight segment to the next line. The only crossings in a band are the two opposing diagonals between adjacent columns. Such a pair exists once per adjacent pair of parents, so band \(t\to t+1\) contributes \(2t\) crossings. The sum is \(R(R-1)\).

In fact this upper count is **exact for row-strip drawings with fixed left-to-right order**: within the strip each such pair has interlaced endpoints on the strip boundary and must meet even if the wires curve; no endpoint-sharing is counted. It need not be exact for unrestricted drawings.

## Shape does not change the bulk price

For a fixed bounded convex region \(D\subset\mathbb R^2\) with nonempty interior, restrict the same graph to \(\mathbb Z^2\cap R D\). A disk, square, hexagon or triangular sector is allowed, including a convex crop inside the causal cone. Then
\[
 \operatorname{cr}(G[D,R]) = R^2\operatorname{area}(D)+O_D(R).
\]
To count vertices, cover lattice points with unit squares. Only squares in a fixed-width strip along the boundary can affect the area comparison, and the strip has area \(O_D(R)\). Counting the three forward edges per retained vertex loses only vertices in another fixed-width boundary strip. This gives \(|E|=3|V|+O_D(R)\), hence the same deletion lower bound gives \(R^2\operatorname{area}(D)-O_D(R)\). In the straight drawing each crossing corresponds to an integer unit square with all four corners retained. Complete unit squares likewise number \(R^2\operatorname{area}(D)+O_D(R)\). The leading constant is therefore the same in every crop, although boundary costs and the rule bits sampled by those crops can differ.

This is a count of the induced wiring, not a claim that an arbitrary crop can run with zero exterior data. A crop that cuts dependencies needs those inputs supplied as boundary data.

## An exact planar simulator, with its information sidecar

Place a buffer at each wire's midpoint, merging the two buffers at each crossing into one ordered-pair buffer. Split each full tick into two:
1. The parent row writes one bit into each private wire buffer and a pair of bits into each crossing buffer.
2. Each child reads its left, middle and right bits, using the designated coordinate when a buffer holds a pair, and applies \(a\oplus(b\lor c)\).

The resulting graph is planar: all old crossing points are vertices and no wire is rerouted elsewhere. There are exactly \(R(R-1)\) two-bit buffers and \(R^2+2R\) one-bit buffers. Counting the original cells too gives \(3R^2+3R+1\) vertices. In the terminology of the [eight marked path tiles](hardy_rule30_nested_odd_tournaments_two_chain_cone_20261211.md), the child still sees the same three-bit chart; a junction just carries two independent wires without taking their XOR, OR, or unordered multiset.

**Why four states are needed at this junction, for a universal simulator.** The two parents of a crossing are adjacent sites in the same row. For arbitrary initial data their pair can take all four values even when all initial bits except their distinct leftmost characteristic bits are fixed. Indeed, at site \((x,t)\) the initial bit at \(x-t\) enters by XOR and no earlier bit can enter: induct on \(t\), using the left predecessor's XOR dependence and the fact the other two predecessors start farther right. Solve the two specified outputs right-to-left. A single junction that must pass both outgoing wires exactly has to distinguish all four possible input pairs. Two binary states are not enough. This lower bound is for faithful local wire routing, not for every possible redesigned planar cellular automaton or for compressing a single already-known seed.

**Loss ledger.** Converting the crossing into an ordinary unmarked vertex hides which input follows which of its two outgoing edges. The ordered pair (or equivalent port labels) restores the rule. The result concerns a fixed dependency stencil and does not supply a lower bound on the time to compute Rule 30's center or on what a different simulator can do.

**Next test.** The two bounds leave only a linear difference in unrestricted crossing number. Find whether independent changes at the cone's rim can save a linear number of crossings over the row-strip optimum, while preserving the same labeled inputs without adding wires.

## Exact replay

The script enumerates crossed pairs independently of the midpoint buckets, checks the exact buffer counts, and runs both versions of the same update through depth 80.

```js
function check(R){
 const at=(t,x)=>x>=-t&&x<=t;
 let V=0,E=0,X=0,pair=0,single=0;
 for(let t=0;t<=R;t++)V+=2*t+1;
 for(let t=0;t<R;t++){
   const e=[], relays=new Map();
   for(let x=-t;x<=t;x++)for(let d=-1;d<=1;d++){
     const y=x+d;if(!at(t+1,y))throw Error("outside cone");
     e.push([x,y]); const m=x+y;
     if(!relays.has(m))relays.set(m,[]);
     relays.get(m).push([x,y]);
   }
   E+=e.length;
   for(let i=0;i<e.length;i++)for(let j=i+1;j<e.length;j++)
     if((e[i][0]-e[j][0])*(e[i][1]-e[j][1])<0)X++;
   for(const v of relays.values()){
     if(v.length===2){
       const [[x,y],[x1,y1]]=v;
       if(x!==y1||x1!==y)throw Error("not a cross relay");
       pair++;
     }else if(v.length===1)single++;else throw Error("too many wires");
   }
 }
 if(V!==(R+1)**2||E!==3*R*R||X!==R*(R-1)||pair!==X||
    single!==R*R+2*R||V+pair+single!==3*R*R+3*R+1)throw Error("counts");
 const f=(a,b,c)=>a^(b|c);
 function step(w){return Array.from({length:w.length+2},(_,i)=>
   f(w[i-2]||0,w[i-1]||0,w[i]||0));}
 let w=[1];
 for(let t=0;t<R;t++){
   const q=Array.from({length:w.length+2},()=>[0,0,0]), relays=new Map();
   for(let x=0;x<w.length;x++)for(let d=-1;d<=1;d++){
     const y=x+1+d,m=2*x+d;
     if(!relays.has(m))relays.set(m,[]);
     relays.get(m).push([y,1-d,w[x]]);
   }
   for(const wires of relays.values())for(const [y,k,b] of wires)q[y][k]=b;
   const next=q.map(v=>f(...v));
   if(next.join("")!==step(w).join(""))throw Error("local truth table");
   w=next;
 }
 return {R,V,E,X,pair,single};
}
for(let r=0;r<=28;r++)check(r);
console.log(check(80));
```
