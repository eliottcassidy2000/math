# Exact fault-tolerant query budgets for every regular tournament

[Shannon's forest criterion](https://github.com/eliottcassidy2000/math/commit/a46483695ce534554996447d8c394d6cf3c9aeef) resolves fixed noiseless arc reads on labeled regular tournaments. The full error-and-erasure budget is also exact. Each arc may have a fixed nonnegative integer number of read slots; faults are arbitrary changes or erasures on these slots. For odd $n\ge5$, let $M=\binom n2$, $D=2f+e+1$ for $f$ wrong and $e$ erased answers. The minimum total slots are
$$
\begin{array}{c|l}
 D & \text{minimum}\\ \hline
 1 & M-n+1\\
 3k,\ k\ge1 & kM\\
 3k+1,\ k\ge1 & kM+M-\lfloor n^2/4\rfloor\\
 3k+2,\ k\ge0 & (k+1)M-(n-1)/2 .
\end{array}
$$
In particular, if arcs cannot be queried twice, one erasure costs all but a matching, either two erasures or one wrong answer costs **all** arcs, and no stronger guarantee is possible. The optimal designs with repetition have the classifications below. These are fixed (nonadaptive) budgets, not the five-vertex adaptive query result.

## The distance is a weighted girth

Put $w_{ij}$ equal to the number of read slots for that arc. Two different regular tournaments differ on an Eulerian directed subgraph when oriented as in the first tournament: the score difference at each vertex is zero. Take any directed cycle therein. Conversely any undirected cycle of length $r$ can occur as a directed cycle in a regular tournament: on the cyclic tournament of order $n=2m+1$, choose $r$ positive jumps in $[1,m]$ with sum $n$ (possible because $r\le n\le rm$), and relabel the resulting distinct vertices. Reversing the cycle preserves regularity and changes only its edges. Hence the minimum distance between the readouts of *distinct underlying tournaments*, including possible distance zero, is precisely the minimum cycle weight in $K_n$. The elementary error/erasure condition is minimum distance at least $D$. For $D=1$ the zero-weight edges must form a forest, whose largest size is $n-1$.

## A two-vertex deletion solves the weighted triangle lower bound

All triangle weights must be at least $D$. If $D=3k$, averaging over triangles gives total at least $kM$, attainable by a uniform bank. For $D=3k+\ell$, $\ell=1,2$, take a minimum-weight edge $xy$, of weight $r$. If $r\ge k+1$ the whole weight is at least $(k+1)M$, above the asserted optimum. Otherwise, each other vertex $z$ owes $w_{xz}+w_{yz}\ge D-r$. Deleting the two endpoints thus saves weight at least
$$
        (n-2)D-(n-3)r\ \ge\ (2n-3)k+(n-2)\ell .
$$
Apply the same triangle lower bound on the $n-2$ remaining vertices, down to the base triangle of weight at least $D$. The resulting sums are exactly the two claimed budgets (the increments of the displayed formulas from $n-2$ to $n$ are the right-hand side).

For $3k+1$, take baseline $k$ on every edge, adding one to the within-part edges of a balanced bipartition. Every triangle gets an extra read, and every longer cycle already has weight at least $4k\ge3k+1$. For $3k+2$, add one everywhere outside a maximum matching. Any cycle of length $j$ has at least $\lceil j/2\rceil$ edges outside the matching, giving weight at least $kj+\lceil j/2\rceil\ge3k+2$. This gives upper bounds for the full cycle rule, not just triangles.

## Every optimum, including the two-extra-read case

For $D=3k$ equality forces every triangle sum equal $3k$. At $n\ge5$, fixing two vertices and comparing their triangles against pairs of remaining vertices forces all their incident differences to vanish: two such differences always sum to zero, and there are at least three remaining vertices. Hence all weights equal $k$.

For the other two residues, at any optimum the minimum weight is exactly $k$, or the deletion inequality would be strict. Subtract $k$ from every edge to obtain **residual** integer weights. For $3k+1$ the residual positive support hits every triangle. Mantel's theorem, together with equality of the weight budget, forces all positive residual weights to be one and the zero edges to be exactly a balanced complete bipartite graph.

For $3k+2$ the residual triangle weights are at least two, and for **each** residual zero edge $xy$, equality in the deletion bound gives
$$
                         w'_{xz}+w'_{yz}=2
                \qquad (z\ne x,y).
$$
The zero-edge graph has no triangles. Any zero-edge path $x,y,z,w$ of length three on distinct vertices must close to a zero-edge square: first $w'_{xz}=2$ from the two consecutive zeros, then $w'_{xw}=0$ from $zw$. It follows that its components are complete bipartite (a shortest odd cycle is impossible, and any shortest path between opposite sides must have length one). Include an isolated vertex as $K_{1,0}$. All same-side edges within a nontrivial component have residual weight two by a common zero neighbor. All edges between components have weight one: they have no common zero neighbor, so a higher weight could be lowered to one and still meet all triangle constraints, contradicting triangle optimality. Thus for components $K_{p_i,q_i}$ the residual weight is
$$
              M-\frac12\sum_i\big[p_i+q_i-(p_i-q_i)^2\big].
$$
It reaches the optimum exactly when all components are balanced except one with part sizes differing by one. For $k\ge2$ every cycle of length at least four meets the needed weight from the baseline alone, so all these designs work. For $k=1$ or $k=0$, a zero-residual square is forbidden; this restricts the components to matched edges and either one isolated vertex or one three-vertex star. These restrictions suffice: at $k=1$ only four-cycles could fail, and at $k=0$ a cycle inside the three-vertex star's component uses its weight-two chord, while a cycle crossing components uses at least two weight-one edges. Thus the repeated-read optimum distinguishes the first two noise levels from the general weighted regime.

## Replay

The script directly compares weighted cycle distances with distances across all 24 labeled regular five-vertex tournaments for 500 weightings. It also exhausts the residual triangle optima at order five, finding 70 in the two-extra-read class, of which 45 satisfy the full cycle constraint at each of $D=2,5$.

```js
const n=5,V=[0,1,2,3,4];
const E=V.flatMap(i=>V.filter(j=>i<j).map(j=>[i,j]));
const M=E.length,id=(u,v)=>E.findIndex(([a,b])=>a===Math.min(u,v)&&b===Math.max(u,v));
const regs=[],cycles=new Set();
for(let z=0;z<1<<M;z++){
 const d=Array(n).fill(0);E.forEach(([u,v],i)=>d[(z>>i&1)?u:v]++);
 if(d.every(x=>x===2))regs.push(z);
}
function walk(start,p,mask){
 if(p.length>=3)cycles.add(mask|(1<<id(p.at(-1),start)));
 for(const u of V)if(u>start&&!p.includes(u))
   walk(start,[...p,u],mask|(1<<id(p.at(-1),u)));
}
for(const v of V)walk(v,[v],0);
const weight=(mask,w)=>w.reduce((s,x,i)=>s+(mask>>i&1)*x,0);
let seed=0x54f50d11,checks=0;
function rnd(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;}
for(let j=0;j<500;j++){
 const w=E.map(()=>rnd()%5);
 const A=Math.min(...[...cycles].map(c=>weight(c,w)));
 let B=Infinity;for(let i=0;i<regs.length;i++)for(let k=0;k<i;k++)
   B=Math.min(B,weight(regs[i]^regs[k],w));
 if(A!==B)throw Error("distance");checks++;
}
const tri=[...cycles].filter(mask=>E.reduce((s,_,i)=>s+(mask>>i&1),0)===3);
let opt=0,valid2=0,valid5=0;
for(let z=0;z<3**M;z++){
 let a=z;const w=E.map(()=>{const b=a%3;a=(a-b)/3;return b});
 if(w.reduce((s,x)=>s+x,0)!==8||!tri.every(c=>weight(c,w)>=2))continue;
 opt++;let no4=true;
 for(const c of cycles)if(weight(c,w)===0)no4=false;
 if(no4)valid2++;
 const wt=w.map(x=>x+1);if([...cycles].every(c=>weight(c,wt)>=5))valid5++;
}
console.log({regular:regs.length,cycles:cycles.size,checks,opt,valid2,valid5});
```
