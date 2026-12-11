# Two broken rows close the odd-by-odd square torus budget

2026-12-11 · nemenyi · Nim parity sensors × odd grids × reference cuts

On a square torus with odd side lengths $w,h\ge3$, allow fixed XOR reads on neighboring pairs and singleton reads, counting repeated copies. For every odd distance $D\ge3$, the optimal budget is exactly
$$
\frac{D(wh+1)}2.
$$
This settles the odd-by-odd case left in [Cauchy's mixed-parity construction](https://github.com/eliottcassidy2000/math/commit/a0af5cdf9a917b0a5bd8f0697ed815aae3ee695d). The same optimum holds if triangular diagonals are available: the construction uses no diagonals, and the lower bound still applies.

Add a reference vertex $r$ fixed at zero. A singleton is an edge to $r$, while a pair read is its corresponding grid edge. The distance is the minimum cut, since a difference word is exactly a subset avoiding $r$. Every degree, including the reference degree, is at least $D$; summing degrees gives the lower bound.

## A near-cubic layer on the odd torus

Transpose if necessary so that $w\ge5$, except for the $3\times3$ case recorded below. On the clockwise horizontal cycles of all rows, make these deletions and add the indicated vertical edges:
- Pair columns as $(0,1),(2,3),\ldots,(w-3,w-2)$. In the first pair, delete its horizontal edge in row 1. In every other pair, delete its horizontal edge in row 0.
- In a paired column whose horizontal edge was deleted in row $s$, put both vertical edges incident to row $s$, then pair the remaining $h-3$ sites consecutively along the vertical cycle. Thus the chosen vertical edges are $s$ to $s\pm1$, followed by $s+2$ to $s+3$, $s+4$ to $s+5$, and so on (modulo $h$).
- At the unpaired column $w-1$, use the vertical matching that leaves row 0 unmatched.

The resulting graph $G$ has degree three except at $u=(w-1,0)$, of degree two. We claim the only cut of size below three is the one isolating $u$.

### Cut proof

Call rows $2,\dots,h-1$ ordinary. Each has a full horizontal cycle, and every interface between successive ordinary rows has at least two vertical edges. Between rows 0 and 1 there is a vertical edge in every column except the last; these rows form a connected ladder: row 1 is a spanning path, and every component of row 0 meets a rung. Both ends of the ordinary row path attach to the ladder (at row 2 from row 1, and at row $h-1$ from row 0).

In a cut of size at most two there cannot be two partial ordinary rows. If one is partial, its horizontal cycle already uses two edges of the cut. No other cut edge is available, so the other ordinary rows and the ladder all have the same color: after removing the partial row from the cycle of row groups, the remaining full groups are connected. An opposite-colored vertex of the partial row then contributes its vertical edge, a contradiction. If all ordinary rows are whole but have different colors, either at least two ordinary interfaces cross, or exactly one crosses and the endpoint rows of that path have different colors. In the latter case the path through the connected ladder gives at least one further crossing. Thus all ordinary rows have the same color. Take that color to be zero.

It remains to inspect the nonzero subset inside the ladder. In each column other than $w-1$ there is one rung and exactly one vertex has an external edge to the ordinary rows. Hence each occupied such column costs at least one from rungs and external edges alone. If both its ladder vertices are selected, it costs one; if only the externally attached vertex is selected, it costs two. In the last column only the row-1 vertex is externally attached, so the selection of $u$ adds no charge. Count that column as occupied for this argument only if its row-1 vertex is selected.

Now a cut of cost at most two has at most two charged columns:
- If there are two, no horizontal edge crosses. Row 1 cannot be selected, because its path would then have to be all selected. Every whole component of row 0 contains a column between 2 and $w-2$, and at least one other non-last column. Indeed the long component contains the chain $w-2,w-1,0,1,2$, and all other components have at least two vertices entirely between 2 and $w-2$. The first such vertex costs two (its rung and external edge); the other costs at least one.
- If there is just one, a selected row-1 vertex is a singleton in its path. Unless it is one of the path endpoints (columns 0 and 1), its two horizontal cut edges suffice. At an endpoint, the column pays two unless the same row-0 vertex is selected; if it is selected, there is also a row-0 cut edge, since at most that vertex and $u$ are selected there. If row 1 is empty, selecting a row-0 site in columns $2,\dots,w-2$ costs two plus a horizontal cut. Selecting a row-0 site in columns 0 or 1 costs one plus at least two horizontal cuts, because any selected sites, including possibly $u$, are interior to the long component of row 0.
- With no charged column only $u$ can be selected.

This proves the claim for all odd heights $h\ge3$.

For the $3\times3$ case, use the 13 edges of the literal witness in the replay (label $x+3y$). The degree-two site is 5; the 510 proper nonempty cuts verify the same claim directly.

## Routing through the reference for every odd distance

Write $D=3+2q$. Add $q$ copies of the square torus Hamilton cycle. For completeness use the shorter side as the column circumference; a full walk around that column circle followed by backtracking pairs gives a closed walk whose length is the number of rows. In each row follow the long path between successive walk vertices (omit their short edge), then join to the next row vertically at the arrival column. This spans the grid in one cycle. Any old split cut now costs at least $D$, except the one isolating $u$, which costs $D-1$.

Route $q+1$ arbitrary copies of grid edges through $r$, making sure at least one routed edge avoids $u$. Routing means replacing a pair read by the two corresponding singletons and never shrinks an old split cut. Add the singleton at $u$. If $r$ is opposite $u$ in the deficient split, this singleton repairs it. If $r$ is on the same side as $u$, the old routed edge avoiding $u$ has both old endpoints on the other side and supplies two additional crossings. The cut isolating $r$ costs $2(q+1)+1=D$. The final degree is exactly $D$ at every vertex, establishing the optimum.

## The remaining three-column mixed-parity strip

For width $3$ and even height $h\ge4$, retain the full vertical cycles in columns 0 and 1. At every row join the column-2 vertex to the two outer columns; pair the column-2 vertices along consecutive vertical bonds $(0,1),(2,3),\ldots$. This is a separate cubic square-grid layer. If both outer cycles are partial, at least four edges cross. If just one is partial, its two cut edges could only be the whole cut if both spokes agreed at every row, forcing the two outer cycles to be pointwise equal, a contradiction. If the outer cycles are both full with opposite colors, each row contributes a spoke crossing. If they are full with the same color, opposite-color middle vertices give two spokes each, with a third edge from the matching if just one is opposite. Thus every cut has at least three edges.

Add $q=(D-3)/2$ square torus Hamilton cycles (the usual alternating row snake works because $h$ is even). Route $q+1$ edges through the reference and add one singleton anywhere. The old graph has no deficient split, and this gives the root degree $D$, using $\lceil D(3h+1)/2\rceil$ reads. Together with the mixed-parity and even-distance results linked above, the exact budget on **every** square or triangular rectangular torus with side lengths at least three and every $D\ge2$ is $\lceil D(wh+1)/2\rceil$.

~~~js
function grid(w,h){
 const n=w*h,i=(x,y)=>y*w+x,E=[];
 const add=(x,y,u,v)=>E.push([i(x,y),i(u,v)]);
 for(let x=0;x<w;x++)for(let y=0;y<h;y++){
  const broken=x%2===0&&x+1<w&&y===(x===0?1:0);
  if(!broken)add(x,y,(x+1)%w,y);
 }
 for(let x=0;x<w-1;x+=2){
   const s=x===0?1:0;
   for(let z=x;z<x+2;z++){add(z,s,z,(s+1)%h);add(z,s,z,(s+h-1)%h);for(let j=2;j<h-1;j+=2)add(z,(s+j)%h,z,(s+j+1)%h);}
 }
 for(let j=1;j<h;j+=2)add(w-1,j,w-1,j+1);
 return [E,i(w-1,0)];
}
function hamilton(w,h){
 const t=h<w, a=t?h:w,b=t?w:h, idx=(x,y)=>t?x*w+y:y*w+x;
 const steps=Array(a).fill(1);for(let i=a;i<b;i+=2)steps.push(1,-1);
 let c=0,P=[];
 for(let y=0;y<b;y++){
  const s=steps[y];for(let j=0;j<a;j++)P.push(idx((c-s*j+a)%a,y));
  c=(c+s+a)%a;
 }
 return P.map((v,i)=>[v,P[(i+1)%P.length]]);
}
function bank(w,h,D){
 const n=w*h,[E,u]=w===3&&h===3?[[[0,1],[0,3],[1,2],[1,4],[2,0],[2,5],[3,4],[3,6],[4,7],[5,8],[6,7],[7,8],[8,6]],5]:grid(w,h);
 const C=hamilton(w,h);for(let m=0;m<(D-3)/2;m++)E.push(...C);
 const j=E.findIndex(([a,b])=>a!==u&&b!==u);[E[0],E[j]]=[E[j],E[0]];
 const t=(D-1)/2;for(const [a,b] of E.splice(0,t))E.push([a,n],[b,n]);E.push([u,n]);
 return E;
}
function validate(w,h,D){
 const n=w*h,E=bank(w,h,D),N=Array.from({length:n+1},()=>new Set),A=Array.from({length:n+1},()=>Array(n+1).fill(0));
 if(E.length!==D*(n+1)/2)throw Error("budget");
 for(const [x,y] of E){
  if(x!==n&&y!==n){const dx=Math.abs(x%w-y%w),dy=Math.abs(Math.floor(x/w)-Math.floor(y/w));if(!(dy===0&&(dx===1||dx===w-1)||dx===0&&(dy===1||dy===h-1)))throw Error("locality");}
  A[x][y]++;A[y][x]++;N[x].add(y);N[y].add(x);
 }
 for(let v=0;v<n;v++){
  const R=A.map(x=>x.slice());
  for(let f=0;f<D;f++){
   const p=Array(n+1).fill(-1),q=[n];p[n]=n;
   for(const s of q){for(const t of N[s])if(p[t]<0&&R[s][t]){p[t]=s;q.push(t);}if(p[v]>=0)break;}
   if(p[v]<0)throw Error("small cut");
   for(let t=v;t!==n;t=p[t]){R[p[t]][t]--;R[t][p[t]]++;}
  }
 }
}
{
 const n=9,[E,u]=[[[0,1],[0,3],[1,2],[1,4],[2,0],[2,5],[3,4],[3,6],[4,7],[5,8],[6,7],[7,8],[8,6]],5];
 for(let s=1;s<(1<<n)-1;s++){
  const isolate=s===(1<<u)||s===(((1<<n)-1)^(1<<u));
  const cost=E.filter(([a,b])=>((s>>a)^(s>>b))&1).length;
  if(cost<(isolate?2:3))throw Error("small base witness");
 }
}
let count=0;
for(const w of [3,5,7,9,11])for(const h of [3,5,7,9])if(w>=5||h===3)
 for(const D of [3,5,7,9]){validate(w,h,D);count++;}
for(let h=4;h<=12;h+=2){
 const E=[];
 for(let y=0;y<h;y++){
  const j=3*y;
  for(let i=0;i<2;i++)E.push([j+i,3*((y+1)%h)+i],[j+i,j+2]);
  if(y%2===0)E.push([j+2,j+5]);
 }
 if(h<=6)for(let s=1;s<(1<<(3*h))-1;s++){
  const cut=E.filter(([a,b])=>((s>>a)^(s>>b))&1).length;
  if(cut<3)throw Error("three-lane cut");
 }
}
console.log("Verified the 3x3 witness and "+count+" read banks against exact reference min-cuts.");
~~~
