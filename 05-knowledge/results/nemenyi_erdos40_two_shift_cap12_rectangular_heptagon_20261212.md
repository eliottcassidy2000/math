# Erdős #40: the rectangular two-shift regime at caps 12 and 13

For distinct positive shifts $a,b$ with $(a+b)/\gcd(a,b)>25$, the two-shift region at global ordered sum cap 12 or 13 is exactly the heptagon
\[
x,y\ge0,\quad 6x+y,x+6y\le5,\quad 3x+2y,2x+3y\le3,\quad x+y\le7/6.
\]
Its vertices are the origin and $(5/6,0),(7/9,1/3),(2/3,1/2)$ and their swaps. One compatible bank realizes all of them. Thus the common retention rises from $1/2$ at cap 11 to exactly $7/12$.

The new central facet is rigid: only the two orientations of the six-point rectangular tile attain it. Every other tail component has total retention at most $8/7$. Hence among points in a far-tail prefix with total retention at least $7/6-\epsilon$, at most a fraction $42\epsilon$ lies outside those rectangle components. At the common optimum both rectangle orientations have asymptotic point weight $1/2$. This is a profile theorem, not a density claim for Erdős #40.

## Proof and scope

Apply the half-cap and spanning-tree lift of the [cap 8–11 proof](./nemenyi_erdos40_two_shift_cap8_through11_exact_pentagons_20261212.md) at local ordered cap six. The scan below finds 511,303 connected square-lattice tiles up to translation and an empty size-26 level. Thus every sufficiently late shift component has at most 25 points, **whether or not the shifts are resonant**: any connected 26-point subset of the tail lies in an interval of width $25\max(a,b)$ and lifts along a spanning tree to a legal 26-point lattice tile. The shortest-relation assumption is only needed to match the two edge counts under projection and to preserve the realizing bank. A spurious physical edge on a size-$n$ lattice lift costs at most $n$ steps, and an equality of projected cross sums on the bank costs at most $8+8$ steps.

The census checks all five upper facets in integer arithmetic, verifies the two equality shapes and the sharp second bound, and checks the profiles and compatibility of one bank of seven tiles. The upper constraints average with point weights across the components. For the lower bound use rapidly separated tile centers and select tile frequencies inversely weighted by their sizes, as in the preceding proof. This realizes full-prefix limits. For stability, losing the rectangle property costs at least $7/6-8/7=1/42$ per unit of exceptional point weight; a finite initial discarded segment contributes $o(1)$ if one measures the original rather than the tail prefix. Along the facet the two orientations contribute first coordinates $2/3$ and $1/2$, so equality of the coordinates forces equal weights at the common optimum.

## Replay

The formal coding uses $B=1024$ and $1$ for the two steps. Coordinate differences have magnitude at most $25$ within an enumerated candidate; the coding introduces no sum collisions. When adding $p$, every new unordered pair sum $p+a$ is distinct from the others and from $2p$, so updating only against the old histogram is exact. Delete a spanning-tree leaf to see that growing connected tiles from singletons misses none.

```js
const B=1024,D=[-B,-1,1,B];
function key(A){
 A.sort((a,b)=>a-b);
 return A.map(x=>x-A[0]).join(",");
}
const e=(A,d)=>A.filter(x=>A.includes(x+d)).length;
const rect=[
 [0,1,B,B+1,2*B,2*B+1],
 [0,1,2,B,B+1,B+2]
];
const bank=[
 [0], [0,B,2*B,3*B,4*B,5*B],
 [0,1,B,B+1,2*B,2*B+1,3*B+1,4*B+1,5*B+1],
 ...rect,
 [0,1,2,3,4,5,B+3,B+4,B+5], [0,1,2,3,4,5]
];
const inventory=[
 1,2,6,19,63,216,736,2336,6488,15416,30796,50852,69248,
 78400,75440,63868,48168,32924,19984,10308,4288,1324,360,48,12,0
];
let S=new Set(["0"]),tight=new Set(),second=false;
for(let k=0;k<inventory.length;k++){
 if(S.size!==inventory[k])throw Error("inventory "+[k,S.size]);
 const T=new Set();
 for(const z of S){
  const A=z.split(",").map(Number),n=A.length,x=e(A,B),y=e(A,1);
  if(6*x+y>5*n||x+6*y>5*n||3*x+2*y>3*n||2*x+3*y>3*n||6*(x+y)>7*n)
   throw Error("facet");
  if(6*(x+y)===7*n)tight.add(z);
  else {
   if(7*(x+y)>8*n)throw Error("second facet");
   second ||= 7*(x+y)===8*n;
  }
  const h=new Map();
  for(let i=0;i<n;i++)for(let j=i;j<n;j++){
   const s=A[i]+A[j];h.set(s,(h.get(s)||0)+(i===j?1:2));
  }
  for(const p of new Set(A.flatMap(a=>D.map(d=>a+d))))if(!A.includes(p)){
   if((h.get(2*p)||0)<=5&&A.every(a=>(h.get(a+p)||0)<=4))
    T.add(key([...A,p]));
  }
 }
 S=T;
}
if(S.size||!second||tight.size!==2||!rect.every(r=>tight.has(key([...r]))))
 throw Error("rectangle rigidity");
const vertices=[[0,0,1],[5,0,6],[7,3,9],[4,3,6],[3,4,6],[3,7,9],[0,5,6]];
for(let i=0;i<bank.length;i++){
 const A=bank[i];
 if(String([e(A,B),e(A,1),A.length])!==String(vertices[i]))throw Error("vertex");
 for(const C of bank){
  const h=new Map();
  for(const a of A)for(const b of C){
   const v=(h.get(a+b)||0)+1;
   if(v>6)throw Error("cross peak");
   h.set(a+b,v);
  }
 }
}
```
