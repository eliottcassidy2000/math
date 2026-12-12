# Erdős #40: exact two-shift pentagons at ordered caps 8–11

Let $a,b$ be distinct positive shifts, $g=\gcd(a,b)$, and let $R$ bound the **ordered** representation count $r_{A+A}(s)$ for an infinite set $A$ of positive integers. Write $(x,y)$ for limits of the fractions of a prefix $A\cap[1,N]$ with their $a$- and $b$-successors in the prefix. The same region describes subsequential limits.

* **$R=8,9$, $(a+b)/g>12$:** the region is $x,y\ge0, x+y\le1, 4x+y\le3, x+4y\le3$. Its upper vertices are $(3/4,0),(2/3,1/3),(1/3,2/3),(0,3/4)$.
* **$R=10,11$, $(a+b)/g>14$:** the region is $x,y\ge0, x+y\le1, 10x+3y\le8, 3x+10y\le8$. Its upper vertices are $(4/5,0),(5/7,2/7),(2/7,5/7),(0,4/5)$.

In both ranges common retention is exactly $1/2$. This continues the [cap 6–7 dissociated result](https://github.com/eliottcassidy2000/math/commit/4a43276cb1f0fa4dae1a14f01f531674061da682), but the extremizing bank now uses squares, not just paths. At $R=12$, a $3\times2$ rectangle already gives $(2/3,1/2)$ for sufficiently independent shifts, so the $x+y\le1$ facet genuinely breaks. These are overlap statements, not a solution to [Erdős #40](https://www.erdosproblems.com/40).

## From a cap to a finite square-lattice scan

Set $c=\lfloor R/2\rfloor$. For every fixed width $W$, all sufficiently late intervals of that width have ordered self-sum peak at most $c$. Otherwise, two disjoint intervals would repeat a bad normalized pattern, and the sums between the two copies would contribute at least $2(c+1)>R$, including both orders. This is the half-cap used in the [compatible-tile atlas](https://github.com/eliottcassidy2000/math/commit/b36b4c40cef502183c2f95116e10aedd0818275b).

The replay exhausts finite connected lattice subsets under unit steps in the two coordinate directions, up to translation only. At cap four the maximum size is 12, at cap five it is 14. This bounds the physical tail for **all** pairs of shifts, including resonant pairs. In detail, if a tail component has $n_0+1$ points with $n_0=12$ or 14, choose a connected subtree on $n_0+1$ points. It lies in some interval of width $W=n_0\max(a,b)$. Lift the subtree from one starting vertex via the signed unit step corresponding to each physical edge. The lift has distinct vertices (their projections are distinct) and is connected. Its sum peak is at most the physical peak $c$, because equal formal sums project to equal physical sums. The resulting lattice tile would occur at the empty $n_0+1$ level, a contradiction.

For a tail component of size $n\le n_0$, any additional physical edge would give its formal displacement minus a unit step as a relation of length at most $n$. The shortest nonzero relation has length $(a+b)/g$. Under the respective hypothesis the lifted tile therefore has exactly the two physical edge counts. The integer facet checks in the replay bound every component. They also bound prefix counts: intersect the tail with the prefix first and use its components, with the finite initial exception contributing a vanishing fraction. When needed, measuring a successor outside the prefix differs by at most a fixed number of points.

## All vertices coexist

The replay lists a single bank of five tiles for each cap. $B$ in the code encodes the first formal unit and $1$ the second. Every cross peak in each bank is at most $c$, and the bank profile list is exactly the origin and the four specified upper vertices. Projection creates no extra pair coincidences: equality of two projected sums from tiles $P,Q$ costs a relation of length at most $(|P|-1)+(|Q|-1)\le n_0$, and collision or extra unit edge within a tile costs at most $|P|\le n_0$. The rectangular witness at cap six uses the same argument.

For any desired mixture, choose a sequence of tile types with frequencies proportional to its desired *point* weights divided by tile sizes. Translate all projected tiles to lie in $[0,W']$ and place them at increasing centers $L5^i$ with $L>2W'+\max(a,b)$. Distinct unordered pairs of centers have distinct sums, separated by more than $2W'$; one block has cap $c$ and a pair of distinct blocks has ordered cap at most $2c$. No measured edge straddles blocks. Because block sizes are bounded, reading part of the last one does not change the limits. This realizes the entire pentagon, not only its convex outer bound.

Archive prompts: [two-bank spectral stability](./nemenyi_seam_two_bank_spectral_stability_20261211.md) motivated retaining the individual directions, and the [four-shift nonconvex example](./heraclitus_erdos40_nonconvex_four_shift_exposed_edge_20261212.md) made it necessary to check one *compatible* bank, not just vertex-wise existence.

## Literal JavaScript replay

All formal equalities here can be read using $B=1024$: the second coordinate of a displacement within a scanned size-$n$ connected tile is bounded by $n-1$, so even a sum-comparison has second-coordinate displacement of magnitude less than 32. Integer translations in the encoding coincide with formal translations on these sets. Every legal connected tile has a connected size-one-smaller subset (delete a leaf of a spanning tree), so the first empty level closes the search.

```js
const B=1024,steps=[-B,-1,1,B];
function normalize(A){
  A.sort((a,b)=>a-b);
  return A.map(x=>x-A[0]).join(",");
}
function peak(A,C){
  const h=new Map();let top=0;
  for(const a of A)for(const b of C){
    const v=(h.get(a+b)||0)+1;
    h.set(a+b,v);top=Math.max(v,top);
  }
  return top;
}
const edge=(A,d)=>A.filter(x=>A.includes(x+d)).length;
const cases=[
 [4,[1,2,6,19,56,124,192,184,100,48,24,8,0],
  [[0],[0,B,2*B,3*B],[0,B,B+1,2*B,2*B+1,3*B],
   [0,1,2,3,B,B+1],[0,1,2,3]],
  [[0,0,1],[3,0,4],[4,2,6],[2,4,6],[0,3,4]]],
 [5,[1,2,6,19,63,192,452,760,904,672,308,92,28,8,0],
  [[0],[0,B,2*B,3*B,4*B],[0,1,B,B+1,2*B+1,3*B+1,4*B+1],
   [0,1,2,3,4,B+3,B+4],[0,1,2,3,4]],
  [[0,0,1],[4,0,5],[5,2,7],[2,5,7],[0,4,5]]]
];
for(const [c,inventory,bank,vertices] of cases){
  let S=new Set(["0"]);
  for(let i=0;i<inventory.length;i++){
    if(S.size!==inventory[i])throw Error("level "+[c,i+1,S.size]);
    const T=new Set();
    for(const z of S){
      const A=z.split(",").map(Number),n=A.length,x=edge(A,B),y=edge(A,1);
      if(x+y>n || (c===4 ? 4*x+y>3*n || x+4*y>3*n
                            : 10*x+3*y>8*n || 3*x+10*y>8*n))
        throw Error("facet "+[c,n,x,y,z]);
      for(const p of new Set(A.flatMap(a=>steps.map(d=>a+d))))if(!A.includes(p)){
        const C=[...A,p];
        if(peak(C,C)<=c)T.add(normalize(C));
      }
    }
    S=T;
  }
  if(S.size)throw Error("nonempty terminal level");
  bank.forEach((A,i)=>{
    if(String([edge(A,B),edge(A,1),A.length])!==String(vertices[i]))
      throw Error("bank vertex");
    for(const C of bank)if(peak(A,C)>c)throw Error("incompatible");
  });
}
const P=[0,1,B,B+1,2*B,2*B+1];
if(peak(P,P)!==6 || edge(P,B)!==4 || edge(P,1)!==3)
  throw Error("rectangle");
```
