# Exterior witnesses can charge an exact retirement price to a marked repair

The [private-tip grid theorem](https://github.com/eliottcassidy2000/math/commit/7d5ea6c1ff87923e3b5db4646de1e3ec9fb6dc7d) supplies a large marked patch in the high-codegree region. [Nemenyi's packing and shift](https://github.com/eliottcassidy2000/math/commit/b7ab79a019719af576c20f57efc558825e637d7f) makes explicit why its bare grid splice fails with exterior witnesses. The result here supplies an adversarial realization: the exact marked graph, including all old tips, can be preserved while independently assigning a minimum deletion price to **each** proposed internal edge.

## A private gadget on a marked nonedge

Start with any graph in which every edge lies in exactly one triangle. Let P be its marked vertices. For every marked nonedge xy choose an integer L_xy≥0. For each of its L_xy units add a fresh vertex u adjacent to x and y, then support xu by a private triangle tip v and yu by a different private triangle tip w. The two old triangles are xuv and yuw. All these exterior vertices are distinct across units and pairs.

The resulting graph is still one-page: within each gadget, x and y are nonadjacent, and no other edges touch the new vertices. The graph induced on P has not changed. The marked pair xy gains exactly L_xy common neighbors, and distinct units have disjoint edge budgets.

## Exact lower bound on the price of internal edits

Now allow arbitrarily many deletions anywhere, but require every addition to join two vertices of P. Require each final edge to be in at least one and at most b triangles. Let I be the set of added marked edges. For xy∈I, at most b of its L_xy named exterior witnesses can survive as pages. To retire one named witness, at least one arm xu or yu must be deleted. Suppose it is xu. The private tip v has no possible new neighbor, and the old edges xv and uv have no possible triangle without xu. Both must be deleted too. Every retired witness therefore costs at least **three deletions**, on disjoint edge sets for distinct witnesses. The sharp universal upper bound from this resource is
```
net gain ≤ |I| − 3 Σ_(xy∈I) max(0,L_xy−b).
```
This does not assume that the old marked graph survives, or that old triangles elsewhere are deleted as complete units; it forces the unit deletion at these private arms.

The price is attained when the original marked graph is independent, I is a matching, and every selected pair has at least one gadget witness: retain min(L_xy,b) named witnesses, remove one arm triangle at each other unit, and add I. New edges have only the designated retained pages. Each retained exterior arm picks up at most one added page; for this sharpness construction take b≥2. Unselected gadgets remain one-page. Thus at b=2, assigning L_xy≥3 to every marked nonedge yields a host with **no profitable internal-only edit**, even allowing arbitrary exterior deletions. In a marked grid this can block every shifted spoke and every possible alternative tip-to-tip insertion at once.

**Scope.** This is not a bounded-gap extremizer construction. Its many private exterior vertices are far too sparse, and exterior *additions* or reusing vertices can escape the bound. It shows why high marked codegree plus a bare-grid diagram cannot by itself guarantee a page-retirement repair. To transfer a positive edit, one needs shared retirement resources or a movement of the edit into the exterior, not merely more copies of the same patch.

## Exact small replay

Enumerate all 2^6, 2^12 and 2^18 old-edge subsets for one prescribed insertion, including deletions that need not be whole triangles. At b=2 the best nets for L=1,2,3 are 1,1,−2.

```js
function replay(){
 const best=[];
 for(let L=1;L<=3;L++){
  const n=2+3*L,E=[];
  for(let j=0;j<L;j++){
   const u=2+3*j,v=u+1,w=u+2;
   E.push([0,u],[0,v],[u,v],[1,u],[1,w],[u,w]);
  }
  const pc=x=>{let q=0;for(;x;x&=x-1)q++;return q;};
  let max=-Infinity;
  for(let m=0;m<1<<E.length;m++){
   const A=Array(n).fill(0);A[0]=2;A[1]=1;
   for(let k=0;k<E.length;k++)if(m>>k&1){let [i,j]=E[k];A[i]|=1<<j;A[j]|=1<<i;}
   const w=pc(A[0]&A[1]);if(w<1||w>2)continue;
   if(E.some(([i,j])=>{if(!(A[i]>>j&1))return false;const t=pc(A[i]&A[j]);return t<1||t>2;}))continue;
   max=Math.max(max,1+pc(m)-E.length);
  }
  best.push(max);
 }
 return best;
}
if(replay().join()!=="1,1,-2")throw Error("retirement prices");
```
