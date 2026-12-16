# The one-hole 27-cell Moore core is impossible

**Conditional, computer-assisted.** In the negative-contact core of a hypothetical independent 397-set in the edge grid, a 27-cell core cannot have exactly one hole in its clean 5×5 rectangle. Combined with the [no-hole test](https://github.com/eliottcassidy2000/math/blob/d8fc3e22159202eef95488ea379e11f30d6613ad/research/moore57-397-coclique-27-full-clean-rectangle.md), a 27-cell core now requires two holes. No claim is made about two holes, larger cores, or Moore-57 existence.

Use the [contact reduction](https://github.com/eliottcassidy2000/math/blob/0ffed0813e78e79a2b07fd73bc0762704a98859a/research/moore57-397-coclique-rigid-negative-contact-core.md) and the [one-hole wing-path lemma](https://github.com/eliottcassidy2000/math/blob/27048feb936452232e2f490185cc79188cbfc609/research/moore57-negative-core27-one-hole-wing-path.md). Each clean line contains exactly five core cells: at least five by its head equation, and six would give six disjoint closed neighborhoods of size at least five in a 27-cell graph. With a single hole at (0,0), this rules out both two-row-wing and two-column-wing profiles. There are precisely a row wing at row 0, a column wing at column 0, and one doubly dirty vertex z.

As in the wing-path lemma, z is adjacent to both wings: if at most one were adjacent, there would be at most five total neighbors, since a wing consumes a clean-axis slot. The remaining four neighbors of z form a transversal of the inner 4×4. Normalize it to the diagonal. The z-neighbor degrees are 5,5,4,4,4,4. Its radius-two ball is full; the 20 diagonal-off rectangle cells each have a unique parent among the six neighbors, with branch sizes 4,4,3,3,3,3. Sibling cells must differ in both coordinates; each must also differ from its parent in both. The off-rectangle positions in the replay use different fresh row and column names whenever the forced adjacencies require them.

## The local veto

Each of the twenty leaves needs at least three other leaf neighbors: degree is at least four, its parent is unique, and no other distance-one vertex from z is available. For candidate leaf edge xy, the leaves cannot have the same parent (triangle); x and y must differ in both coordinates, and x must differ in both from the parent of y and conversely (no same-line two-paths). Three neighbors of a leaf must be pairwise different on each axis. This does not try to choose edges simultaneously anywhere.

The following exact enumeration generates all normalized named parent layouts by minimum remaining domain. Of 14,976 layouts, 138 meet the relaxed condition of three individual candidates at each leaf. In all 138, some leaf cannot choose three candidates with distinct rows and columns. Thus there is no legal chart, even without checking compatibility between different leaves' choices. The counts include simultaneous relabelings on the inner 4×4.

```js
function branchCount(test){
const V=[[-1,-1],[0,5],[5,0],...[1,2,3,4].map(i=>[i,i])];
for(let i=0;i<5;i++)for(let j=0;j<5;j++)if(i!==j)V.push([i,j]);
const E=V.slice(7);
const rem=[4,4,3,3,3,3],rows=Array(6).fill(0),cols=Array(6).fill(0),a=Array(20).fill(-1);
const [R,C]=[E.map(x=>1<<x[0]),E.map(x=>1<<x[1])];
const D=E.map(([i,j])=>Array.from({length:6},(_,p)=>p).filter(p=>i!==V[p+1][0]&&j!==V[p+1][1]));
let nodes=0,layouts=0,passed=0,found;
function rec(k){
 nodes++;
 if(k===20){layouts++;if(test(V,a)){passed++;if(!found)found=a.slice();}return;}
 let m=-1,opts;
 for(let i=0;i<20;i++)if(a[i]<0){
  const q=D[i].filter(p=>rem[p]&&!(rows[p]&R[i])&&!(cols[p]&C[i]));
  if(!q.length)return;
  if(m<0||q.length<opts.length){m=i;opts=q;}
 }
 for(const p of opts){
   a[m]=p;rem[p]--;rows[p]^=R[m];cols[p]^=C[m];
   rec(k+1);a[m]=-1;rem[p]++;rows[p]^=R[m];cols[p]^=C[m];
 }
}
rec(0);return {nodes,layouts,passed,found};
}
function testOneHole(V,a){
 const E=V.slice(7), ports=V.slice(1,7);
 const dis=([r,c],[s,t])=>r!==s&&c!==t;
 const can=(i,j)=>a[i]!==a[j]&&dis(E[i],E[j])&&dis(ports[a[i]],E[j])&&dis(E[i],ports[a[j]]);
 for(let i=0;i<E.length;i++){
  const opts=E.map((_,j)=>j).filter(j=>can(i,j));
  const pair=(j,k)=>dis(E[j],E[k]);
  let ok=false;
  for(const j of opts)for(const k of opts)if(j<k&&pair(j,k))for(const l of opts)if(k<l&&pair(j,l)&&pair(k,l))ok=true;
  if(!ok)return false;
 }
 return true;
}
const triple = branchCount(testOneHole);
const degree = branchCount((V,a)=>{
 const E=V.slice(7), ports=V.slice(1,7);
 const dis=([r,c],[s,t])=>r!==s&&c!==t;
 return E.every((x,i)=>E.filter((y,j)=>a[i]!==a[j]&&dis(x,y)&&
          dis(ports[a[i]],y)&&dis(x,ports[a[j]])).length>=3);
});
if(triple.layouts!==14976||triple.passed!==0||degree.passed!==138)
 throw Error("one-hole contact certificate mismatch");
console.log({triple,degree});
```
