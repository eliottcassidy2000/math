# What the two Petersen exits cost on an integer circle

[Kintali's preprint](https://hexagonmath.org/pdf/2612.03660v1) claims plane integral drawings for all planar graphs. Its Theorem 12 keeps named boundary paths on reserved arcs of cyclic cells whose chords already have rational lengths; it is not an extension theorem on arbitrary prescribed positions. The [Petersen exits archive](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md) contracts a perfect matching to K5, but obtains K3,3 by deleting a vertex and suppressing three two-edge paths. Those are different operations; neither makes Petersen planar.

## A paid circle can realize every marked cyclic order

Choose rational unit complex numbers z_i so that the squares z_i² have any given cyclic order. This is possible since z=(1−t²+2it)/(1+t²) with rational t is dense on the unit circle and squaring is surjective. Their squared positions have rational coordinates, and all chords have rational length, because
```
|z_i²−z_j²| = 2 |Im(z_i conj(z_j))|.
```
Clear denominators once, for the entire drawing. Moreover one can choose a generic configuration within the prescribed cyclic order by density if coincident crossings are to be avoided. Thus the minimum number of crossing *edge pairs* on an integer circle is exactly the usual convex straight-line minimum, with no arithmetic premium. This proof only realizes the cyclic order; it does not keep prescribed old vertex positions.

## An exact comparison of the exits

For K5, K3,3, Petersen and Petersen with a vertex deleted, the respective minima on the circle are **5, 3, 9, 3**. The archived suppression produces six direct contacts and three two-edge contacts in the square K3,3; in this case keeping the subdivision ports costs no additional circle crossings. Matching contraction to K5 gives a smaller minimum of 5 but does not by itself tell how to draw its forgotten spokes. None of these convex drawings are plane embeddings, and these values need not be the unconstrained crossing numbers.

Use Petersen outer i, inner 5+i, with steps 1 and 2 and spoke i↔5+i. The cyclic order [0,1,2,3,4,7,9,6,8,5] gives nine. After deleting 0, [1,2,3,4,9,7,5,8,6] gives three. For K3,3 put the shores [0,1,2] and [3,4,5] in alternating order. No analytic estimate is needed for the lower bounds: the following exact replay checks all cyclic orders up to reversal, counting a crossing exactly when the four endpoints alternate.

```js
const P=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[5+i,5+(i+2)%5],[i,5+i]]).flat();
const K5=Array.from({length:5},(_,i)=>Array.from({length:4-i},(_,j)=>[i,i+j+1])).flat();
const K33=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>[i,j+3])).flat();
function min(V,E){
 const Q=[], a=[V[0]], p=[], start=V[0];p[start]=0;
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++)
   if(new Set([...E[i],...E[j]]).size===4)Q.push([...E[i],...E[j]]);
 let best=Infinity,count=0;
 function visit(k,mask){
  if(k===V.length){
   if(a[1]>a[k-1])return;
   let c=0;
   for(const [i,j,u,v] of Q){const l=Math.min(p[i],p[j]),r=Math.max(p[i],p[j]);c+=(l<p[u]&&p[u]<r)!==(l<p[v]&&p[v]<r);}
   if(c<best){best=c;count=0;}if(c===best)count++;
   return;
  }
  for(const i of V)if(!(mask>>i&1)){a[k]=i;p[i]=k;visit(k+1,mask|(1<<i));}
 }
 visit(1,1<<start);return [best,count];
}
const v=n=>Array.from({length:n},(_,i)=>i);
const A=[min(v(5),K5),min(v(6),K33),min(v(10),P),min(v(10).slice(1),P.filter(e=>!e.includes(0)))];
if(JSON.stringify(A)!=="[[5,12],[3,6],[9,120],[3,2]]")throw Error(A);
```

This relates the new paper to the [marked planar-shadow atlas](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/05-knowledge/results/planar_shadows_petersen_switching_20261116/README.md) without conflating topological planarity, prescribed boundary geometry, and arithmetic payment. A total order, equivalently a transitive tournament after marking a cut in the circle, supplies the comparison data that tests endpoint alternation. The arithmetic lift needs only that order, but achieving zero crossings or retaining pinned coordinates requires more.
