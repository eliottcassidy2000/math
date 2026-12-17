# The carousel Rule 90 port is an exact arc-error code

The [intrinsic carousel decoder](https://github.com/eliottcassidy2000/math/blob/1c802cebdc2bfbb1261a7bb0e7865dfa7b9eba7a/research/rule90-intrinsic-adjacent-port-carousel-tournament.md) recovers a cyclic successor from the arcs on exactly one directed triangle. How many incorrect arc orientations can it tolerate? Distances here count differing arcs on the same set of named vertices, but **no cyclic ordering is supplied**.

* On odd order n=2m+1≥5 the minimum distance between distinct labelled carousel encodings is three. Every nearest neighbor is obtained by swapping two consecutive vertices of the intrinsic successor cycle; there are exactly n.
* On even order n=2m≥4 the deleted-carousel encodings have distance one. Each encoding has exactly three one-flip neighbors. Two leave the recovered even successor cycle unchanged, but the third changes even its undirected ring.
* On even order with the **correct named outdegree of each vertex** supplied, the distance returns to three. There are n−2 nearest neighbors inside this degree-matched family. Thus the odd encoding and the even degree-marked encoding correct one wrong arc or two erased arcs, and cannot generally correct two wrong arcs. The unmarked even encoding can fail to recover the ring after just one error.

## Odd encodings: the only closest change is a consecutive swap

All odd encodings are regular. The arcs changing between any two of them, oriented as in the original, have equal incoming and outgoing degrees at every vertex: both tournaments have the same score vector. Thus a nonempty change contains a directed cycle and uses at least three arcs. At distance three it must be the reversal of a single directed triangle.

In the cyclic order, take the three successive forward gaps of that triangle to be a,b,c≤m with a+b+c=2m+1. If one is 1, the other two are m. Such a triangle is precisely the three-arc change from swapping the consecutive pair: for that pair all outside vertices see both in the same direction except the single vertex at distance m+1 from the first. Thus these swaps give distance three.

Conversely suppose the three gaps are at least two. Consider one triangle vertex x with outgoing gap a and incoming gap c. For an unchanged outgoing edge x→x+d to an outside vertex, its cyclic-triangle count changes by
```
 +1_{d<a} − 1_{d≥m+1−c}.
```
Indeed the outgoing triangle partner can create a cycle only when x+d precedes it, and the incoming partner loses a cycle exactly when it lies within m forward steps of x+d. The old edge count was d. No changed edge of the reversed triangle acquires count one: an original distance-d edge loses its old third vertices outside the triangle, keeps the reversed triangle, and gains exactly d−1 new third vertices from the open forward interval. An unchanged outgoing edge of distance at least three cannot drop to one. Nor can one at distance two: if a=2 it is a changed edge, and otherwise the +1 term prevents the drop. Finally at least one incoming gap c is less than m; at that x the original successor (distance one) rises to count two. This x now has no outgoing edge of count one, ruling out another carousel. This proves the classification.

## Even encodings: what the degree mark repairs

Complete the even encoding by one named new vertex as in the intrinsic decoder: low-score vertices point to it and it points to high-score vertices. If only one original arc changes but both observed charts are deleted carousels, the two endpoints must exchange their high and low scores. The two completions therefore differ on exactly a triangle containing the new vertex. Of the n+1 consecutive swaps in the odd completion, exactly three of their changed triangles contain the new vertex.

Two of these swaps exchange the new vertex itself with one of its neighbors; bypassing it leaves the same cyclic ordering of the retained vertices. The third exchanges the two consecutive retained vertices at distances m and m+1 from the new vertex. It swaps an adjacent pair in the retained ring, changing its undirected edge set for n≥4. This proves the unmarked obstruction without counting any false ring as a distinct output.

If the named scores are supplied and required to agree, the missing-vertex arcs of every candidate are identical. Completing sends any distance-three difference to an odd distance-three difference not involving the new vertex. The remaining (n+1)−3=n−2 swaps are all valid and preserve each score. For a single wrong report an even degree-marked chart can be repaired directly: compare observed and correct scores, then reverse the edge connecting the two discrepant vertices. The odd decoder uses the common score m in the same way. Known erasures are repaired uniquely by trying orientations consistent with the supplied scores; two encodings cannot differ in at most two positions. These are observation guarantees for finite charts, not a theorem about prime-gap rows.

## Replay of the nearest-neighbor classifications

The code tests the odd triangle reversals and even one-flip candidates through odd order 17.

```js
const rot=(n)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+((j-i+n)%n>0&&(j-i+n)%n<n/2)));
const cp=A=>A.map(x=>x.slice());
const flip=(A,i,j)=>{A[i][j]^=1;A[j][i]^=1;};
function car(A){
 const n=A.length, m=(n-1)/2;
 if(A.some(row=>row.reduce((x,y)=>x+y,0)!==m))return false;
 const next=A.map((row,i)=>row.findIndex((a,j)=>a&&A.reduce((t,r,k)=>t+A[j][k]*r[i],0)===1));
 if(next.some(j=>j<0))return false;
 let w=0, seen=new Set();
 while(!seen.has(w)){seen.add(w);w=next[w];}
 if(w!==0||seen.size!==n)return false;
 const order=[...seen];
 return order.every((v,i)=>order.every((u,j)=>A[v][u]===+((j-i+n)%n>0&&(j-i+n)%n<=m)));
}
function fill(A){
 const n=A.length,m=n/2,d=A.map(row=>row.reduce((x,y)=>x+y,0));
 if(d.some(x=>x!==m&&x!==m-1))return null;
 return A.map((r,i)=>r.concat(+(d[i]===m-1))).concat([d.map(x=>+(x===m)).concat(0)]);
}
for(let n=5;n<=17;n+=2){
 const A=rot(n);let found=0;
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)for(let z=y+1;z<n;z++){
  const a=A[x][y],b=A[y][z],c=A[z][x];if(a!==b||b!==c)continue;
  const B=cp(A);flip(B,x,y);flip(B,y,z);flip(B,z,x);
  const adjacent=y===x+1||z===y+1||(x===0&&z===n-1);
  if(car(B)!==adjacent)throw Error("odd");
  if(adjacent)found++;
 }
 if(found!==n)throw Error(found);
 const B=A.slice(1).map(row=>row.slice(1));let k=0;
 for(let x=0;x<n-1;x++)for(let y=x+1;y<n-1;y++){
  const C=cp(B);flip(C,x,y);const E=fill(C);if(E&&car(E))k++;
 }
 if(k!==3)throw Error(["even",n,k]);
}

```
