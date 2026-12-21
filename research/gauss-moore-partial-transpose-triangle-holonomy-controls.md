# Partial transpose reads the triple-repeat hexagons

For a Moore graph of degree d, put t=d-1. Fix a root and one of its d leaf shores. Use the matchings to that selected shore to name its t leaves as columns in each of the other t shores. The resulting t by t grid has an adjacency matrix B with
    B^2+B = (t-1)I + (J_t-I_t) tensor (J_t-I_t).
Indeed cells sharing a row already have their center as common neighbor; cells sharing a column already have their named leaf as common neighbor. Cells with different rows and columns are either adjacent or have a unique common neighbor in the grid (neither their centers nor a leaf in the selected shore can serve). Define the partial transpose by B^Gamma[(i,a),(j,b)] = B[(i,b),(j,a)].

Let R be the entrywise intersection of B and B^Gamma. A wholly repeated hexagon on the chosen shore and two others is precisely a reciprocal two-edge rectangle: connecting i,a to j,b and i,b to j,a. The two grid edges are distinct, and every edge of R is in just one such mirrored pair. Thus the number of such hexagons incident to the chosen shore is |E(R)|/2. If H counts all wholly repeated hexagons at a fixed root, then
    binom(d,3)*t/2 - H = (sum over the d chosen shores ||B-B^Gamma||_F^2)/24.
The Frobenius normalization follows because each mismatched edge occurrence gives four squared entries in the matrix difference, and each unrooted hexagon is read at three shores. Therefore the [current Moore-57 seventh-moment cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/c5c198f8d5ff32ba934e46f720e36eddc756a1fc/concepts/marked-path-jet-comparison/moore-triple-repeat-hexagon-heptagon-exchange.md) would follow from a total squared partial-transpose defect of at least 2,332,944 at a suitable root. A statement just about abstract triangles of the shore quotient cannot see that defect.

## The two smaller exact controls

In Petersen and Hoffman–Singleton the partial transpose has **zero** defect at every root and selected shore. Thus all the corresponding return permutations are fixed-point-free involutions and the naive hexagon ceiling really is attained in both existing higher Moore degrees: H=1 and H=105, respectively, at each root. Accordingly a strict deficit cannot follow from the degree-independent Moore and matching identities alone. The following exact replay checks the charts without assuming root or edge transitivity. In the Hoffman–Singleton case vertices are the two sets of five pentagons, with within-part steps ±1 and ±2 and the cross relation l=i*k+j modulo 5. The reciprocal grid even has 144 pentagons at each chart, so passing to its reciprocal subgraph does not make it girth six.

```js
for (const d of [3,7]) {
 const V=d===3 ? Array.from({length:5},(_,i)=>
   Array.from({length:4-i},(_,z)=>[i,i+z+1])).flat()
  : Array.from({length:50},(_,u)=>[Math.floor(u/25),Math.floor(u%25/5),u%5]);
 const adj=(x,y)=>{
   if(x===y)return false;
   if(d===3)return x.every(a=>!y.includes(a));
   if(x[0]===y[0])return x[1]===y[1]&&[1,4].includes(((x[2]-y[2]+5)*(x[0]===0?1:3))%5);
   const [p,q]=x[0]===0?[x,y]:[y,x];
   return (q[2]-p[2]-p[1]*q[1])%5===0;
 };
 for(const root of V){
   const shores=V.filter(x=>adj(x,root)).map(c=>V.filter(v=>v!==root&&adj(v,c)));
   for(const pivot of shores){
     const B=shores.filter(s=>s!==pivot).map(s=>pivot.map(x=>s.find(y=>adj(x,y))));
     let edges=0, pent=0, g=B.flat(), n=g.length, t=d-1;
     const C=(i,j)=>adj(g[i],g[j]);
     for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
       if(C(i,j)!==adj(B[Math.floor(i/t)][j%t],B[Math.floor(j/t)][i%t]))throw Error("reciprocity");
       edges+=+C(i,j);
     }
     for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(C(a,b))
      for(let c=a+1;c<n;c++)if(C(b,c))
       for(let e=a+1;e<n;e++)if(e!==b&&C(c,e))
        for(let f=b+1;f<n;f++)if(f!==c&&f!==e&&C(e,f)&&C(f,a))pent++;
     if(edges!==(d===3?2:90)||pent!==(d===3?0:144))throw Error("count");
   }
 }
}
```
