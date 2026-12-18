# One new magnitude splits the Ferrers boundary into two independent cuts

The [three-factor majority construction](https://github.com/eliottcassidy2000/math/blob/2d5b082a9b049910d671f6089cf2e3583de916ea/research/pollock-three-factor-sentinel-cube-four-slot-tournament-test.md) is safe for four slots exactly when its tripartite preference graph has no directed 4-cycle. The [three-axis census](https://github.com/eliottcassidy2000/math/blob/ccd1a7fe45d859963011a19603039a578f3c6ba7/research/hardy-pollock-three-factor-zero-axis-tournament-classification.md) shows why a directed triangle need not fail that test. Here is a classification and count for arbitrary first two parts when the third has **one** magnitude. It is for the majority construction, not every extremal bank.

Start with any fixed Ferrers orientation between the first two parts A,B. Write its canonical alternating layers in source-to-sink order. Set
```
U = Σ_(A-layers L) (2^|L|−1),     V = Σ_(B-layers L) (2^|L|−1).
```
The number of ways to attach the last vertex c with no directed 4-cycle is **(1+U)(1+V)**. Of these, **1+U+V** are acyclic and **UV** contain directed triangles.

## Why the two cuts are independent

Any 4-cycle involving c has form c→x→y→z→c, where x,z belong to the same old part and y belongs to the other part. For x,z in two different layers of the same part, x→y→z exists precisely when the layer of x precedes the layer of z (pick any vertex in an intermediate layer); there is no such path within the same layer. Thus, separately within each part, c's in-neighbors must lie in earlier layers than its out-neighbors, except that one layer can contain both. Equivalently select the last layer that contains any in-neighbor, use a nonempty subset there, and take every vertex in earlier same-part layers and none in later ones. Or use no in-neighbors. This proves the product.

For acyclicity, the same cut must work across the *entire* alternating layer order, not just within the two parts. Otherwise a c-out vertex in an earlier layer and a c-in vertex in a later layer create either the triangle (opposite parts) or the already excluded 4-cycle (same part). With a common cut the overall orientation is visibly acyclic. Counting that cut gives 1+U+V; subtracting leaves UV. In this class every nonacyclic allowed bank is thus explained by two independently valid cuts that cannot be merged.

## Labelled enumeration

For positive part sizes m,n the EGF of the underlying alternating layers is
`F(A,B)=AB(2+A+B)/(1−AB)` with `A=e^x−1, B=e^y−1`.
Use the substitutions `A+u(e^(2x)−e^x)` and `B+v(e^(2y)−e^y)`. Then evaluating `(1+∂_u)(1+∂_v)` at zero gives all C4-free attachments, while the mixed derivative alone counts the cyclic ones. This counts ordered layer blocks on labelled vertices; it does not assume that any two part sizes are equal.

| (m,n) | All attachments over all Ferrers orientations | Cyclic attachments |
|---|---:|---:|
| (1,1) | 8 | 2 |
| (1,2) | 28 | 10 |
| (2,2) | 152 | 74 |
| (2,3) | 736 | 406 |
| (3,3) | 5000 | 3098 |

The independent cuts are an exact third-factor contrast to the [signed Ferrers classification](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md); neither count controls positive index height.

## Replay

```js
function direct(m,n){
 const N=m+n+1,col=Array.from({length:N},(_,i)=>i<m?0:i<m+n?1:2),E=[];
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(col[i]!==col[j])E.push([i,j]);
 let all=0,acyclic=0;
 for(let mask=0;mask<1<<E.length;mask++){
 const A=Array.from({length:N},()=>Array(N).fill(false));
 E.forEach(([i,j],k)=>{if(mask>>k&1)A[i][j]=true;else A[j][i]=true;});
 let bad=false,cycle=false;
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)if(A[i][j])for(let k=0;k<N;k++)if(A[j][k]){
 if(A[k][i])cycle=true;for(let l=0;l<N;l++)if(A[k][l]&&A[l][i])bad=true;
 }
 if(!bad){all++;if(!cycle)acyclic++;}
 }
 return [all,acyclic];
}
function layers(m,n){
 let count=[0,0], choose=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a;};
 function f(x,y,t,W,U,V){
  if(!x&&!y){count[0]+=W*(1+U)*(1+V);count[1]+=W*(1+U+V);return;}
  if(t===0)for(let j=1;j<=x;j++)f(x-j,y,1,W*choose(x,j),U+(2**j-1),V);
  if(t===1)for(let j=1;j<=y;j++)f(x,y-j,0,W*choose(y,j),U,V+(2**j-1));
 }
 f(m,n,0,1,0,0);f(m,n,1,1,0,0);
 return count;
}
const out=[];
for(const [m,n] of [[1,1],[1,2],[2,2],[2,3],[3,3]]){
 const a=direct(m,n),b=layers(m,n);
 if(a.join()!==b.join())throw Error("counts");
 out.push({m,n,all:a[0],cyclic:a[0]-a[1]});
}
console.log(out);
```
