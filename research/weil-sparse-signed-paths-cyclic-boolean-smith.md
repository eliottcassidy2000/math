# Four-term Boolean Smith presentations via sparse signed paths

There is a dimension–load tradeoff between the [dense Fibonacci path construction](https://github.com/eliottcassidy2000/math/blob/546b8e5017b375b9b2e0bfb43aee4cedd0553250/research/boolean-cube-prescribed-smith-groups-logarithmic-fibonacci-construction.md) and the [sharp three-term construction](https://github.com/eliottcassidy2000/math/blob/2ba69813f595d951625a7c6591c41b09cf3188de/research/weil-logarithmic-smith-three-term-sharp-row-load.md). With **at most four ones in each cube vertex**, any cyclic order N≥2 can be realized in **log_λ N+O(1)** coordinates, where λ≈1.46557 solves λ³=λ²+1. The full Smith defect is cyclic, not merely a prescribed determinant. For example, the sparse construction below uses 61 coordinates for 3²⁰, versus 49 for the higher-load Fibonacci construction.

## Path construction

Use vertices 0,…,m and forward arcs of stride 1 or 3. Let g_i count paths from 0 to i, where the empty path counts at i=0. Then g_0=g_1=g_2=1 and g_i=g_(i−1)+g_(i−3) for i≥3. Because every edge changes parity, all paths to i have the same sign (−1)^i in the alternating inverse of a unit upper triangular matrix.

Add a last vertex t and choose a subset of exits i→t with i≥1. Before adding the closing row entry (t,0), let U be the identity plus all these arcs. The entry (0,t) of U⁻¹ is a signed subset sum of the g_i, positive at odd i and negative at even i, because the exit gives one extra edge. These subset sums fill the integer interval from the sum of all negative terms to the sum of all positive ones. Indeed appending ±g_i translates the old integer interval by |g_i|, and g_i is at most one plus the sum of all prior g_j with j≥1. This follows directly from the recurrence, including g_3=2. The positive endpoint through odd m is of order λ^m: the stride recurrence is primitive and has the indicated positive dominant root. Choose the exits to make the inverse entry N−1. The closing entry makes the determinant N by the determinant lemma, and deleting the last row and column leaves a unit triangular minor, proving the Smith claim.

Each row has the diagonal, at most two forward strides, and at most one exit. The last row has just two entries. Add the common origin for an affine cube bank; subtracting it from other rows recovers the same Smith data. Here load means the number of ones in cube coordinates, excluding the fixed affine 1. This does not establish optimal dimension under the load cap.

## Replay

```js
function board(N){
const g=[1n,1n,1n];let m=1,pos=1n;
while(pos<N-1n){m++;if(m>=g.length)g.push(g[m-1]+g[m-3]);if(m&1)pos+=g[m];}
const lo=[0n],hi=[0n];
for(let i=1;i<=m;i++){lo[i]=lo[i-1]-(i%2?0n:g[i]);hi[i]=hi[i-1]+(i%2?g[i]:0n);}
const t=m+1,A=Array.from({length:t+1},(_,i)=>Array.from({length:t+1},(_,j)=>BigInt(i===j)));
for(let i=0;i<=m;i++)for(let d of [1,3])if(i+d<=m)A[i][i+d]=1n;
let rem=N-1n;for(let i=m;i>0;i--)if(rem<lo[i-1]||rem>hi[i-1]){A[i][t]=1n;rem-=(i%2?g[i]:-g[i]);}
if(rem!==0n||A.some(a=>a.reduce((s,x)=>s+x)>4n))throw Error("board");
A[t][0]=1n;return A;}
function det(a){let D=1n;for(let k=0;k<a.length-1;k++){const f=a[k][k];for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++)a[i][j]=(a[i][j]*f-a[i][k]*a[k][j])/D;D=f;}return a.at(-1).at(-1);}
for(let n=2n;n<=1025n;n++)if(det(board(n))!==n)throw Error(String(n));
console.log(board(3n**20n).length);
```
