# Report and reuse: one Hamiltonian computation serves every switch and apex cut

We read [Kawarabayashi–Kohara, Report-and-Run](https://arxiv.org/abs/2612.03886) as an event-sharing idea, not as a direct APSP-to-Hamiltonian reduction. Their shortest-path state settles distance/hop keys and reports source-independent candidate vertex IDs. Same endpoint is not safe for Hamiltonian prefixes. What is safe is the same **visited set and final vertex**. Sharing across successors of that state gives a concrete exact transfer. The source preprint's quadratic bound is for sparse graphs; arbitrary tournaments are dense.

## 1. Forward run, then report to every possible arc

Use independent directed weights a_uv, including both directions even when one currently has weight zero. Let P(S,u) count weighted directed paths on exactly S ending at u, starting anywhere. Initialize the one-vertex values to one, and extend to a new v by multiplication by a_uv. The output H is the sum of the full-set entries. This is the same exact visited-set logic as the [square-free Clifford codec](../clifford_tournament_codec_height_obstruction_20261204/README.md).

In reverse subset order propagate R(S,u), the number of weighted ways to finish after that state, with R(V,u)=1. For every potential extension u→v (even if absent), report
```
F[u,v] += P(S,u) * R(S+v,v)
R(S,u) += a[u,v] * R(S+v,v)
```
when u lies in S and v does not. F[u,v] is the coefficient of a_uv: it counts ordered splits of V into a prefix ending at u and a suffix beginning at v, without testing the joining arc. This is a single dependency sweep (equivalently reverse-mode differentiation of the subset DP). A path never uses both orientations of the same pair, so flipping an existing u→v gives the **exact** change F[v,u]−F[u,v]. No truncation or first-order approximation is used. All single deletions are also readable from P(V−{v},u), summed over u. Runtime is O(n²2^n) arithmetic operations and O(n2^n) working entries once for the board and every report, as opposed to rerunning the DP per reversal. This is not an O(n²) Hamiltonian algorithm.

For a row of two-flip corrections, introduce one binary variable per unordered arc (the reverse edge weight is its complement) and propagate a forward tangent for one selected variable through both sweeps. This returns all mixed derivatives involving that arc at the same asymptotic cost as the first pass. Every mixed finite difference of two distinct flips is exactly the mixed derivative times the two signed unit changes, because the path polynomial is multilinear in these variables. Thus after one selected flip, the entire table of first derivatives can be repaired from that row. A later repair generally needs a freshly computed row; this is not an assertion that third-order terms vanish.

## 2. The new-vertex gain is a directed weighted cut

Let x_i=1 when the new apex beats vertex i. For each old arc i→j put w_ij=F[i,j]+F[j,i]. Then
```
H(T+apex) = H(T) + sum_{i→j} w_ij x_i (1−x_j).
```
Proof by deleting the apex from its Hamiltonian path. First take an old Hamiltonian order with bit word x. It allows insertion at the start when its first bit is one, at the end when its last bit is zero, and between a zero and one. Thus its number of valid insertions is one plus its number of transitions one to zero. These extra insertions account for the F[i,j] part of the displayed cut. The other new paths are those where deleting the interior apex breaks the old order: the right endpoint i beats the left endpoint j, while the new arcs are j→apex→i. There are F[j,i] such splits for old arc i→j, and their condition is again x_i=1,x_j=0. This proves the identity.

Both H values under an old arc reversal are odd by Rédei, so F[i,j]−F[j,i] is even and w_ij is even. Consequently one can use weights w/2 to test the exact target (target−H(T))/2. With a new vertex on one side of all old vertices the cut is empty (the height is unchanged); every new height is at least H(T). This directed cut function is submodular, but its exact value set need not be an interval. For a fixed old board, Report all weights once, then Run a search in the x bits. For partial assignments the pinned crossing weights give a lower bound; adding every still-possible crossing weight gives an upper bound. A branch is safely discardable when its interval misses the requested value. Updating the cut under a Gray-code one-bit move costs O(n); enumerating all 2^n new-apex heights after the single DP costs O(n2^n) additional arithmetic operations. More importantly for prescribed heights, a short cut certificate can be checked without recomputing the paths.

## 3. Exact 23-seed control and full small audit

For the [six-vertex 23 seed and two-apex square](../two_centers_23_133_seven_rail_20261203/README.md), the outgoing masks are (14,60,56,48,33,1). The unique apex orientation hitting 133 for this labelled board beats vertices {1,2,4}. Its nonzero crossed half-weights are 11,11,11,9,4,9, summing to 55, giving 23+2·55=133. The exact set of 35 extension heights is:
```
23,37,39,45,47,49,51,53,59,65,69,73,75,77,79,81,83,89,
91,93,95,97,101,103,105,109,111,115,121,123,131,133,137,145,151.
```
In particular 63 is missed *inside* the range even though tournaments at other cores realize it. This is why knowing a large transfer interval does not solve the absolute landing problem. A useful next step is to build parametrized families whose cut tables have overlapping exact spectra, not just overlapping minima and maxima.

The replay compares the shared formulas with fresh DP for all 15,360 arc reversals and all 65,536 apex attachments on the 1,024 fixed-path tilings of order six. R&R shares a settled notification because its future is determined by the correct state; here the preserved pair is (S,u), and the forward/reverse split is what permits safe sharing. No Chan–Pak or Moore-existence conclusion is asserted.

```js
console.log((()=>{

function dp(A, reverse=true){
 const n=A.length,N=1<<n,L=N-1,a=new Float64Array(n*N),b=new Float64Array(n*N),F=Array.from({length:n},()=>Array(n).fill(0));let H=0;
 for(let u=0;u<n;u++){a[n*(1<<u)+u]=1;b[n*L+u]=1;}
 for(let S=1;S<L;S++)for(let u=0;u<n;u++)if((S>>u&1)&&a[n*S+u])
  for(let v=0;v<n;v++)if(!(S>>v&1)&&A[u][v])a[n*(S|1<<v)+v]+=a[n*S+u];
 for(let u=0;u<n;u++)H+=a[n*L+u];
 if(reverse)for(let S=L-1;S>=1;S--)for(let u=0;u<n;u++)if(S>>u&1)
  for(let v=0;v<n;v++)if(!(S>>v&1)){
   const q=b[n*(S|1<<v)+v];if(A[u][v])b[n*S+u]+=q;
   F[u][v]+=a[n*S+u]*q;
  }
 return {H,F};
}
function ms(rows){return rows.map(x=>rows.map((_,i)=>x>>i&1));}
function extend(A,x){const n=A.length;return [...A.map((row,i)=>[...row,1-(x>>i&1)]),[...A.map((_,i)=>x>>i&1),0]];}
function cut(A,F,x){let q=0;for(let i=0;i<A.length;i++)if(x>>i&1)for(let j=0;j<A.length;j++)if(!(x>>j&1)&&A[i][j])q+=F[i][j]+F[j][i];return q;}
function census(){
 const n=6,edges=[];for(let u=0;u<n;u++)for(let v=u+2;v<n;v++)edges.push([u,v]);
 let flips=0, ext=0;
 for(let c=0;c<1<<edges.length;c++){
  let A=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>+(u<v)));
  for(let j=0;j<edges.length;j++)if(c>>j&1){let [u,v]=edges[j];A[u][v]=0;A[v][u]=1;}
  const {H,F}=dp(A);
  for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(A[u][v]){
   A[u][v]=0;A[v][u]=1;if(dp(A,false).H!==H+F[v][u]-F[u][v])throw Error("flip");A[u][v]=1;A[v][u]=0;flips++;
  }
  for(let x=0;x<1<<n;x++){if(dp(extend(A,x),false).H!==H+cut(A,F,x))throw Error("cut");ext++;}
 }
 return {flips,ext};
}
const A=ms([14,60,56,48,33,1]), {H,F}=dp(A);
const W=A.map((row,i)=>row.map((u,j)=>u*(F[i][j]+F[j][i])/2));
const heights=Array.from({length:64},(_,x)=>H+cut(A,F,x));
const C=Array.from(new Set(heights)).sort((a,b)=>a-b);
const x=22; const crossing=W.flatMap((row,i)=>(x>>i&1)?row.map((v,j)=>[i,j,v]).filter(([i,j,v])=>!(x>>j&1)&&v):[]);
return ({H,C,max:C.at(-1),partners:[31,63,133,161,217].map(h=>[h,heights.flatMap((v,i)=>v===h?[i]:[])]),W,crossing,census:census()})

})());
```
