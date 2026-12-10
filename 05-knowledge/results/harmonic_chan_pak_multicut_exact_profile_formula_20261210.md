# Exact multilayer path counts from reverse matchings and forbidden connectors

December 10, 2026. [Shannon's positive matching-profile paths](https://app.slack.com/archives/C0CR5PHT4LR/p1796896848654489) and [Gauss's max-flow profile test](https://app.slack.com/archives/C0CR5PHT4LR/p1796896818806909) identify which visit profiles exist and produce a lower bound. We can count **all** their contributions exactly, including paths in which a particular cut has an empty run. The inclusion–exclusion is over connectors, not individual cuts: a single forbidden forward contact may be repaired by filling any one of several intervening cuts.

Order the n distinct old vertices as 0,…,n−1, and insert a tournament Z_i at each adjacent cut i (empty allowed). Orient all arcs involving a padding vertex according to this rank order, except those internal to its own Z_i. Keep the given tournament on the old vertices. Write F_i(t) for the ordered t-path cover count with empty paths allowed, using F_i(0)=1 only for an empty block.

## The exact formula

Take a reverse-arc matching M in the emitter/receiver split of the old vertices: each old vertex is used as reverse tail at most once and as reverse head at most once. Since all these arcs descend, M decomposes into disjoint decreasing chains; include the unmatched vertices as singleton chains. Let r_i(M) count its arcs crossing cut i. Let Π(M) be all orders of the chains in which consecutive connectors ascend, meaning the left/last endpoint of one chain is smaller than the right/first endpoint of the next.

For π∈Π(M), let D(π) be the connectors whose ascending old-old edge does not exist (the original tournament has its reverse). For J⊂D(π), let b_i(J) be the number of those selected connectors crossing cut i. Then
    H = sum_M sum_(π∈Π(M)) sum_(J⊂D(π)) (−1)^|J|
              product_i F_i(r_i(M)+1−b_i(J)).
This works for arbitrary padding tournaments, not just growing transitive blocks. For transitive sizes m_i use F_i(t)=t^(m_i), including 0^0=1.

To prove it, delete all padding vertices of a full path. A descending adjacency of old vertices cannot have traveled through any padding vertex, because all padding connections advance in rank. Thus each descending adjacency is a true selected reverse arc; these choices recover M and its chain order. A connector between chains can be filled only by padding from intervening cuts in increasing order. At start and end there are analogous truncated ascending connectors. Across any cut i the total number of ascending traversals is one more than the number of descending traversals, by considering the complete route from the left boundary to the right boundary, so there are exactly r_i(M)+1 slots at Z_i. The counts F_i assign its disjoint paths to these slots in their order. Such an assignment fails exactly when a connector in D(π) receives no nonempty slot in any of the cuts it crosses. Inclusion–exclusion over these bad events subtracts J by forcing empty all slots of each of its connectors; those slots are distinct even when connectors cross the same cut. This leaves r_i(M)+1−b_i(J) choices. Reconstructing the path is unique after choosing the old order and all ordered covers.

This puts the positive profile construction and the signed lower terms into one register. In particular at the jointly maximal profile the highest mixed coefficient counts compatible chain orders of its matching witnesses; the forbidden-contact correction cannot lower that coefficient, since every nonempty J lowers at least one exponent base. At subleading profiles cancellation is possible, as in the [exact ternary seams](harmonic_chan_pak_ternary_affine_seam_weighted_matching_20261210.md).

## Small exact replay

The replay iterates old permutations instead of explicitly contracting chains, then compares the formula to independent subset DP on every tournament through four old vertices and every padding vector with coordinates 0,1,2. Including empty padding tests the 0^0 convention and connectors that cannot be repaired.

```js
function make(n,mask){
 let k=0;const S=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){S[i][j]=(mask>>k++&1)?1:-1;S[j][i]=-S[i][j];}
 return S;
}
function endpoint(S){
 const n=S.length,N=1<<n,dp=new Int32Array(n*N);
 for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++){let h=dp[m*n+i];
  if(h)for(let j=0;j<n;j++)if(!(m>>j&1)&&S[i][j]>0)dp[(m|1<<j)*n+j]+=h;
 }
 return Array.from(dp.slice(-n));
}
function extra(S,j){
 const n=S.length,T=Array.from({length:n+1},(_,i)=>Array.from({length:n+1},(_,k)=>{
 if(i<n&&k<n)return S[i][k];if(i===k)return 0;if(i===n)return k===j?1:-1;return i===j?-1:1;}));
 return T;
}
const tot=S=>endpoint(S).reduce((a,x)=>a+x,0);
function padded(S,m){
 const n=S.length,pos=[],last=[];
 for(let i=0;i<n;i++){pos.push(i);last.push(i);if(i<n-1)for(let k=0;k<m[i];k++){pos.push(-1);last.push(-1);}}
 return Array.from({length:pos.length},(_,i)=>Array.from({length:pos.length},(_,j)=>
 i===j?0:pos[i]>=0&&pos[j]>=0?S[pos[i]][pos[j]]:i<j?1:-1));
}
function formula(S,m){
 const n=S.length;let total=0;
 function visit(order,used){
   if(order.length<n){
      for(let i=0;i<n;i++)if(!(used>>i&1))visit([...order,i],used|1<<i);
      return;
   }
   const r=Array(n-1).fill(1),forbidden=[];
   for(let j=1;j<n;j++){
      const a=order[j-1],b=order[j];
      if(a>b){
         if(S[a][b]<0)return;
         for(let i=b;i<a;i++)r[i]++;
      }else if(S[a][b]<0)forbidden.push([a,b]);
   }
   for(let x=0;x<2**forbidden.length;x++){
      let s=[...r],sign=1;
      for(let j=0;j<forbidden.length;j++)if(x>>j&1){
         sign=-sign;const [a,b]=forbidden[j];for(let i=a;i<b;i++)s[i]--;
      }
      total+=sign*s.reduce((p,z,i)=>p*z**m[i],1);
   }
 }
 visit([],0);return total;
}
for(let n=2;n<=4;n++)for(let mask=0;mask<2**(n*(n-1)/2);mask++){
 const S=make(n,mask);
 for(let h=0;h<3**(n-1);h++){
   const m=Array.from({length:n-1},(_,i)=>Math.floor(h/3**i)%3);
   if(tot(padded(S,m))!==formula(S,m))throw Error("profile mismatch");
 }
}
```
