# Four-state internal short-reversal compiler: full strong endpoint gaps through rung 9

This independently extends the [one-apex width theorem](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md), [linear shore sweep](https://github.com/eliottcassidy2000/math/blob/2b9f3521c652c3ec27cf16409e47d7bca786defe/research/littlewood-chan-pak-one-apex-linear-two-shore-sweep.md), and [Erdős's short-reversal bank](https://github.com/eliottcassidy2000/math/blob/6ba586793fd603613dc24c025e57047317629d5c/research/erdos-chan-pak-strong-short-reversal-two-apex-gap-repair.md). Our independent model uses just four states, proves that four are necessary for a linear universal binary-word readout over Q, and fills every odd value in the endpoint gaps for r=5,...,9 with strong tournaments. This is a finite certificate, not eventual coverage.

## Model and proof

Take a linearly ordered chain of m vertices, the apex a, and bit b_i=1 iff a beats i. Reverse one internal chain edge from the last to the first vertex of a contiguous block B of d vertices. Keep b_0=1,b_(m-1)=0, hence the tournament is strong: the first and last are outside B, the apex reaches every vertex through the first, and every vertex reaches the apex through the last. No reversal is also allowed.

Every Hamilton path passes through a exactly once, leaving two ordered path covers of the remaining chain. An ordinal sum of blocks forces each of the two paths to meet blocks in ascending order. Inside each block its assigned subset is a directed Hamilton path on the induced subtournament (empty permitted). Read blocks from left to right. Store exactly these two bits:

* l: whether the left path's current last vertex is forbidden to enter a (empty treated as permitted).
* r: whether the right path has already begun, having checked that its first vertex can be entered from a.

Both paths may be empty initially. For every ordered partition S,B\S of a block, and every Hamilton path L on S and R on B\S, the new l is b_(last L) if L is nonempty, otherwise unchanged. If r=0 and R is nonempty require b_(first R)=1; then set r=1. Otherwise preserve r. Summing every transition gives a nonnegative integral 4 by 4 matrix C_B. Read H from initial row (1,0,0,0) and final column (1,1,0,0)^t in the (l,r) order 00,01,10,11. This is an exact bijection; no Hamilton path counted twice. It works for arbitrary ordered blocks, not just a single reversal.

**Four is sharp:** the singleton bit matrices are
```
A0 = [[1,0,0,0],[0,2,0,0],[1,0,0,0],[0,1,0,1]]
A1 = [[0,1,1,0],[0,1,0,1],[0,0,1,1],[0,0,0,2]]
```
On prefix and suffix tapes 00,01,10,11, the bilinear readout is
```
[[1,3,1,1],[5,5,3,1],[9,9,5,3],[11,9,5,1]]
```
with determinant -16, Smith invariants (1,2,2,4). Any universal linear representation over Q (or a field of odd characteristic) factors that matrix through its dimension, requiring at least four. Over F2 it collapses to rank one; the two binary marks are precisely what a parity-only read loses. This is a Hankel-rank statement for the unrestricted binary words, not a lower bound for algorithms with nonlinear memory.

A reversed block of size d has total ordered two-cover count (allowing empties) C_d = 2^d + 2(3^(d-2)-1). Indeed on a subset with both endpoint vertices and j middle vertices, its path count is 1+2^j for j>=1 and one for j=0; every other subset has one. Only one of two complementary subsets can contain both endpoints, so sum over subsets. Consequently H <= 2^(m-d) C_d for our model. The forced first vertex in R and last in L yield H >= 2^(m-2), since each subset of other vertices may go to L and each induced block tournament has at least one path. These bounds locate the finite width window; the search below needs only the displayed subset of widths.

## Exact finite coverage

N=2^r, Q=(H-1)/2, open interval N^2+3N/2 < Q < N^2+9N/4. Scan chain widths 2r-1,...,2r+2, endpoint bits fixed; permit one internal reversed edge spanning block length d (distance d-1). The cumulative numbers of distinct values are:

| r | targets | unreversed | d<=3 | d<=4 | d<=5 | d<=6 |
|---:|---:|---:|---:|---:|---:|---:|
|5|23|11|22|23|23|23|
|6|47|26|41|47|47|47|
|7|95|48|83|95|95|95|
|8|191|93|174|190|190|191|
|9|383|177|349|382|383|383|

At r=8, the last target in this restricted bank was Q=66078, H=132157: m=16, word bits in chain order 1001010010100000, reverse the edge between zero-based vertices 4 and 9. Independent subset DP on the 17 vertices gives exactly 132157. This bank is more restrictive than Erdős's (it excludes edge flips touching the chain endpoints and varies width), hence the different minimal span observations. Note: unreversed column agrees with the complete one-apex chart where checked; we do not assert all two-apex widths or all reversal placements have been exhausted.

## Exact replay

The following code independently computes the bank matrices by enumerating paths in each short local block, then contracts prefix, block and suffix. All arithmetic stays within safe integer range for r<=9.

```js

function opts(bits){
 let res=[];
 let paths=(mask)=>{if(!mask)return [[]];let a=[];for(let j=0;j<bits.length;j++)if(mask>>j&1)for(let q of paths(mask^(1<<j)))if(!q.length||bits.length===1||(q[0]-j+3)%3===1)a.push([j,...q]);return a};
 for(let S=0;S<1<<bits.length;S++)for(let L of paths(S))for(let R of paths(((1<<bits.length)-1)^S))res.push([L.length?1+bits[L.at(-1)]:0,R.length?2-bits[R[0]]:0]);
 let M=new Int32Array(16); // l=0 okay, l=1 not okay, r=0 empty, r=1 valid;
 for(let l=0;l<2;l++)for(let r=0;r<2;r++)for(let [a,b] of res)if(r||b!==2)M[(2*l+r)*4+(a?a-1:l)*2+(r||b?1:0)]++;
 return M;
}
const A=[opts([0]),opts([1])], C=Array.from({length:8},(_,m)=>opts([m&1,m>>1&1,m>>2&1]));
function run(r){
 let N=2**r,L=N*N+1.5*N,U=N*N+2.25*N, seen=new Uint8Array(U-L-1), one=new Uint8Array(seen.length),witness=[];
 for(let m of [2*r+2,2*r+3]){
 let pre=new Float64Array((m+1)*4),suf=new Float64Array((m+1)*4);
 pre[0]=1;suf[4*m]=suf[4*m+1]=1;
 for(let w=1;w<2**(m-1);w+=2){
   for(let i=0;i<m;i++){let a=A[w>>i&1];for(let j=0;j<4;j++){let x=0;for(let k=0;k<4;k++)x+=pre[4*i+k]*a[4*k+j];pre[4*i+4+j]=x;}}
   let h=pre[4*m]+pre[4*m+1],q=(h-1)/2;if(q>L&&q<U)one[q-L-1]=seen[q-L-1]=1;
   for(let i=m-1;i>=0;i--){let a=A[w>>i&1];for(let j=0;j<4;j++){let x=0;for(let k=0;k<4;k++)x+=a[4*j+k]*suf[4*i+4+k];suf[4*i+j]=x;}}
   for(let t=1;t<m-3;t++){let a=C[(w>>t)&7], h=0;for(let j=0;j<4;j++)for(let k=0;k<4;k++)h+=pre[4*t+j]*a[4*j+k]*suf[4*t+12+k];
      let q=(h-1)/2;if(q>L&&q<U){seen[q-L-1]=1;if(witness.length<10&&!one[q-L-1])witness.push([q,m,w,t]);}
   }
 }
 }
 let oc=one.reduce((a,b)=>a+b,0),c=seen.reduce((a,b)=>a+b,0);return {r,len:seen.length,oc,c,missing:seen.flatMap?[]:Array.from(seen.entries()).filter(([i,b])=>!b).map(([i])=>i+L+1).slice(0,20),witness};
}

function bank(k){
 let data=Array.from({length:1<<k},()=>[]);
 function rec(S,P){if(P.length)data[S].push(P);for(let i=0;i<k;i++)if(!(S>>i&1)&&(!P.length||((P.at(-1)<i)!==(P.at(-1)===0&&i===k-1)||(P.at(-1)===k-1&&i===0))))rec(S|1<<i,[...P,i])}
 // explicit arc orientation
 data=Array.from({length:1<<k},()=>[]);
 function r(S,P){data[S].push(P);for(let i=0;i<k;i++)if(!(S>>i&1)){let j=P.at(-1);if(j===undefined||(j===k-1&&i===0)||(j<i&&!(j===0&&i===k-1)))r(S|1<<i,[...P,i]);}}
 r(0,[]);
 return Array.from({length:1<<k},(_,w)=>{
 let M=new Int32Array(16);
 for(let S=0;S<1<<k;S++)for(let L of data[S])for(let R of data[((1<<k)-1)^S]){
 let a=L.length?1+(w>>L.at(-1)&1):0,b=R.length?2-(w>>R[0]&1):0;
 for(let l=0;l<2;l++)for(let r=0;r<2;r++)if(r||b!==2)M[(2*l+r)*4+(a?a-1:l)*2+(r||b?1:0)]++;
 }return M;
 });
}
const B=Array.from({length:7},(_,k)=>k>=3?bank(k):null);
function sweep(r,maxK=6){
 let N=2**r,L=N*N+1.5*N,U=N*N+2.25*N, len=U-L-1, seen=new Uint8Array(len),one=new Uint8Array(len),layers=[];
 for(let m=2*r-1;m<=2*r+2;m++){
 let pre=new Float64Array((m+1)*4),suf=new Float64Array((m+1)*4);pre[0]=1;suf[4*m]=suf[4*m+1]=1;
 for(let w=1;w<2**(m-1);w+=2){
   for(let i=0;i<m;i++){let a=A[w>>i&1];for(let j=0;j<4;j++){let x=0;for(let k=0;k<4;k++)x+=pre[4*i+k]*a[4*k+j];pre[4*i+4+j]=x;}}
   let h=pre[4*m]+pre[4*m+1],q=(h-1)/2;if(q>L&&q<U){one[q-L-1]=1;seen[q-L-1]=1}
   for(let i=m-1;i>=0;i--){let a=A[w>>i&1];for(let j=0;j<4;j++){let x=0;for(let k=0;k<4;k++)x+=a[4*j+k]*suf[4*i+4+k];suf[4*i+j]=x;}}
   for(let d=3;d<=maxK;d++)for(let t=1;t<=m-d-1;t++){
     let a=B[d][(w>>t)&((1<<d)-1)], h=0;for(let j=0;j<4;j++)for(let k=0;k<4;k++)h+=pre[4*t+j]*a[4*j+k]*suf[4*(t+d)+k];
     let q=(h-1)/2;if(q>L&&q<U){let i=q-L-1;if(!seen[i]||seen[i]>d)seen[i]=d}
   }
 }
 }
 for(let d=1;d<=maxK;d++)layers.push(seen.reduce((s,x)=>s+Boolean(x&&x<=d),0));
 return {r,len,layers,missing:Array.from(seen.entries()).filter(([i,b])=>!b).map(([i])=>i+L+1).slice(0,30)};
}

for(let r=5;r<=9;r++)console.log(sweep(r));
```

The common mechanism is the marked state on a seam, not merely the number of Hamilton paths. Compare the previous [four-register divisor-lock escape](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-chan-pak-four-register-lock-escape-sevenfold-compiler.md), the [cyclic three-shore path-cover formula](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-chan-pak-cyclic-three-shore-path-cover-formula.md), the [one-vacancy arithmetic phase dictionary](https://github.com/eliottcassidy2000/math/blob/d01fd037ef29624ac6fcbd5f2bb588f08439f51a/research/shannon-chan-pak-one-vacancy-cyclic-phase-safety-polynomial.md), and the [three-input Zeckendorf nonlinear hidden carry](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md). The next task is to exploit the exact low-dimensional seam matrix to sweep Q at larger r without visiting all 2^m words, then prove a uniform repair theorem if possible.
