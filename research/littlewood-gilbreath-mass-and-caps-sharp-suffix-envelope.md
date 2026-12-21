# Sharp suffix budgets from total driver mass and individual caps

The [reset-free fold summary](erdos-gilbreath-reset-free-fold-block-suffix-law.md) uses block mass S and deficit δ=max_i(b_i−Σ_(j>i)b_j). Reading the deficit requires internal order. If only a total mass S and named per-position caps c_i are known, the sharp worst-case deficit follows from a prefix-capacity calculation, without reading individual drivers.

For each i put P_i=Σ_(j<i)c_j and m_i=min(c_i,S). Then the largest deficit over every feasible block is
```
δ* = max_i [m_i−max(0,S−m_i−P_i)] .
```
To maximize the contribution of index i, take b_i as large as possible, put the remaining mass into the prefix to capacity, then put the unavoidable rest in the suffix. This is feasible whenever 0≤S≤Σc_i, since arbitrary integer amounts up to the capacity can be allocated to those slots. The contribution is monotone in b_i. Each individual maximizer can be realized; the maximum over i therefore is sharp. The simpler constant-cap bound only says δ≤max c_i and can lose digits.

The formula also preserves a prescribed parity tensor. Write b_i=a_i+2x_i with a_i∈{0,1} known and 0≤x_i≤f_i=floor((c_i−a_i)/2). Put X=(S−Σa_i)/2, P_i'=Σ_(j<i)f_j, and m_i'=min(f_i,X). The exact i-th worst value becomes
```
a_i + 2m_i' − Σ_(j>i)a_j − 2 max(0,X−m_i'−P_i').
```
It uses the same allocation argument, in units of two. Feasible input requires X integral within the free capacity. This is an exact way to combine a total-magnitude observation with the existing parity data, without pretending the positions of the integer drivers are independent after their total is fixed.

For any incoming upper bound H, folding the block yields upper bound max(H−S,δ*). In fact, if the current upper bound is U, a single fold yields at most max(b,U−b) even if its image does not contain zero; unrolling proves the claim. When H≥S this is also the exact worst upper bound, since the [exact interval law](erdos-gilbreath-reset-free-fold-block-suffix-law.md) applies to each feasible block. The update composes across blocks. For a fixed exact tape and a chosen final target L, a proposed summary cut [i,j] is sufficient precisely for this envelope test if its δ*≤L+known remaining total mass; then an optimal partition for this test is a shortest segmentation path, given all candidate masses. This planning statement does not offer those masses for free.

## A four-mass check on the million-gap panel

Start at cap 77. Use only each endpoint's exact sums in the four driver blocks [0,48), [48,96), [96,128), [128,146), with actual finite per-position caps from the triangle. Apply the bound successively. At the verified binary row 146:
* The largest incoming upper bound anywhere is 50, at endpoint j=365243.
* The remaining binary count succeeds at every j≥189 by driver **266** (counting from 0, so read through row 265); the worst length first occurs at j=960998, prime 14,838,689, where the entering upper bound is 35.
* In this test 18 of the shorter eligible early endpoints fail, last at j=188. They are covered by the early direct certificate.

Thus four integer aggregate observations, plus at most 120 subsequent driver bits and the already verified cap profile, suffice for this finite version. This is a readout distinction, not a claim that a block sum costs one physical prime-ending query. The result does not replace the [parity-only 219-position calculation](gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md) when such integer aggregates are unavailable. Neither derives an infinite cap or reset.

## Exact replay

```js
const run=function(limit=16290089){
const S=new Uint8Array(limit+1),p=[];for(let n=3;n<=limit;n+=2)if(!S[n]){p.push(n);if(n*n<=limit)for(let i=n*n;i<=limit;i+=2*n)S[i]=1;}
const N=p.length-1,d=new Uint8Array(N);for(let j=0;j<N;j++)d[j]=(p[j+1]-p[j])/2;
const cuts=[0,48,96,128,146],caps=[77,46,24,8],u=new Uint8Array(N).fill(77),sum=new Uint16Array(N),ones=new Uint8Array(N),hit=new Uint16Array(N);let k=0,umax=0,uj=0,firstLast=0,firstLastJ=0;
let resetCap=-1,holdAt=-1;
const q=d.slice(),full=[];for(let r=0;r<=146;r++){let mx=0;for(let j=0;j<N-r;j++)if(q[j]>mx)mx=q[j];full.push(mx);for(let j=0;j<N-r-1;j++){const a=q[j+1]-q[j];q[j]=a<0?-a:a;}}
const curve=cuts.slice(1).map((end,k)=>{const cc=full.slice(cuts[k],end),C=cc.reduce((a,b)=>a+b,0),w=new Uint8Array(C+1);for(let S=0;S<=C;S++){let P=0,delta=0;for(const c of cc){const m=Math.min(c,S);delta=Math.max(delta,m-Math.max(0,S-m-P));P+=c;}w[S]=delta;}return w;});
for(let r=0;r<325;r++){
 if(r<146){for(let j=r+1;j<N;j++)sum[j]+=d[j-1-r];
 if(r+1===cuts[k+1]){for(let j=r+1;j<N;j++){u[j]=Math.max(u[j]-sum[j],curve[k][sum[j]]);sum[j]=0;}k++;}}
 else{if(r===146){for(let j=147;j<N;j++){if(u[j]>umax){umax=u[j];uj=j;}if(u[j]<=1)hit[j]=146;}resetCap=d.subarray(0,N-r).reduce((a,b)=>Math.max(a,b),0);}
 for(let j=r+1;j<N;j++){ones[j]+=d[j-1-r];if(!hit[j]&&ones[j]>=u[j]-1){hit[j]=r+1;if(r+1>firstLast){firstLast=r+1;firstLastJ=j;holdAt=u[j];}}}}
 for(let i=0;i<N-r-1;i++){const q=d[i+1]-d[i];d[i]=q<0?-q:q;}
}
let lastFail=0,fail=0;for(let j=147;j<N;j++)if(!hit[j]){lastFail=j;fail++;}
return {N,last:p.at(-1),cuts,caps,umax,uj,firstLast,firstLastJ,holdAt,lastFail,fail,resetCap,hitPrime:p[firstLastJ]};
};
const x=run();
if([x.N,x.last,x.umax,x.firstLast,x.firstLastJ,x.lastFail,x.fail,x.resetCap].join()
   !=="1048576,16290089,50,266,960998,188,18,1")throw Error(JSON.stringify(x));
console.log(x);
```