# Coordinated losses in the Brier wheel: moving one guard helps until the outage is large

Starting points: [Euler's six pointwise erasure masks](https://github.com/eliottcassidy2000/math/blob/e0a10ce1130c9465932f418ef9196890e2e20a0a/research/euler-brier240-joint-erasure-six-masks.md), [Erdős's one-erasure signed-cell frontier](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-brier240-fixed-template-erasure-pareto.md), and [Gauss's four mobile 18-guard covers](https://github.com/eliottcassidy2000/math/blob/12b88b5cb4d0e346ff2513354888aa71ec283425/research/gauss-brier240-one-rephase-eighteen.md). These give three different quantifier orders. Here a *single coordinated set of t primes* is erased on both signs. We maximize unsigned loss (a phase loses either sign) or signed loss (count the two signs separately). These are not the complement of the Euler pointwise guaranteed mask, which lets the erasure depend on the phase.

## Result

All 24 fixed 19-guard assignments have worst unsigned losses 108 and 150 under one and two erasures, respectively, and the four mobile 18-guard assignments tie them. At three erasures the exact maxima separate: **180** lost phases in the mobile family, **181** in the 16 fixed covers keeping order 80, **182** in the other eight fixed covers. The maximizing three-guard erasure is uniquely **{3,5,13}** in all 28 cases. Worst signed losses at three erasures are **200,201,202**, respectively. The sign statistic and the phase statistic therefore agree on the direction of the improvement at this budget.

For t=1,2,..., the complete worst-case rows are:

| Bank | Unsigned (out of 240) |
|---|---|
| Fixed, with order 80 | 108, 150, 181, 195, 209, 224, 228, 233, 236, 238, 239, 240, 240, 240, 240, 240, 240, 240, 240 |
| Fixed, without order 80 | 108, 150, 182, 196, 210, 226, 230, 234, 237, 238, 239, 240, 240, 240, 240, 240, 240, 240, 240 |
| Mobile (18 guards) | 108, 150, 180, 194, 208, 222, 228, 232, 236, 239, 240, 240, 240, 240, 240, 240, 240, 240 |

| Bank | Signed (out of 480) |
|---|---|
| Fixed, with order 80 | 108, 166, 201, 237, 272, 308, 341, 364, 384, 404, 419, 434, 444, 454, 462, 470, 475, 478, 480 |
| Fixed, without order 80 | 108, 166, 202, 238, 274, 310, 343, 366, 388, 408, 423, 438, 448, 458, 466, 474, 476, 478, 480 |
| Mobile (18 guards) | 108, 166, 200, 236, 270, 306, 339, 362, 382, 398, 413, 428, 440, 450, 460, 468, 476, 480 |

The smaller bank stops dominating eventually: at ten erasures it loses **239** unsigned phases, versus **238** in either fixed family. Its signed-cell curve instead first reverses at seventeen. Row-by-row optima are taken separately at each budget, not forced to come from a nested erasure sequence.

Every bank has exactly **one** phase that survives *every* two-guard erasure, and none that survives three. Depending on the clause from the order-16/48 kit this one phase is 55 or 175. In the mobile bank it has three supporting minus primes and four supporting plus primes. It does not follow that only one phase survives a given coordinated two-prime deletion: in fact at least 90 survive any given such deletion.

## All 224 cover-valid sign lifts preserve the entire profile

Apply the sign blocks in [Weil's 19-guard classification](https://github.com/eliottcassidy2000/math/blob/a8c74bd5332b27e514cc323891eba5d7d6533987/research/weil-brier240-sign-lock-and-sharp-noisy-parity-reads.md) and [Gauss's mobile sign classification](https://github.com/eliottcassidy2000/math/blob/95dbc7dc86817f4e04a965cc5b91f83b546a16d4/research/gauss-brier18-sign-lock-four-mask-noise.md). All 192 fixed lifts and 32 mobile lifts keep both entire profiles in the appropriate row above. They still have unique worst three-prime set {3,5,13}; the unique universally two-erasure-safe phase is still 55 or 175, with side multiplicities 3 and 4 in either order. A global lane swap changes neither statistic, so the replay checks only four lifts per template after fixing the first sign block. This does not assert that Shannon's globally minimal free-phase banks are all in these classified subfamilies.

## Direct Boolean-lattice calculation

At phase e mark the sets of prime labels M and P supporting its two signs. For a deleted set D the phase fails iff M⊆D or P⊆D. Thus the function of D is exactly the subset-zeta transform of the histogram that, for every phase, puts +1 at M, +1 at P, and −1 at M∪P. The signed statistic omits the subtraction. The use of the union in the subtraction is crucial; using the intersection would charge losses before the two signs actually fail together. A single histogram transform computes all coordinated erasure budgets, and a separate popcount on M and P computes pointwise guarantees.

```js
const old=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const D=[16,48,48,80,240,240];
const out=[];
const mode=(typeof process==='undefined'?'fixed':(process.argv[2]||'fixed'));
for(const [dyadic,A,B] of [[7,15,47],[15,23,39]])for(const [u,v] of [[A,B],[B,A]])
for(const [i,j,p,q] of mode==='mobile'?[[0,0,78,198]]:
 [[3,4],[3,5],[4,5]].flatMap(([i,j])=>[[i,j,78,198],[i,j,198,78]])){
 const R=old.concat([[0,16,dyadic, (dyadic+8)%16],
 [0,48,u,(u+24)%48],[0,48,v,(v+24)%48],
 ...(mode==='mobile'?[[61681,40,18,38]]:
 [[i,p],[j,q]].map(([k,e])=>[0,D[k],(e+D[k]/2)%D[k],e%D[k]]))]);


 for(let lift=0;lift<4;lift++){
 const active=R.map((v,k)=>{
  const middle=k>=14&&k<17;
  const other=mode==='mobile'?(k===13||k===17):k>=17;
  return ((middle&&(lift&1))||(other&&(lift&2)))?[v[0],v[1],v[3],v[2]]:v;
 });
 const name=[dyadic,u,v,i,j,p,q];
 let rails=Array.from({length:240},(_,x)=>[2,3].map(k=>active.reduce((m,row,l)=>(x%row[1]===row[k]?m+(1<<l):m),0)));
 const N=1<<R.length,F=new Int16Array(N),S=new Int16Array(N),pc=new Uint8Array(N);
 for(const [a,b] of rails){F[a]++;F[b]++;F[a|b]--;S[a]++;S[b]++}
 for(let j=1;j<N;j<<=1)for(let k=0;k<N;k+=2*j)for(let m=0;m<j;m++){F[k+j+m]+=F[k+m];S[k+j+m]+=S[k+m];}
 const max=Array(R.length+1).fill(-1),count=Array(R.length+1).fill(0),w=Array(R.length+1).fill(0);
 const signed=max.slice(); for(let m=0;m<N;m++){pc[m]=m?(pc[m>>1]+(m&1)):0;const t=pc[m];signed[t]=Math.max(signed[t],S[m]);if(F[m]>max[t]){max[t]=F[m];count[t]=0;w[t]=m}if(F[m]===max[t])count[t]++;}
 const primeIds=R.map((r,l)=>r[0]||`new-${r[1]}-${r[3]}`);
 const cut=w.map(m=>primeIds.filter((_,i)=>m>>i&1));
 out.push({lift,name,max,signed,count,cut,r2:rails.map((m,x)=>[x,...m.map(s=>pc[s])]).filter(([x,a,b])=>a>=3&&b>=3)});
 }
}
for(const a of out)console.log(a.lift,a.name,a.max,a.signed,a.count.slice(0,5),a.r2);
```

The scope is the classified 24 fixed assignments and four mobile assignments, not a universal robustness optimum over all larger period-240 banks. The initial zero-loss covers are checked independently by the fact that both supports are nonempty at every exponent. On these same exact boards the transform and a direct subset scan agree for each of the 24 fixed templates through four erasures.
