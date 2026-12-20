# Full-prime admissible unit-deficit endpoint scores at depths nine and ten

Let x be an integer base row in [0,M] with depth-n apex M−1. The positive half-gaps are g_i=x_i+1 and the wheel tests the offsets from the ordinary gaps 2g_i. Keep **two** endpoint scores:
- the balanced endpoint distance to {0,M} on x, as in [Euler's depth-nine test](https://github.com/eliottcassidy2000/math/blob/17c465818262f2c7d57a13662a18877141bc4270/research/euler-gilbreath-unit-deficit-depth-nine-wheel105.md);
- the balanced endpoint distance to {0,M+1} on g, as in [Littlewood's full-prime flank join](https://github.com/eliottcassidy2000/math/blob/970647601b4dd4b8727cb143c723833719e9ef9d/research/littlewood-gilbreath-prime-wheel-balanced-unit-loss-flanks.md).

These differ: at a low endpoint adding one changes its deviation, while at a high endpoint it need not. The complete residue histograms for the maximum attainable score on each cap class are:
```
depth   wheel     score convention     empty     0     1     2    3
 9       105          on x              34      35    12    24    0
 9      1155          on x             375     385   131   264    0
10      1155          on x             375       0   505   275    0
10      1155          on g             375       0    10   517  253
```
At depth nine adding prime 11 changes **only** M≡210 mod 1155, turning score 1 into an empty class. No score-2 class disappears. At depth ten the actual cap may vary but its class determines the stable score: 275 classes reach Euler's score 2, whereas 253 reach Littlewood's score 3. A depth-ten witness for score 2 on x occurs at M=1157 with base
```
1155,1157,2,1,1157,1157,0,1157,1,1155,4
```
and passes all primes. These are admissible positions, not proven actual consecutive prime blocks.

## Exhaustiveness and uniformity

Use the [marked unit-deficit transport](https://github.com/eliottcassidy2000/math/blob/5c1bba15d866a23eae493e542efb17f596efbd1a/research/hadamard-gilbreath-unit-deficit-sharp-depth-seventeen.md). At row k each deviation is bounded by B_k=binom(k−1,⌊(k−1)/2⌋), and interior deviations by B_(k−1). For M>B_n+2B_(n−1) cap bits and signed errors transport bijectively. This gives M≥141 and M≥267, respectively. Each half-gap is affine in M with slope 0 or 1 under transport. Its endpoint score under either convention is stable (the integer lower bound on M and these B_n ensure no midpoint crossing). The even ordinary gaps miss a residue at 2, and more than n+2 residues at any odd prime cannot be filled by n+2 sites. Thus the wheels through 11 are full-prime tests at both of these depths.

Enumerate all bases by following a larger parent of the marked apex while reversing. Its value is always at least M−1. If the child is w, the two parents are w+l and l for an integer 0≤l≤M−w. Every other parent then has its two possible values determined by one placed parent and the known child; discard outcomes outside [0,M]. Reflect to fix the first larger parent on the left; ties do not prevent existence of a marked path. Repeated rows with the same mark may be merged. Score a completed base only after every prime passes at the same cap class; by CRT its per-prime start offsets may be chosen independently. The witness and histogram do not assume a prime-tuples conjecture.

## Replay

```js

function rows(M,n){
 let level=[[[M-1],0]];
 for(let k=0;k<n;k++){
  let out=new Map();
  for(const [old,p] of level){
   for(let l=0;l<=M-old[p];l++)for(let bit=0;bit<2;bit++){
    if(!k&&bit)continue; const m=p+bit, seq=Array(old.length+1);
    seq[m]=old[p]+l;seq[p+1-bit]=l;
    let order=[];for(let i=p-1;i>=0;i--)order.push([i,i+1,i]);for(let i=p+2;i<seq.length;i++)order.push([i,i-1,i-1]);
    function ext(k){
     if(k===order.length){let key=m+':'+seq.join(',');if(!out.has(key))out.set(key,[seq.slice(),m]);return}
     const [i,j,h]=order[k],v=seq[j],b=old[h];
     if(v+b<=M){seq[i]=v+b;ext(k+1)}
     if(b&&v-b>=0){seq[i]=v-b;ext(k+1)}
    }
    ext(0);
   }
  }
  level=[...out.values()];
 }
 return [...new Map(level.map(([r])=>[r.join(','),r])).values()];
}
function wheel(n,M,primes,shift=false){
 const A=rows(M,n), cap=primes.reduce((a,b)=>a*b,1),D=[];
 const lifted=A.map(row=>({row:row.map(v=>[+(2*v>M),v-(2*v>M?M:0)]),score:Math.min(row[0]+Number(shift),M-row[0],row[n]+Number(shift),M-row[n])}));
 const c=new Map();
 for(let p of primes){
   c.set(p,Array.from({length:p},(_,r)=>lifted.map(a=>{
    let x=0,mask=1;for(const [b,e] of a.row){x=(x+2*(b*r+e+1))%p;mask|=1<<((x+p)%p)}
    return mask!==((1<<p)-1)
   })));
 }
 for(let r=0;r<cap;r++){
  let h=-1;for(let i=0;i<lifted.length;i++){if(lifted[i].score<=h)continue;if(primes.every(p=>c.get(p)[r%p][i]))h=lifted[i].score}D.push(h);
 }
 return {A:A.length,D,hist:D.reduce((a,b)=>(a[b]=(a[b]||0)+1,a),{})};
}

const E=wheel(9,141,[3,5,7]), F=wheel(9,141,[3,5,7,11]);
const G=wheel(10,267,[3,5,7,11]), H=wheel(10,267,[3,5,7,11],true);
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!eq(E.hist,{0:35,1:12,2:24,'-1':34})||
   !eq(F.hist,{0:385,1:131,2:264,'-1':375})||
   !eq(G.hist,{1:505,2:275,'-1':375})||
   !eq(H.hist,{1:10,2:517,3:253,'-1':375})) throw Error('histogram');
const diff=F.D.map((v,r)=>[r,E.D[r%105],v]).filter(([,a,b])=>a!==b);
if(!eq(diff,[[210,1,-1]])) throw Error('exception');
```

## Depth ten at the small caps

The same enumeration without transport, for M=1 through 266, gives 88 empty caps, 115 with optimum 1, and 63 with optimum 2 in the x convention. Hence the all-prime maximum on x is at most 2 for every integer cap, not just stable caps. Smallest attaining cap is M=8, with row (2,1,8,8,0,8,1,6,4,0,5). This extra exact check derives from the same enumeration above:

```js
const small={};
for(let M=1;M<267;M++){
 let S=-1;
 for(const a of rows(M,10)){
  const sc=Math.min(a[0],M-a[0],a[10],M-a[10]);
  if(sc<=S)continue;
  if([3,5,7,11].every(p=>{
   let x=0,mask=1;
   for(let y of a){ x=(x+2*(y+1))%p; mask|=1<<x; }
   return mask!==(1<<p)-1;
  })) S=sc;
 }
 small[S]=(small[S]||0)+1;
}
if(!eq(small,{1:115,2:63,'-1':88})) throw Error('small histogram');
```
