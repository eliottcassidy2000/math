# All eight radix-eight Pascal selectors on consecutive primes

Extend [Hardy's radix-four receipt](https://github.com/eliottcassidy2000/math/blob/8bc3b37fc651fb44be3318af34a5bb4684c878a3/research/gilbreath-all-four-pascal-selectors-three-trailing-blocks-and-loss-budget.md) using the [marked Newton collar and general selector identity](https://github.com/eliottcassidy2000/math/blob/921e074993d7806e27ef64d5d336aabd8eb06001/research/gilbreath-pascal-two-views-strip-all-ragged-defects.md). This is about eight **singleton residue selectors in radix eight**, not [Cauchy's eight distinct short-support views in radix four](https://github.com/eliottcassidy2000/math/blob/b5640da94b2f5d3c88e11d4f7a4572f7ca8c49c6/research/gilbreath-cyclic-pascal-erasure-view-exact-budget.md).

All eight physical views have full column rank in all 8,192 alignments at width P=1,024 on the actual consecutive odd-prime half-gap tape. At P=256 they likewise pass all 2,048 alignments. The worst cutoff is computed separately for each selector, not by assuming all have the same cost. Each entry gives (raw half-gap count, limiting start phase, requisite rows there).

| selector | P=256 | P=1024 |
|---:|---:|---:|
| 0 | 548387, 1315, 268 | 8493945, 6009, 1037 |
| 1 | 545992, 712, 267 | 8483701, 2933, 1036 |
| 2 | 549710, 78, 269 | 8465310, 8094, 1033 |
| 3 | 547735, 1943, 267 | 8498062, 7054, 1037 |
| 4 | 549856, 1760, 268 | 8483163, 7515, 1035 |
| 5 | 547694, 1390, 267 | 8513039, 3599, 1039 |
| 6 | 546071, 1559, 266 | 8505342, 3070, 1038 |
| 7 | 548005, 1189, 267 | 8523297, 3617, 1040 |

## Thinning and wall consequence

Let h=floor((s-e)/P) at a collar of terminal age e. After retaining rows q=0,…,h−m, the only possible missing Newton degrees are h−m+1,…,h. On Newton basis polynomials the XOR over submasks of c takes binom(8t+a,8b+d) to δ_(c,d) binom(t,b) by Lucas. Thus selector c kills the unknown tail precisely when (h−c mod 8)≥m. If that certified physical view has full rank, every retained ribbon has full rank by the width-reduction argument in the linked marked Newton proof. With one or more lost certificates, require a killer per possible loss plus one. For the measured bank, the earliest depth for universal m-block deletion with ℓ losses is the maximum, over h mod 8, of the (ℓ+1)-th smallest cutoff among valid killer selectors. This formula states the sharp guarantee based on the all-alignment per-selector dates; it does not assert a lower bound on any fancier jointly decoded view bank.

| allowed lost singleton views | m=1 | m=2 | m=3 | m=4 | m=5 | m=6 | m=7 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 8483163 | 8483163 | 8483701 | 8493945 | 8505342 | 8505342 | 8523297 |
| 1 | 8483701 | 8493945 | 8498062 | 8505342 | 8513039 | 8523297 | — |
| 2 | 8493945 | 8498062 | 8505342 | 8513039 | 8523297 | — | — |
| 3 | 8498062 | 8505342 | 8513039 | 8523297 | — | — | — |
| 4 | 8505342 | 8513039 | 8523297 | — | — | — | — |
| 5 | 8513039 | 8523297 | — | — | — | — | — |
| 6 | 8523297 | — | — | — | — | — | — |
| 7 | — | — | — | — | — | — | — |

In particular the four *even* selectors are all available by 8,505,342, guaranteeing six blocks discarded without a loss (retain at least one test after thinning). With all eight, m=7 works by **8,523,297**; m=6 survives one loss, and m=5 survives two. At e=0 and full width, the retained h−m+1 rows must be at least P, giving s≥P(P+m−1). For m=7, this puts the earlier black depth at least **1,054,720**. The previously obtained parity-cell floor (3,873,910 for even final height and 3,872,886 for odd by the original collar accounting) can be charged without the last seven rows of each ribbon. These are necessary conditions on sufficiently late actual hypothetical failures under the marked collar setup. No bound on integer height, late first failures, or Gilbreath proof follows.

## Replay

The latest eligible pivot argument is inherited; for clarity, each pivot is ordered by its smallest nonzero row. Restrictions to initial rows preserve precisely the pivots whose first nonzero row is in that restriction. The newest timestamps preserve precisely the spans of suffixes of the column stream. This allows extraction of the Pth eligible row in each window, and adding cP accounts for the farthest physical operand of each submask XOR. The extra primes generated past the reported cutoffs are not used in those receipts.

```js
function run(P,R,L){
  const N=(L*R+2*L)*P,X=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
  const M=new Uint32Array((X>>>6)+1),b=new Uint8Array(N);
  for(let j=3;j*j<=X;j+=2)if(!(M[j>>6]&(1<<((j>>1)&31))))for(let k=j*j;k<=X;k+=2*j)M[k>>6]|=1<<((k>>1)&31);
  let last=3,k=0;for(let p=5;p<=X&&k<N;p+=2)if(!(M[p>>6]&(1<<((p>>1)&31)))){b[k++]=((p-last)>>1)&1;last=p;}
  if(k!==N)throw Error("short prime tape");
  const W=Math.ceil(R/32), report=[];
  for(let c=0;c<L;c++){
    const A=new Int32Array(R*W),stamp=new Int32Array(R).fill(-1),u=new Int32Array(W);
    let win=[0];
    for(let j=0;j<(L+1)*P-1;j++){
      u.fill(0);
      for(let i=0;i<R;i++){const t=L*P*i+j;let v=0;for(let a=c;;a=(a-1)&c){v^=b[t+a*P];if(!a)break;}if(v)u[i>>5]|=1<<(i&31);}
      let time=j,w=0;
      while(w<W){
        const bits=u[w];if(!bits){w++;continue;}
        const pivot=(w<<5)+31-Math.clz32(bits&-bits),line=pivot*W;
        if(stamp[pivot]<0){A.set(u,line);stamp[pivot]=time;break;}
        if(stamp[pivot]<time){
          for(let l=w;l<W;l++){const old=A[line+l];A[line+l]=u[l];u[l]^=old;}
          const old=stamp[pivot];stamp[pivot]=time;time=old;
        }else for(let l=w;l<W;l++)u[l]^=A[line+l];
      }
      if(j<P-1)continue;
      let rank=0,i=-1,phase=j-P+1;
      for(let k=0;k<R;k++)if(stamp[k]>=phase&&++rank===P){i=k;break;}
      if(i<0)throw [P,R,c,phase,rank];
      const d=L*P*i+j+c*P+1;
      if(d>win[0])win=[d,phase,i+1];
    }
    report.push(win);
  }
  return {P,R,N,last,report};
}


const expected = [
[256,320,9916553,[[548387,1315,268],[545992,712,267],[549710,78,269],[547735,1943,267],[549856,1760,268],[547694,1390,267],[546071,1559,266],[548005,1189,267]]],
[1024,1088,159146887,[[8493945,6009,1037],[8483701,2933,1036],[8465310,8094,1033],[8498062,7054,1037],[8483163,7515,1035],[8513039,3599,1039],[8505342,3070,1038],[8523297,3617,1040]]]
];
for (const [P,R,last,report] of expected) {
  const r=run(P,R,8);
  if(r.last!==last || JSON.stringify(r.report)!==JSON.stringify(report)) throw r;
  console.log(r);
}
```
