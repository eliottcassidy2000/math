# Balanced gap shocks: span, cap, and a dyadic slope cancellation

The [one-gap shock](https://github.com/eliottcassidy2000/abstract-structures/blob/3b8038403abc31b0f8fdb2808aeb7315c347bcdb/concepts/exact-vs-noisy-traces/gilbreath-prime-window-single-gap-shock-threshold.md) moves the right endpoint, and [adding two equal positive shocks](https://github.com/eliottcassidy2000/math/blob/8d43141983c8f54a3b15d35e395b7fd5676a0068/research/heraclitus-gilbreath-equal-paired-shocks-integer-zero-rays.md) can cancel even the final constants. Here transfer a full-gap amount U from one middle gap to another. This freezes both endpoints, the full span, and with 4|U all prime labels modulo four. Named exterior source words stay fixed. Such a modified tape generally contains nonprimes; this is an audit of the integer array, not a result about real prime perturbations.

## Finite result: the original cap survives every balanced two-gap transfer checked

Use the [eleven actual width-eight zero windows](https://github.com/eliottcassidy2000/math/blob/12f15ab48c0384eda0eb563eeaec41762905dd85/research/gilbreath-fixed-weight-walsh-bound-and-width-eight-integer-cooling.md) and the two depth-128 continuations named in the one-gap result. For depth D move 4,8,… units between distinct zero-based full-gap indices in [8,min(D−1,126)], leaving every gap positive. In a second column of inference require the enlarged gap not to exceed the original **whole-span** maximum. The normalized output is formed by taking half-gaps and D−1 absolute differences.

Every one of the **661,810** positive-gap possibilities was checked, including all that respect the cap. **No capped move changed any output in any of the thirteen windows.** Without the cap, only three windows could be broken. The minimum amounts over all moves, before imposing the cap, are:

| first prime | depth | full-gap cap | first amount changing any | first amount changing all | positive-gap moves checked |
|---:|---:|---:|---:|---:|---:|
| 62,312,617 | 128 | 106 | 84 | 96 | 48,970 |
| 71,475,221 | 128 | 92 | none | none | 53,336 |
| 65,222,309 | 124 | 82 | none | none | 44,735 |
| 42,871,993 | 125 | 92 | 84 | none | 51,040 |
| 115,531,349 | 125 | 68 | none | none | 48,952 |
| 41,195,353 | 126 | 78 | none | none | 48,789 |
| 71,475,233 | 126 | 92 | none | none | 51,831 |
| 115,531,321 | 126 | 68 | none | none | 49,491 |
| 195,693,809 | 126 | 110 | 104 | none | 56,160 |
| 71,475,221 | 127 | 92 | none | none | 53,336 |
| 71,475,233 | 127 | 92 | none | none | 52,274 |
| 114,175,073 | 127 | 84 | none | none | 47,790 |
| 146,775,953 | 127 | 90 | none | none | 55,106 |

At depth 128 in the first span, moving +84 into gap 13 (originally 50) from gap 87 (originally 106) gives normalized output (2,2,0,0,0,0,0,0). Moving +96 the same way gives (4,4,2,2,4,4,4,4). In the second span there is no possible positive donor of 92 or more, and no smaller balanced move works. This is strong stability under the specified edit family; it does not say a maximum-gap condition proves the leading wall. Indeed the [separate in-cap omission failure](https://github.com/eliottcassidy2000/math/blob/652f2863102277ee2542afd37fc52eabed34a6f7/research/gilbreath-leading-wall-one-omission-census-and-two-omission-reset.md) changes which labels survive and the length of the tape. It is not a balanced two-gap move in a fixed interior window.

## A formal unbounded cancellation

On a fixed real or integer tape replace two entries by a_j+T and a_k−T. Large T here is a *formal signed input* once the donor is exhausted. Each cell is eventually affine. The leading-slope tape starts at +1 and −1 on the selected sites and zero elsewhere; take **ordinary absolute differences**, since |(a−b)T+c| has slope |a−b| for large T.

If the marked sites are separated by at least two, the first difference has only binary slopes, because the two impulse stencils do not overlap. Thereafter the slope row is the XOR of the two Pascal impulses. If the marked sites are adjacent, the first difference has the local packet 1,2,1, and the second difference is four consecutive ones. This equals the reversed, shifted binomial mask (1+z)^3 over F₂. At t≥2 steps of the gap fold, the adjacent response has mask (1+z)^(t+1), starting at output index j−t for j the smaller marked site. Against a single shock this is a one-depth phase shift, not a linear superposition of the two impulses.

Take t=2^r−1≥3 and an output whose entire dependency interval contains **both** marked sites. Separated sites each contribute one by the all-odd Mersenne row, hence cancel. Adjacent sites contribute zero because (1+z)^(t+1)=1+z^(t+1) and such a dependency interval never corresponds to either extreme index j−t or j+1. Thus the integer output is eventually **constant**, not necessarily zero, for every such balanced move. One step earlier the adjacent slope is one everywhere in this common cone; for nonadjacent sites it is one iff their indices have opposite parity. This establishes a dyadic slope cancellation distinct from the finite capped stability.

## Replay

Only the cone between the earliest and latest modified entries needs checking at each row. Outside that interval use the corresponding original row. If there are no changes left, subsequent rows are identical. Recompute every reported minimum witness directly by full folding as a check.

```js
function transfer(cases){
 const prime=p=>{for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return p>=3;};
 return cases.map(([D,p0,pEnd])=>{
  const p=[];for(let n=p0;pEnd?n<=pEnd:p.length<D+8;n+=2)if(prime(n))p.push(n);
  let M=[Int32Array.from(p.slice(1), (z,i)=>(z-p[i])/2)];
  while(M.length<D){const x=M.at(-1);M.push(Int32Array.from(x.slice(1),(z,i)=>Math.abs(z-x[i])));}
  const base=M.at(-1), half=M[0], lo=8, hi=Math.min(D-1,126), mx=Math.max(...half);
  const A=half.slice(),H=half.slice();
  function fold(j,k,t){
   A.set(half);A[j]+=t;A[k]-=t;
   let L=Math.min(j,k),R=Math.max(j,k),a=A,b=H;
   for(let r=1;r<D;r++){
    const prev=M[r-1],next=M[r];let l=Infinity,h=-1;
    for(let s=Math.max(0,L-1);s<=Math.min(R,next.length-1);s++){
     let e=Math.abs((s>=L&&s<=R?a[s]:prev[s])-(s+1>=L&&s+1<=R?a[s+1]:prev[s+1]));
     b[s]=e;if(e!==next[s]){l=Math.min(l,s);h=Math.max(h,s);}
    }
    if(h<0)return null;
    L=l;R=h;[a,b]=[b,a];
   }
   return Array.from(base,(x,i)=>i>=L&&i<=R?a[i]:x);
  }
  const report={p0,D,mx:2*mx,baseline:[...base],any:null,all:null,cappedAny:null,cappedAll:null,eligible:0};
  for(let t=2;t<mx;t+=2){
   for(let j=lo;j<=hi;j++)for(let k=lo;k<=hi;k++)if(k!==j&&half[k]>t){
    const cap=half[j]+t<=mx;
    report.eligible++;
    const o=fold(j,k,t);
    if(o){
     const q={j,k,fullDelta:2*t,recipientOriginal:2*half[j],donorOriginal:2*half[k],out:o};
     report.any??=q;if(cap)report.cappedAny??=q;
     if(o.every((x,i)=>x!==base[i])){report.all??=q;if(cap)report.cappedAll??=q;}
    }
   }
   if(report.all&&report.cappedAll)break;
  }
  return report;
 });
}
console.log(transfer([[128,62312617,null],[128,71475221,null],[124,65222309,65224477],[125,42871993,42874261],[125,115531349,115533641],[126,41195353,41197693],[126,71475233,71477669],[126,115531321,115533641],[126,195693809,195696353],[127,71475221,71477669],[127,71475233,71477717],[127,114175073,114177281],[127,146775953,146778469]]));
```
