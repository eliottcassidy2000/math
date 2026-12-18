# Exact span thresholds for two signed collars and an unsigned first hit

**Finite, exact, on consecutive primes as well as in the common-wheel model.** Following [Odlyzko's absolute-difference convention](https://doi.org/10.1090/S0025-5718-1993-1182247-7), let depth 0 denote the physical gap vector g. Compare the [unbalanced exact signed collars](https://github.com/eliottcassidy2000/abstract-structures/blob/44a63d3787a64e7aadd4bb270a4eee0dfaffed46/abstract-concepts/gilbreath-two-signed-collars-first-zero-sharp-width.md), the [equal first-drop-height result](https://github.com/eliottcassidy2000/math/blob/d254b59ddd0a9da17a55f37948766d9ee8ed5b49/research/gilbreath-exact-two-collars-and-equal-first-drop-height.md), and the [actual-prime common-exit card](https://github.com/eliottcassidy2000/abstract-structures/blob/422d42aef51055ae295514b56192f0d1ac4d4d6f/abstract-concepts/gilbreath-two-collar-actual-prime-exit-alias.md). The new question is the **sharp physical span** at the shortest balanced length, with an equal old apex and, optionally, the next exact unsigned height on each side.

## The readout

Keep the exact ordinary signed difference values at depths 0,1,2 on both edges. Their triangular binomial maps identify the first and last three raw gaps. Also keep the total span, the old unsigned apex, and the whole ordered half-gap word modulo q. Require both first hits to be finite and their depths to differ. The unsigned first hit is separately tested as either the first strict exceedance of the first gap or the first zero; these are different predicates.

Eight raw gaps are necessary: up to six the collars determine everything, and at seven the known sum recovers the only hidden gap. At eight the hidden pair has a known sum, making this the first genuine balanced ambiguity. A pair has exactly eight shared prime offsets and differs in just one offset in each tape; the union has ten offsets. Its being admissible at all primes is therefore equivalent to missing a class in each of 2,3,5,7. In the distinct actual-prime windows below the starts may differ; the joint wheel assertion is about the aligned union of offsets, not a claim of a single actual start. In general individual admissibility need not imply joint admissibility. Two actual windows above 7 with starts in the same residue class modulo 210 do automatically have a jointly admissible union, since the common residue itself avoids zero for each of 2,3,5,7.

## Exact thresholds in the common-wheel model

Each entry is minimum physical span; the number of unordered minimizing pairs is in parentheses. The two columns of residue precision mean actual half gaps, not raw gaps.

| First-hit test | q=1 | q=2 | q=4 | q=8 |
|:---|---:|---:|---:|---:|
| First strict exceedance of first gap | 40 (1) | 42 (4) | 42 (4) | 44 (1) |
| First zero | 36 (4) | 38 (1) | 42 (2) | 50 (1) |
| First zero, also equal left depth-3 height | 38 (1) | 38 (1) | 46 (1) | 56 (6) |

The direct prime checks exhibit both members of the sample pairs supplied to the script as consecutive windows. There is no prime-tuple assumption and no claim that all admissible pairs are realized.

## Two unsigned reads do not close the seam

At span 56, take windows beginning at **1,382,103,011** and **11,951,711**. Their raw gaps and left unsigned height traces are

    (2,4,12, 2,18,10,2,6) -> (2,2,6,4,0,2,2,0)
    (2,4,12,18, 2,10,2,6) -> (2,2,6,4,4,2,2,0).

The full ordered half-gap rows are the same mod 8, both signed collars are exact, both unsigned depth-3 edge heights are 4, and both apices are 0, and both starts are 191 mod 210. Yet one first reaches zero at depth 4 and the other at depth 7. Since even a left-only extra height needs span at least 56 in the joint-wheel model, the minimum is still exactly 56 if both next heights are kept. It is therefore also the exact minimum for actual prime windows above 7 with a common starting residue modulo 210. This is an obstruction for the specified readout in the prime interior, **not** a counterexample at prime 2, a statement about the mandatory Pascal products, or a result about the 21 fixed phase receipts.

The actual two-coordinate seam is transparent here: known span determines one hidden gap from the other. One exact ordinary signed mixed read of depth 3 on the left would recover g[3] from g[0:3], then g[4] from the span. A pair of unsigned reads need not do that. The stronger ambiguity comes from *which* interior fold took place rather than from unrecorded total height.

## Exact replay

The lower-bound loop enumerates positive even compositions, so every candidate raw gap word through the witness cap occurs exactly once. It keys on the six known raw gaps and the old apex; the common sum is the outer loop. Every prime interval named above is individually verified by trial division for **all integers** in the interval, including possible skipped primes. Compare the [compact wheel search pattern](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-marked-prime-comparisons/two-wheel-hole-domino-compactness.md) and the [exact continuation-state tests](https://github.com/eliottcassidy2000/math/blob/437de6075206ad3b6d638b4ea3af39e0b8871444/research/gilbreath-mixed-collar-minimal-continuation-state.md).

```js
const records=[{"target":"up","q":1,"s":40,"g":[[4,2,4,2,12,10,2,4],[4,2,4,12,2,10,2,4]],"p":[2594947,426676087]},{"target":"up","q":4,"s":42,"g":[[2,4,2,4,14,4,2,10],[2,4,2,12,6,4,2,10]],"p":[1230572501,7335941]},{"target":"up","q":8,"s":44,"g":[[2,4,6,2,18,4,6,2],[2,4,6,18,2,4,6,2]],"p":[2048182847,184033427]},{"target":"zero","q":1,"s":36,"g":[[2,6,4,6,8,4,2,4],[2,6,4,8,6,4,2,4]],"p":[431,781302911]},{"target":"zero+","q":2,"s":38,"g":[[2,6,4,2,10,6,2,6],[2,6,4,6,6,6,2,6]],"p":[68566709,7447049]},{"target":"zero+","q":4,"s":46,"g":[[10,2,6,4,14,4,2,4],[10,2,6,12,6,4,2,4]],"p":[356033641,1661528821]},{"target":"zero+","q":8,"s":56,"g":[[2,4,12,2,18,4,6,8],[2,4,12,18,2,4,6,8]],"p":[342488411,715409291]},{"target":"zero++","q":8,"s":56,"g":[[2,4,12,2,18,10,2,6],[2,4,12,18,2,10,2,6]],"p":[1382103011,11951711]}];
const P=[2,3,5,7], F=P.map(p=>(1<<p)-1);
// A pair shares 8 of its 9 offsets, so its union has 10 offsets.
// Primes bigger than 10 cannot be filled, including 11.
const offsets=g=>{let s=0;return [0,...g.map(x=>s+=x)];};
const masks=g=>P.map(p=>offsets(g).reduce((m,x)=>m|(1<<(x%p)),0));
const fold=g=>{const t=[];while(g.length){t.push(g[0]);g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));}return t;};
const up=t=>t.findIndex(v=>v>t[0]), zero=t=>t.indexOf(0);
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d+=d===2?1:2)if(n%d===0)return false;return true;};
for(const {target,q,s,g,p} of records){
  const a=g.map(offsets),t=g.map(fold),w=g.map(masks),h=t.map(target==="up"?up:zero);
  if(a.some(x=>x.at(-1)!==s)||g[0].some((x,i)=>(x-g[1][i])%(2*q))||
     [0,1,2,5,6,7].some(i=>g[0][i]!==g[1][i])||t[0][7]!==t[1][7]||
     h.some(v=>v<0)||h[0]===h[1]||F.some((f,i)=>(w[0][i]|w[1][i])===f)||
     (target.startsWith("zero+")&&t[0][3]!==t[1][3])||
     (target==="zero++"&&fold(g[0].slice().reverse())[3]!==fold(g[1].slice().reverse())[3]))throw Error(JSON.stringify({target,q,g}));
  for(let i=0;i<2;i++){
    const A=new Set(a[i]);
    for(let d=0;d<=s;d++)if(prime(p[i]+d)!==A.has(d))throw Error([p[i],d]);
  }
  console.log(target,q,s,h,p.map(x=>x%210));
}
const found={};
for(let s=16;s<=56;s+=2){
  const m=new Map();
  function dfs(g,rest){
    if(g.length<7){for(let n=2;n<=rest-2*(7-g.length);n+=2)dfs([...g,n],rest-n);return;}
    g=[...g,rest];
    const w=masks(g);if(w.some((z,i)=>z===F[i]))return;
    const t=fold(g),u=up(t),z=zero(t);if(u<0&&z<0)return;
    const k=[...g.slice(0,3),...g.slice(5),t[7]].join(), a=m.get(k)??[];
    for(const v of a){
      if(F.some((f,i)=>(w[i]|v.w[i])===f))continue;
      for(const q of [1,2,4,8]){
        if((g[3]-v.c)%(2*q))continue;
        for(const [name,yes] of [
          ["up",u>=0&&v.u>=0&&u!==v.u],
          ["zero",z>=0&&v.z>=0&&z!==v.z],
          ["zero+",z>=0&&v.z>=0&&z!==v.z&&t[3]===v.f]
        ])if(yes){const id=name+q;found[id]??=[s,0];if(found[id][0]===s)found[id][1]++;}
      }
    }
    a.push({w,c:g[3],u,z,f:t[3]});m.set(k,a);
  }
  dfs([],s);
}
const expect={"up1":[40,1],"up2":[42,4],"up4":[42,4],"up8":[44,1],
"zero1":[36,4],"zero2":[38,1],"zero4":[42,2],"zero8":[50,1],
"zero+1":[38,1],"zero+2":[38,1],"zero+4":[46,1],"zero+8":[56,6]};
for(const k of Object.keys(expect))if(String(found[k])!==String(expect[k]))throw Error(JSON.stringify(found));
console.log(found);
```
