# Auditing the noisy square-sum cycle palette after seeing the board

December 18, 2026. Transfer the [post-observation Hamilton-path sensor test](https://github.com/eliottcassidy2000/math/blob/468120ba9d9236ed3cc9842885b26be23bf0538e/research/first25-verify-physical-edge-sensors-after-noisy-frame.md) to the *cycle-state* code at size 25. As in [Littlewood’s fixed-bank result](https://github.com/eliottcassidy2000/math/blob/f30380a7b332e7f4d4b98244e6c4175de29f8c63/research/littlewood-first-25-square-sum-noisy-palette-exact-budget.md), all square-label parities are trusted. Now first receive the full physical edge frame with at most t wrong edge bits; only afterwards can independently trusted individual edges be audited. A new audit is not a reread of the faulty sensor.

The exact worst-case budgets are:

| bad edges allowed | maximum candidates left by noisy frame | adaptive audits | audits chosen together after frame |
|---:|---:|---:|---:|
| 0–2 | 1 | 0 | 0 |
| 3–5 | 2 | 1 | 1 |
| 6 | 4 | 2 | 2 |
| 7 | 5 | 3 | 3 |
| 8 | 6 | 3 | 3 |
| 9 | 8 | 3 | 4 |
| 10 | 10 | 4 | 4 |
| 11 | 12 | 4 | 4 |
| 12 | 14 | 4 | 4 |
| ≥13 | 16 | 4 | 4 |

The feedback benefit at nine corruptions is not just about the candidate count: an eight-element list below has only *one* balanced physical edge type. Three simultaneous bits would need three balanced types because an injective map from eight states uses the entire binary three-cube.

## Exact compression and witness

Use the fundamental-cycle indexing from Littlewood. The sixteen compatible states, after translation by any one cycle with the given palette, are the sixteen invisible differences. The nine nonzero response types have bit masks over these states
    27030, 65280, 21930, 43690, 39270, 52428, 26214, 38550, 61680
and respective multiplicities 3,6,2,2,5,2,1,1,2; the other eight edge positions have constant zero after translation. If a type has multiplicity m and the noisy report has a ones, its contribution to a candidate's distance is a when the candidate reads zero and m−a when it reads one. Thus a reported board is exactly compressed by its nine counts. Constant edge errors only shrink a candidate set, so dropping that cost is legitimate for maximization. Every nine-count tuple is realized by an actual noisy frame and every nonempty distance list is consistent with the assumed bound.

For t=9 take noisy ones on zero-based edges 6,9,27,10,11 of the translated frame. The candidate mask is 1757 and the type splits have sizes of the 1-shore (3,2,3,3,2,5,4,5,3). So no three types distinguish the list simultaneously. With adaptive reads, test type 6 (zero-based) first. On zero read type 0 and then 2; on one read type 1, and finish with type 0 or 2 according as its answer is zero or one. These three levels distinguish all eight candidates.

## Replay (JavaScript)

```js
const A=[[27030,3],[65280,6],[21930,2],[43690,2],[39270,5],
         [52428,2],[26214,1],[38550,1],[61680,2]];
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k};
const memo=new Map, fmemo=new Map;
function dp(S){
 if((S&(S-1))===0)return 0;
 if(!memo.has(S)){
  let z=99;
  for(const [q] of A){const a=S&q,b=S^a;
   if(a&&b)z=Math.min(z,1+Math.max(dp(a),dp(b)));
  }
  memo.set(S,z);
 }
 return memo.get(S);
}
function fixed(S){
 if(fmemo.has(S))return fmemo.get(S);
 for(let k=0;k<=4;k++)for(let B=0;B<512;B++)if(pc(B)===k){
  const out=new Set;
  for(let j=0;j<16;j++)if(S>>j&1){
   let u=0;for(let i=0;i<9;i++)if(B>>i&1)u|=(A[i][0]>>j&1)<<i;
   out.add(u);
  }
  if(out.size===pc(S)){fmemo.set(S,k);return k;}
 }
 throw Error("a basis suffices");
}
const best=Array.from({length:25},()=>[0,0,0]),C=Array(16).fill(0);
let frames=0;
function go(i){
 if(i===9){
  frames++;
  for(const t of new Set(C)){
   let S=0;for(let j=0;j<16;j++)if(C[j]<=t)S|=1<<j;
   const b=best[t];b[0]=Math.max(b[0],pc(S));b[1]=Math.max(b[1],dp(S));b[2]=Math.max(b[2],fixed(S));
  }
  return;
 }
 const [m,n]=A[i];
 for(let a=0;a<=n;a++){
  for(let j=0;j<16;j++)C[j]+=(m>>j&1)?n-a:a;
  go(i+1);
  for(let j=0;j<16;j++)C[j]-=(m>>j&1)?n-a:a;
 }
}
go(0);
for(let t=1;t<25;t++)for(let i=0;i<3;i++)best[t][i]=Math.max(best[t][i],best[t-1][i]);
if(frames!==54432||best[9].join()!=="8,3,4"||best[10].join()!=="10,4,4")
 throw Error(JSON.stringify(best));
console.log(best);
```

The decision-tree recursion is exact because the first honest audit partitions the current list, and the two branches thereafter can use different edges. The fixed check enumerates exactly the subsets of named response types that separate the list; two edges of the same type never improve a trusted audit. Maxima at omitted radius thresholds carry forward because a frame’s list changes only when entering at one of its candidate distances. The [landmark cut selector](https://github.com/eliottcassidy2000/math/blob/828ee42007e43db0f66b9bbaf26da042e4041da1/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/LANDMARK_CUT_SELECTOR.md) supplies the fixed separation model; the [Petersen physical-read budget](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/research/moore-physical-cut-one-lie-exact-petersen-budget.md) supplies the feedback distinction. None of these audit bounds changes the static noisy-bank threshold or concerns recovery of a Hamilton path.
