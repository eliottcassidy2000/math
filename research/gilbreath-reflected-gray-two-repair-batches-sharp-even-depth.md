# Reflected Gray repair: the parity surcharge is sharp at every even depth

Keep the matched, reflected Gray cycles on two layers of L=2^(2s) vertices each, s≥2, as the first audit. With two adaptive **repair batches**, the exact worst-case additional number of aligned cube comparisons is **2^s+2**. Thus the full three-batch total is N+sqrt(N/2)+2, N=2L. No rereads are needed. This sharpens the [all-even-depth lower bound](https://github.com/eliottcassidy2000/math/blob/31a75d20ef49f6383d45a66340ac7b10cd8bc6f9/research/gilbreath-gray-balanced-first-batch-strict-parity-surcharge.md) and extends the [32-site exact construction](https://github.com/eliottcassidy2000/math/blob/b3d2c75f8ad5b976d71014c2d78c3191f3a88807/research/gilbreath-gray-subblock-external-chord-exact-32.md).

## Two aligned batches

A clean audit is repaired by majority on three distinct cross reads. For a failed-layer audit let t index its faulty edge, i.e. the edge from i to i+1 cyclically at t=i. After integrating the observed cycle in each layer, a cross read at i has normalized value gamma XOR [t<i]. A chord (i,j), i<j, in the failed layer reads [i≤t<j]. Cross read zero determines gamma. Put B=2^s, H=L/2, K=H/B=B/2.

Batch 1: cross at 0 and H and, in the failed layer, read the K−1 chords (jB,L−1−jB), 1≤j<K. Each is a literal flip of the highest reflected Gray bit. The read at H chooses which half of the cycle contains t. Within either half every one of the K−1 chords is a one-time threshold and their switch positions are distinct. The low-half boundaries are the multiples jB. The high-half internal boundaries are H+jB−1 (1≤j<K), rather than H+jB. Consequently the low half gives aligned blocks of B, and the high half gives one of B−1, then blocks of B shifted left one step, then one of B+1. Every candidate block is contained in the union of an aligned B-block [x,x+B−1] and its immediately preceding fault slot x−1. The two halves are genuinely distinguished; no reconstruction from their union is needed.

Batch 2 for B≥8: on the aligned B-block use the external-threshold bank of the 32-site construction, reproduced here. Write h=B/2. In local indices use (i,B−1−i) for 1≤i≤h−2 and (h,B−1). Also connect x+h−1 with its top-bit partner L−1−(x+h−1), outside the block. This last chord restricts to a threshold at x+h−1. On the left interval the inner comparison switches are distinct one-off jumps; on the right interval they are also distinct one-off jumps, apart from the seam chord which switches twice with at least one one-off jump between its switches. Hence all B words are distinct. The possible extra t=x−1 separates from those B words by the cross read at x, because gamma is known. Only branches with x−1 possible need that read. It is fresh: then x>H. The external chord is fresh too: its endpoints have residues h−1 and h modulo B, whereas the first-batch chord endpoints have residues 0 and −1. The budget is B/2+1.

For B=4, use (x,x+3) and cross reads at x+1,x+2. On the five possible t=x−1,x,x+1,x+2,x+3, the two known-gamma thresholds group them 2,1,2. The chord splits both pairs. This also works on every subset and uses no rereads.

The two budgets add to K+1+B/2+1=B+2, the existing lower bound. The same construction works for a proper power-of-two block size B≥4 with B≤L/4, giving L/(2B)+B/2+2 even if log₂ L is odd, without claiming sharpness there.

## How the old charts enter

The archive supplies [nested comparison carries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/perpendicular-staircase-nested-comparison-carries.md), [golden tournament seam register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tiling-slides-golden-memory-square-sum-graceful-registers.md), [wedge endpoint capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/wedge-blocker-tournament-score-capacities.md). Here the nested carry is only one misplaced fault slot, so its conditional read is literally one bit. As in the golden seam register, the first-batch output keeps a marked half and a residual state rather than erasing which side produced it. Endpoint capacity is priced on the physical cube, not on an unconstrained query alphabet: one top-bit chord pays for two threshold endpoints of opposite parity. Unlike the wedge score problem this is not an orientation existence result.

This reconstructs a parity tape from this fixed audit, not integer prime-gap heights. The following independent finite replay checks physical edges, freshness and answer signatures, not the source of the lower bound.

```js
function replay(L,B) {
 const H=L/2,K=H/B,g=i=>i^(i>>1), sorted=(a,b)=>[Math.min(a,b),Math.max(a,b)];
 const F=[[0,null],[H,null]];
 for(let j=1;j<K;j++)F.push([j*B,L-1-j*B]);
 const query=([a,b],t,c)=>b===null?c^+(t<a):+(a<=t&&t<b);
 const word=(qs,t,c)=>qs.map(q=>query(q,t,c)).join('');
 const chk=([a,b])=>{if(b===null)return;const v=g(a)^g(b);if(a>=b || (v&(v-1)) || b-a===1 || b-a===L-1)throw Error('not a fresh cube chord');};
 const seen=new Map;
 for(let t=0;t<L;t++)for(let c=0;c<2;c++){const s=word(F,t,c);if(!seen.has(s))seen.set(s,[]);seen.get(s).push([t,c]);}
 for(const X of seen.values()){
  const lo=X[0][0],hi=X.at(-1)[0],x=Math.floor(hi/B)*B;
  if(lo<x-1 || hi>=x+B)throw Error('bad block');
  const U=[];
  if(B===4) U.push([x,x+3],[x+1,null],[x+2,null]);
  else {const h=B/2,v=x+h-1;U.push(sorted(v,L-1-v),[x+h,x+B-1]);for(let i=1;i<=h-2;i++)U.push([x+i,x+B-1-i]);if(lo<x)U.push([x,null]);}
  if(U.some(q=>F.some(p=>String(p)===String(q))))throw Error('reread');
  [...F,...U].forEach(chk);
  if(new Set(X.map(([t,c])=>word(U,t,c))).size!==X.length)throw Error('collision');
  if(U.length>B/2+1)throw Error('over budget');
 }
 return [L,B,F.length+B/2+1];
}
for(let L=16;L<=4096;L*=2)for(let B=4;B<=L/4;B*=2)replay(L,B);
```
