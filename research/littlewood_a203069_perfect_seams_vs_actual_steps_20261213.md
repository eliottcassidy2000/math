# Perfect odd-composite seams capture vanishingly few actual steps

An odd composite sum is the legal-pair test for [A203069](https://oeis.org/A203069), not the greedy succession test. Count a repair only if it is an actual successive pair in the full permutation (with both labels at most q), or separately if it is an opposite-parity successive pair in the restricted order (delete labels >q). The latter pairs need not be full steps. Pair differences are XORs of the labels minus one.

## Finite census

At 64 rows the 224-repair optimum is unchanged. Over its rank-three kernels, at most **39 actual edges** are repaired, or **40 restricted opposite-parity edges**. Both maxima belong uniquely to the kernel {0,1,2,3,4,5,6,7}. It repairs just 68 odd-composite pairs, well below the arithmetic maximum 104. Thus arithmetic legality and actual-register alignment select different masks.

For q≥512 the following rows are **only** parity-crossing rank-three masks in which every opposite-parity repair has composite sum:

| q | Max actual steps | Max restricted opposite-parity steps | Actual steps of narrowest masks |
|---:|---:|---:|---:|
| 512 | 2 | 2 | 2 |
| 1024 | 5 | 5 | 0 (both) |
| 2048 | 9 | 9 | 4 |
| 4096 | 11 | 11 | 3 |
| 8192 | 6 | 6 | 0 |

The unique 446-position optimum at 512 repairs the full steps 126→129 and 384→387. See the [bandwidth census](https://github.com/eliottcassidy2000/math/commit/d9809576d2cb3624184602b77f817bd2a3e3ec4f) for why the good odd differences form four-point affine planes. To replay both scores, accumulate the XOR histogram of full steps and the separate histogram of opposite-parity restricted steps; score each subspace by summing the seven entries.

## A rank-independent upper bound

For every perfect kernel, every odd nonzero difference d has d≥c q^(1/5.2), from the [least-prime argument in the bandwidth note](https://github.com/eliottcassidy2000/math/commit/d9809576d2cb3624184602b77f817bd2a3e3ec4f), using [Xylouris](https://arxiv.org/abs/0906.2749). Choose H a power of two with c q^(1/5.2)/2 < H ≤ c q^(1/5.2). If both labels minus one are in the same H-block, their XOR is <H, so no repaired opposite-parity step stays within a block.

Full steps have numerical length at most 11. In the restricted order the displacement bound 8 still holds, hence numerical lengths are at most 17. A short edge crossing an H-block boundary has both endpoints within the corresponding fixed-length boundary window. Each vertex is on at most two successive edges. Therefore a perfect kernel of **any** rank captures only O(q/H)=O(q^(1−1/5.2)) steps in either read, regardless of how much of the legal-pair graph it captures. In particular it captures a vanishing fraction of the full path on labels through q: the displacement bound places all these labels by position q+8, and omitting at most eight outside labels from that prefix destroys at most sixteen full path edges.

## Replay (JavaScript)

```js
function check(q) {
 const pr=new Uint8Array(8*q).fill(1);pr[0]=pr[1]=0;for(let i=2;i*i<pr.length;i++)if(pr[i])for(let j=i*i;j<pr.length;j+=i)pr[j]=0;
 const pos=new Int32Array(q);pos.fill(-1);pos[0]=0;let seen=new Set([1]), old=1,ret=1; const full=new Int32Array(q), filt=new Int32Array(q);let last=1;
 while(ret<q){let v=old%2?2:1;for(;;v+=2){if(v+old>=pr.length)throw Error("sieve overrun");if(!seen.has(v)&&!pr[v+old])break;}seen.add(v);if(v<=q){pos[v-1]=ret++;if((last^v)&1)filt[(last-1)^(v-1)]++;last=v;if(old<=q)full[(old-1)^(v-1)]++;}old=v;}
 const good=[]; const g=new Set();
 for(let d=1;d<q;d+=2){const f=(q-1)^d;let a=f;while(!pr[d+2+2*a]&&a)a=(a-1)&f;if(q===64||!pr[d+2+2*a]){good.push(d);g.add(d)}}
 const spans=Array.from({length:q},(_,d)=>{let s=0;for(let i=0;i<q;i++)s=Math.max(s,Math.abs(pos[i]-pos[i^d]));return s;});
 let min=Infinity, nat=Infinity,w=[],nW=[], count=0, bestF=0,bestA=0,ctF=0,ctA=0,spec=[];
 for(let i=0;i<good.length;i++)for(let j=i+1;j<good.length;j++)for(let k=j+1;k<good.length;k++){
   const a=good[i],b=good[j],c=good[k],d=a^b^c;if(d<=c||!g.has(d))continue;
   const S=[a,b,c,d,a^b,a^c,b^c];const span=Math.max(...S.map(m=>spans[m])), m=Math.max(...S);
   const A=S.reduce((z,d)=>z+full[d],0), F=S.reduce((z,d)=>z+filt[d],0); spec.push({A,F,span,S}); if(A>bestA){bestA=A;ctA=0}if(A===bestA)ctA++;if(F>bestF){bestF=F;ctF=0}if(F===bestF)ctF++; count++;if(span<min){min=span;w=[]}if(span===min)w.push(S);
   if(m<nat){nat=m;nW=[]}if(m===nat)nW.push(S);
 }
 return {q,good:good.length,count,nat,min,bestA,bestF,ctA,ctF,best:spec.find(x=>x.A===bestA),narrow:spec.filter(x=>x.span===min).map(({A,F})=>[A,F])};
}
for(const q of [64,512,1024,2048,4096,8192]) console.log(check(q));
```
