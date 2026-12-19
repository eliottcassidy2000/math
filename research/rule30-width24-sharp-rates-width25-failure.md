# Two exact width-24 maximizing lifts, both rejected at width 25

In the Rule 30 strip with imposed alternating center and free right exterior, [Hadamard's combined certificate](https://github.com/eliottcassidy2000/math/blob/9e91ef717d0b6f64a3fcbc8a71daf7f119e101bc/research/hadamard-rule30-width23-product-with-all-width24-forbidden-rotations.md#follow-up-merge-the-independently-found-cuts) gives upper bounds 5/26 for the share of complete gaps of size three and 20/83 for their share of elapsed time. Both bounds are **sharp in the actual width-24 strip**. They were formerly known to be sharp only in the width-23 product model. The two periodic witnesses need no varying temporal period: each has 83 samples and exactly 166 elementary ticks per return.

| Target | Gap return word | Start at width 24 | Stable phase-zero states | Width-25 failure from stable projected starts |
| --- | --- | ---: | ---: | --- |
| Gap share | `13411134141341134111341411` | 1864537 | 742 | sample 60 of the first period |
| Elapsed share | `41134111341411134111341413` | 10454599 | 1059 | sample 21 of the second period |

The first word has 5 marked gaps among 26. The elapsed-share word has 5 marked gaps, each using four samples, in 83 samples. Explicit exterior bits (left to right in time, beginning at the center-zero tick) are
```
0000000010011001100100000000010001010000011000000110001000000001001010010000110000011000000000000000010100000000000000000000000010000010100000011001000010000000000001
0000011000000000000000010100000000000000000000000010000010100000011001000010000000000001000000001001100110010000000001000101000001100000011000100000000100101001000011
```

## Why the sparse width-25 rejection is exact

For a fixed periodic gap word, its one-period set-image map on right-strip states first filters by the required sample, then propagates the two possible free exterior bits at each of the two ticks. Iterating from the whole finite state space produces nested sets at the marked phase. If successive cardinalities agree, the sets agree. At width 24 stabilization takes two periods for each word, yielding the counts above. A choice of predecessors from each nonempty limiting set gives the periodic witnesses, and the displayed exterior tapes can be checked directly.

Projecting any width-25 history to width 24 preserves every required sample; the discarded last site just becomes an allowed exterior bit. An infinite width-25 history would therefore eventually project into the stable width-24 phase-zero set. Test width 25 from both one-bit extensions of every such state. For the elapsed word 1293 states survive the first complete period, but none survive sample 21 in the next period; for the gap word none survive sample 60 of the first period. This rules out both displayed words in any rotation, since an infinite perfectly periodic mark trace visits the tested phase. It does **not** settle whether other maximizing cycles or aperiodic traces attain the same rates at width 25, and it makes no claim about the actual singleton or eventual center alternation.

## Replay

```js
function lift(w,word){
 const N=1<<w,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M,steps=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);
 let S=Uint32Array.from({length:N},(_,i)=>i),seen=new Uint16Array(N),buf=new Uint32Array(N),stamp=0,rounds=0;
 function next(S,b,rec){let n=0;stamp++;for(const s of S){if((s&1)!==b)continue;for(let a=0;a<2;a++)for(let e=0;e<2;e++){let q=F(F(s,0,a),1,e);if(seen[q]!==stamp){seen[q]=stamp;buf[n++]=q;if(rec)rec.set(q,4*s+2*a+e);}}}return buf.slice(0,n);}
 for(;;){let before=S.length;for(let b of steps)S=next(S,b);rounds++;if(!S.length)return null;if(S.length===before)break;}
 const R=S,maps=[];for(let b of steps){let m=new Map();S=next(S,b,m);maps.push(m);}
 function pre(q){let edges=[];for(let j=maps.length-1;j>=0;j--){let x=maps[j].get(q);if(x===undefined)throw Error("missing");edges.push(x&3);q=x>>>2;}return [q,edges.reverse().flatMap(z=>[z>>1,z&1]).join("")];}
 const hit=new Map(),trace=[];let q=R[0];while(!hit.has(q)){hit.set(q,trace.length);let [v,e]=pre(q);trace.push([v,e]);q=v;}let cycle=trace.slice(hit.get(q)).reverse();let s=cycle[0][0],stepsFull=steps.flatMap(b=>[0,1]);let kept=[];for(let [v,e] of cycle){if(s!==v)throw Error("glue");for(let i=0;i<e.length;i++){if(i%2===0&&(s&1)!==steps[i/2])throw Error("mark");s=F(s,stepsFull[i],+e[i]);}}if(s!==cycle[0][0])throw Error("return");return {w,word,phaseCount:steps.length,rounds,R:R.length,cycle,states:[...R]};
}

function liftSparse(word,w,old){
const M=2**w-1,H=2**(w-1),F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e*H))))&M,bits=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);let S=old.flatMap(s=>[s,s+H]);
const step=(S,b,logs)=>{const hit=new Map();for(let s of S){if((s&1)!==b)continue;for(let a=0;a<2;a++)for(let e=0;e<2;e++){const q=F(F(s,0,a),1,e);if(!hit.has(q))hit.set(q,[s,2*a+e]);}}if(logs)logs.push(hit);return [...hit.keys()];};
let n=0,history=[];for(;;){let len=S.length;n++;for(let j=0;j<bits.length;j++){S=step(S,bits[j]);if(!S.length)return {w,n,phase:j+1,history};}history.push(S.length);if(S.length===len)break;}
const R=S, logs=[];for(const b of bits)S=step(S,b,logs);
function pre(q){let ext=[];for(let j=logs.length-1;j>=0;j--){let [v,x]=logs[j].get(q);ext.push((x>>1)+""+(x&1));q=v;}return [q,ext.reverse().join("")];}
const seen=new Map(),path=[];let q=R[0];while(!seen.has(q)){seen.set(q,path.length);let z=pre(q);path.push(z);q=z[0];}const cycle=path.slice(seen.get(q)).reverse();let y=cycle[0][0];for(const [s,e] of cycle){if(y!==s)throw Error("glue");for(let i=0;i<e.length;i+=2){if((y&1)!==bits[i>>1])throw Error("mark");y=F(F(y,0,+e[i]),1,+e[i+1]);}}if(y!==cycle[0][0])throw Error("return");return {w,n,R:R.length,states:R,cycle,history};
}

const cases=[
  ["13411134141341134111341411",742,1864537,1,60],
  ["41134111341411134111341413",1059,10454599,2,21]
];
for(const [word,card,start,n,phase] of cases){
 const a=lift(24,word);
 if(a.R!==card||a.rounds!==2||a.cycle.length!==1||
    a.cycle[0][0]!==start||a.phaseCount!==83)throw Error("width24");
 const b=liftSparse(word,25,a.states);
 if(b.states||b.n!==n||b.phase!==phase||
    (n===2&&b.history[0]!==1293))throw Error("width25");
 console.log(word,a.R,a.cycle,b);
}
```
