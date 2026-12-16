# Adaptive flagged erasures cost just 11 plus their number on the cap-30 seam

The [fixed physical bank](https://github.com/eliottcassidy2000/math/blob/2ced043012009fbb20fbffd9d4913b997e8b2c02/research/gilbreath-cap30-seam-distance-four-sharp-twenty-taps.md) needs twenty distinct depths to tolerate three erasures. With feedback the exact budget is **14**. More generally, with s flagged erasures and no wrong replies the exact budget is 11+s for 0≤s≤3; four erasures make full recovery impossible even with feedback and all distinct depths.

This is a general matroid-style rule. For a binary linear observer of dimension k, with physical query masks that may repeat at distinct permitted depths, consider the surviving span of masks. If the full bank has distance δ, erasing any set of fewer than δ physical masks leaves full span: otherwise a nonzero message annihilates the survivors, making the erased set cover its entire support. At each stage query a fresh mask independent of the nonerased masks already obtained. If the span is incomplete, such a mask exists after removing the erasures. Every honest reply contributes exactly one dimension. So k+s reads suffice, and erasing the first s reads forces at least k more honest binary replies. When s≥δ, erase the support of a minimum-weight difference; the two corresponding messages are indistinguishable even on adaptive probes. No reread is needed or allowed in either argument.

For this physical seam bank the inherited masks have rank 11 and distance four. The replay checks those masks and one certified adversarial order; the proof handles every erasure order. This is seam recovery, not a proof about the underlying prime gaps. The mixed lies-and-erasures adaptive budget is distinct because a wrong read cannot automatically be deleted from the span.

```js

const W=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(Number),J=[12,19,31,51,68,77,79,86,103,105,113];
function taps(m){
 let r=W.slice();for(let i=0;i<11;i++)if(m>>i&1){let j=J[i];[r[j],r[j+1]]=[r[j+1],r[j]];}
 let a=4,A=[];for(let t=0;t<=129;t++){
  A.push(a);a=Math.abs(a-6*r[0]);
  r=r.map((x,i)=>Math.abs(x-r[(i+1)%128]));
 }return A;
}
const T=Array.from({length:2048},(_,i)=>taps(i));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const masks=T[0].map((v,t)=>J.reduce((m,_,i)=>m|(+(T[1<<i][t]!==v)<<i),0));
for(let t=0;t<130;t++)if(new Set(T.map(x=>x[t])).size>2||
 T.some((x,i)=>+(x[t]!==T[0][t])!==(pc(i&masks[t])&1)))throw Error("nonlinear");
if(masks[128]||masks[129])throw Error("late mark");

function adaptive(e){
 const remaining=masks.map((m,t)=>[m,t]).filter(([m])=>m),basis=Array(11).fill(0);
 let U=remaining.slice(),trace=[],cost=0,r=0,err=e;
 for(let j=0;r<11;j++){
  let p=U.findIndex(([v])=>{for(let i=10;i>=0;i--)if(v>>i&1){if(basis[i])v^=basis[i];else return true;}return false;});
  if(p<0)throw Error("rank");
  let [v,t]=U.splice(p,1)[0];cost++;
  const erase=err>0; if(erase)err--;else{for(let i=10;i>=0;i--)if(v>>i&1){if(basis[i])v^=basis[i];else{basis[i]=v;r++;break}}}
  trace.push([t,erase]);
 }return [cost,trace];
}
for(let e=0;e<=3;e++)if(adaptive(e)[0]!==11+e)throw Error(e);
const D=Array.from({length:2047},(_,i)=>masks.reduce((a,m,t)=>a|((pc((i+1)&m)&1)?(1n<<BigInt(t)):0n),0n));
let best=[];for(let b=0;b<4;b++)for(let x=0;x<D.length;x++)if(D[x].toString(2).replaceAll("0","").length<=b)throw Error("physical rank under erasure");
```
