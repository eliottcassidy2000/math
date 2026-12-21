# A balanced five-frame cannot fit inside a nine-probe K4 erasure bank

In the [193-mask sparse strong-border bank](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md), require the fixed panel to contain five probes whose response runs twice through every five-bit word. Then any fixed panel tolerating one marked erasure needs **at least ten probes**. In contrast, the [known ten-mask witnesses](https://github.com/eliottcassidy2000/math/blob/5d4464b264715666c11ee509b1063e5300a5cf90/research/hadamard-chan-pak-k4-ten-fixed-one-erasure.md) do not impose a balanced five-frame. This excludes the entire perfectly bisecting opening architecture at eight and nine, not all unrestricted eight- or nine-mask banks.

## Exact deficit test

[Littlewood's search](https://github.com/eliottcassidy2000/math/blob/4becf5bf430f2ba14d88a871d007afa57d92ee12/research/littlewood-chan-pak-k4-fixed-seven-adaptive-six.md) supplies the seven balanced five-frames up to complementary columns. The replay regenerates them, and checks that every frame has physical multiplicity one. Each frame has 32 core pairs with distance zero (twice-hit demand) and 320 pairs with distance one (once-hit demand). Ignore pairs already at distance two. At depth four, choose two supplement masks a,b. On zero-distance pairs, a pair missed by both must be hit by *both* remaining masks, and a pair hit by just one must be hit by at least one remaining mask. On distance-one pairs not yet hit, the last two masks must jointly cover. These conditions are sufficient as well as necessary. None of the seven frames admits any such quadruple. Smaller banks would extend to a quadruple, so they too are excluded.

The exact check uses the same legal probes and the same Hamilton bit; it is not a result about the channel computing integer path counts, the Tate rank-error model, or Hamilton-count coverage.

## Replay

Paste after Euler's source replay defining A and read.

```js

const full=(1n<<64n)-1n;
const wt=t=>{let c=0;for(;t;t&=t-1n)c++;return c};
const reps=new Map, phys=new Map;
for(const [q,b] of A){
 const key=b<(full^b)?b:(full^b);if(key===0n)continue;
 if(!phys.has(key))phys.set(key,[]);phys.get(key).push(q);
 if(wt(b)===32&&!reps.has(key))reps.set(key,q);
}
const frames=[];
function walk(f,c,bank){
 if(bank.length===5){frames.push(bank);return;}
 const half=32>>bank.length;
 for(let i=0;i<c.length;i++){const [b,q]=c[i]; const g=f.flatMap(s=>[s&b,s&~b]);walk(g,c.slice(i+1).filter(([t])=>g.every(s=>wt(s&t)===half/2)),[...bank,q]);}
}
walk([full],[...reps],[]);
const result=[];
for(const frame of frames){
 let Z=[],U=[];
 for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){const d=frame.filter(q=>read(q,i)!==read(q,j)).length;if(!d)Z.push([i,j]);if(d===1)U.push([i,j]);}
 const zAll=(1n<<BigInt(Z.length))-1n,uAll=(1n<<BigInt(U.length))-1n;
 const mk=(b,l)=>l.reduce((s,[i,j],h)=>s|(((b>>BigInt(i))^(b>>BigInt(j)))&1n)<<BigInt(h),0n);
 const probes=[...phys].flatMap(([b,q])=>q.filter(p=>!frame.includes(p)).map(p=>({p,z:mk(b,Z),u:mk(b,U)}))).filter(x=>x.z||x.u);
 let min3=null,min4=null, c3=0,c4=0;
 for(let i=0;i<probes.length;i++)for(let j=i+1;j<probes.length;j++){
  const a=probes[i],b=probes[j];const both=a.z&b.z, any=a.z|b.z, e=a.u|b.u;
  if(any===zAll){const miss=zAll^both, mu=uAll^e;
   for(let k=j+1;k<probes.length;k++){const cc=probes[k];if((miss&~cc.z)===0n&&(mu&~cc.u)===0n){c3++;min3??=[a.p,b.p,cc.p];}}
  }
  const zero=zAll^any, single=any^both, mu=uAll^e;
  const candidates=probes.slice(j+1).filter(v=>(v.z&zero)===zero);
  for(let k=0;k<candidates.length;k++){const cc=candidates[k], nz=zero|(single&~cc.z), nu=mu&~cc.u;
   for(let u=k+1;u<candidates.length;u++){const d=candidates[u];if((nz&~d.z)===0n&&(nu&~d.u)===0n){c4++;min4??=[a.p,b.p,cc.p,d.p];}}
  }
 }
 result.push({frame,z:Z.length,u:U.length,c3,c4,min3,min4,physical:frame.reduce((s,q)=>{const t=A.get(q);return s*phys.get(t<(full^t)?t:full^t).length},1)});
}
if(result.length!==7||result.some(x=>x.z!==32||x.u!==320||x.c3||x.c4||x.physical!==1))throw Error("frame census");
console.log(result);

```
