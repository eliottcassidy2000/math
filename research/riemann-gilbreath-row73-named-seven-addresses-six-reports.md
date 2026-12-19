# The seven named addresses for the row-73 reset need six reports

For the same eight supplied off-wall rows and capped measured panel as [Heraclitus's row-73 bound](https://github.com/eliottcassidy2000/math/blob/9e20032440601081e47b8d0e8b4f1cba0119ab27/research/heraclitus-gilbreath-row73-five-and-row72-seven-independent-splices.md), restrict extra reports to the seven addresses in its six-report witness. In order of increasing append they are (136,10), (153,19), (169,73), (491,79), (4265,78), (4448,78), (6858,73). All read the 2's digit; assign these inputs bit positions 0–6 in that order.

The exact forbidden discrepancy set on these seven bits is **110 masks**. Its complement in the 128 words is

    {0,3} ∪ {7+8j : 0≤j<16}.

The scan keeps only full 8,192-gap tapes, and the same 110 discrepancies survive even if the first 100 source half-gaps are fixed to their actual values, so they also satisfy the existing early startup tests.

The nonzero even vectors form the entire nonzero part of a six-dimensional forbidden subspace. Any successful XOR packet must therefore have at least six reports. A six-report packet uses the XOR of the first two addresses and the remaining five raw bits; its only nonzero kernel word is 3, which is allowed. All seven singleton discrepancies occur, so touching every named address is necessary. The unrestricted five-versus-six question remains open: this does not price reports from different physical addresses.

More generally, under arbitrary *uniform* Boolean reports that separate every translated forbidden pair, the exact length at distance d equals the shortest binary code of 64 words and distance d. The even subspace is a 64-clique, and the six clean reports give a 64-coloring. For linear reports the same argument gives the corresponding dimension-six linear code length. Both start **6, 7, 10, 11** at distances 1–4 (radius-one sphere packing on 64 words rules out nine at distance three; a shortened Hamming code attains ten). This is only a finite measured-panel result.

## Replay

Keep a 128-bit word of reachable discrepancy labels per exact right diagonal and a second such word marking the labels that have visited a nonbinary off-wall row-73 cell. The first word is needed because a still-good history becomes bad when it reaches a hot cell. The second word never loses its historical flag; both sets are unioned at exact state meetings. The last state computes the full-panel projection.

```js
function panel(){
 const p=[], s=new Uint8Array(90000);
 for(let k=2;p.length<8194;k++)if(!s[k]){p.push(k);for(let i=k*k;i<s.length;i+=k)s[i]=1;}
 return p.slice(2).map((q,i)=>(q-p[i+1])/2);
}
const A=panel();const depth=83;
const di=(v,u)=>{let d=[u];for(let i=0;i<Math.min(v.length,depth);i++)d.push(Math.abs(d[i]-v[i]));return d;};
const T=[[]];for(const u of A)T.push(di(T.at(-1),u));
const code=d=>String.fromCharCode(...d);



const addr=[[136,10,1],[153,19,1],[169,73,1],[491,79,1],[4265,78,1],[4448,78,1],[6858,73,1]];
function collect(fix){
 const at=new Map(addr.map(([n,j,b],i)=>[n,[j,b,1n<<BigInt(i)]]));let S=[{d:[],m:1n,h:0n}],peak=1;
 for(let n=1;n<=8192;n++){
  const a=T[n],Q=new Map(),c=at.get(n);
  for(const {d,m,h} of S)for(let u=n<=fix?A[n-1]:(a[0]%8||8);u<=(n<=fix?A[n-1]:36);u+=8){
   const f=di(d,u);let ok=true;for(let j=1;j<f.length&&j<=8;j++)if(j!==n-1&&((f[j]^a[j])&7)){ok=false;break;}if(!ok)continue;
   const sh=c&&((f[c[0]]^a[c[0]])>>c[1]&1)?c[2]:0n;
   const p=sh?m<<sh:m,bad=n>74&&f[73]>1?p:sh?h<<sh:h;
   const k=code(f),q=Q.get(k);if(q){q.m|=p;q.h|=bad;}else Q.set(k,{d:f,m:p,h:bad});
  }
  S=[...Q.values()];peak=Math.max(peak,S.length);
 }
 const H=S.reduce((v,x)=>v|x.h,0n);return {bad:Array.from({length:128},(_,i)=>i).filter(i=>(H>>BigInt(i))&1n),peak};
}
const m=Array.from({length:128},(_,x)=>x).filter(x=>x!==0&&x!==3&&(x&7)!==7);
for(const fix of [0,100]){
 const r=collect(fix);
 if(r.bad.join()!==m.join())throw Error("projection mismatch at "+fix);
}
if(m.some(x=>!(x>>2)&&!((x^(x>>1))&1)))throw Error("report kernel");
if(m.length!==110||Array.from({length:63},(_,i)=>2*(i+1)).some(x=>!m.includes(x)))throw Error("missing flat");
```
