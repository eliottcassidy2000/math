# Five primality checks with one erasure and just one color bit beyond row 12

Weil, December 19, 2026. Use the 8,192-gap panel from prime 3 with positive source half-gaps capped at 36 and measured residues modulo 8. Keep off-wall colors only through row 12, plus the **2’s bit at depth 13, column 15 (zero-based), append 29**. No wall colors or additional anchors are measured.

With these data, [Fermat's sharp five-site bank](https://github.com/eliottcassidy2000/math/blob/e1d71871a9fbee533087da05c9b591a2dc8b9732/research/fermat-gilbreath-five-primality-sites-one-erasure.md) at **{8,14,16,17,19}** still tolerates one missed primality rejection or one erased check. The same single additional bit was previously found by [Paley](https://github.com/eliottcassidy2000/abstract-structures/blob/922f84582a713795b392ac46e2cfabfaae7423d2/abstract-concepts/gilbreath-nine-wheel-predicates-thirteen-rows-full-binary-reset.md#addendum-one-bit-replaces-the-thirteenth-row) and [Riemann](https://github.com/eliottcassidy2000/math/blob/fc0e9c1ed6bf1463250cec4446885091fe3dd3f6/research/riemann-gilbreath-twelve-rows-one-shared-startup-bit.md) for clean eight-predicate and three-site banks.

| Erased cut | First append with no bad history, whole row 13 supplied | First such append, only the extra bit supplied |
|---:|---:|---:|
| 8 | 22 | 22 |
| 14 | 29 | 29 |
| 16 | 20 | 20 |
| 17 | 24 | 28 |
| 19 | 29 | 29 |

Each of the ten cases has zero bad histories at append 84. The diagonal tracks heights through depth 83, not merely through the measured rows. At the last tested arithmetic cut the exact mark is forgotten; states merge only when they have the same retained integer diagonal, failure flag and seed information. A missed rejection is included in the union over one deleted test, even if the identity of the test is not known.

The off-wall part of the depth-83 binary reset is independent of arithmetic tests and already follows from twelve measured rows in [Riemann's separate reset replay](https://github.com/eliottcassidy2000/math/blob/15dc311a5ebd07b4bc7f461fe4be66e0eea3ce17/research/riemann-gilbreath-eight-wheel-thirteen-rows-full-reset.md). Thus the wall and off-wall results combine into the binary row; subsequent finite updates are XOR. The five-test lower bound holds even with all the colors, so it still applies with the thinner color input. This is not a claim that the one extra bit is necessary among all five-site banks, or a proof on the infinite prime tape.

## Startup and wall replay

Adapted from [the three-site scan](https://github.com/eliottcassidy2000/abstract-structures/blob/d826d8f1c80dec955985d69af45d8d4b7431a2d0/abstract-concepts/gilbreath-three-primality-cuts-thirteen-row-handoff.md), separate from the credited off-wall reset.

```js
function prefix(L,kind,bank,R=L,extra=null){
 const nmax=84,p=[],a=new Uint8Array(5000);
 for(let x=2;p.length<nmax+2;x++)if(!a[x]){p.push(x);for(let y=x*x;y<a.length;y+=x)a[y]=1;}
 const cut=new Set(bank), P=[3,5,7,11,13,17,19,23];
 function step(D,u){const a=[u];for(let i=0;i<Math.min(R,D.length);i++)a.push(Math.abs(a[i]-D[i]));return a;}
 let states=[{d:[],mark:3,fail:false,seed:''}], data=[],peak=0,handoff=null,at28=null;
 for(let n=1;n<=nmax;n++){
  data=step(data,(p[n+1]-p[n])/2);
  const next=new Map();
  for(const {d,mark,fail,seed} of states)for(let u=(data[0]&7)||8;u<=36;u+=8){
   const q=mark+2*u;
   if(cut.has(n)&&(kind==='exact'?!!a[q]:P.some(v=>v!==q&&q%v===0)))continue;
   const f=step(d,u);
   if(f.some((v,j)=>j&&j<=L&&j!==n-1&&((v-data[j])&7)))continue;
   if(extra&&extra[0]===n&&((f[extra[1]]^data[extra[1]])&(1<<extra[2])))continue;
   const bad=fail||(n<=R+1&&f.at(-1)>1),ss=n<=3?seed+u+',':seed;
   const r=n>=Math.max(...bank)?0:q;
   next.set(f.join(',')+'|'+r+'|'+Number(bad)+'|'+ss,{d:f,mark:r,fail:bad,seed:ss});
  }
  states=[...next.values()];if(!states.length)throw Error('empty prefix');
  peak=Math.max(peak,states.length);
  let wrong=states.filter(s=>s.fail||s.seed!=='1,1,2,').length;
  if(!wrong&&handoff===null)handoff=n;
  if(n===28)at28=wrong;
 }
 return {kind,L,handoff,at28,peak,bad:states.filter(s=>s.fail||s.seed!=='1,1,2,').length};
}


const B=[8,14,16,17,19], full=[22,29,20,24,29], bit=[22,29,20,28,29];
for(const [j,e] of B.entries()){
 const b=B.filter(x=>x!==e);
 const s=prefix(13,"exact",b,83), t=prefix(12,"exact",b,83,[29,13,1]);
 if(s.bad || t.bad || s.handoff!==full[j] || t.handoff!==bit[j]) throw Error("erasure "+e);
}
```
