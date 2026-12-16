# What it costs to reuse the phase-6016 minus endpoint

The endpoint from the [four-window shared-conic classification](https://github.com/eliottcassidy2000/math/blob/42aa8dfc3e10280e29d7825c1da8d570ac759977/research/collatz-shared-conic-four-window-offset-classification.md) is physically usable at T=1 in a 14-product, price-three-only bank with a repeated phase. With a repeat specifically at 6016, the exact *virtual* cap is **13104**, not 7708. A repeat at 6192 fails even up to 13104. This concerns literal reads and the finite phase masks, not descent or an infinite shared Pell orbit.

The candidate uses full price-three masks and each within-scale pair has three hits, by the same incidence budget as the [unconstrained virtual cap census](https://github.com/eliottcassidy2000/math/blob/af1c06bb48d1bce954879f8689e7307fee7460aa/research/collatz-quarter-phase-price-three-virtual-cap-and-two-repeat-obstruction.md). Pinning two copies means subtracting two units at each endpoint before running that multiset enumeration. Its 190 checks still include cross-scale pairs. At phase cap 13103 there is no solution with 6016 doubled; at 13104 the displayed bank works. In the minus board it uses the endpoint product 7909846·15249244, offset −376 from 1504N, and a different physical product in the same window. All 14 products are distinct on each rail; the minimum distance equals three. The other repeated phase is 9676, not 7708. The displayed physical radii are upper bounds only and are larger than the earlier crop.

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r},g=(a,b)=>b?g(b,a%b):a;
function window(y,r,j){
 const d=a.map(x=>(x*j-4*r+6144)%6144);
 const I=a.flatMap((x,i)=>y%x?[]:[i]);
 return [Math.max(...I.map(i=>Math.ceil(-y/a[i]*d[i]/4))),
   Math.min(...I.map(i=>Math.ceil(y/a[i]*(48-d[i])/4)-1))];
}
function scan(cap,forced){
 let X=[];
 for(let y=1;y<=cap;y++){
  const J=a.flatMap((v,i)=>y%v?[]:[i]);
  if(J.reduce((s,i)=>s+w[i],0)!==3)continue;
  if(y%4)throw Error("bad price-three phase");
  const word=a.reduce((s,v,i)=>{const b=Math.floor(y/v)&1;
    return s|(b<<i)|((b^Number(y%v===0))<<(i+10));},0);
  X.push({y,J,word});
 }
 const by=a.map((_,i)=>X.flatMap((r,j)=>r.J.includes(i)?[j]:[])),use=[],N=a.map(()=>3);
 let good=0,minRepeat=15,best=null;
 function go(block){
  if(best)return; if(N.every(x=>!x)){
   if(use.length!==14)throw Error("weight");
   const M=Array.from({length:20},(_,i)=>use.reduce((s,j,h)=>s|((X[j].word>>i&1)<<h),0));
   if(!M.every((x,i)=>M.slice(0,i).every(y=>pop(x^y)>=3)))return;
   good++; best??=use.map(j=>X[j].y).sort((a,b)=>a-b);
   minRepeat=Math.min(minRepeat,14-new Set(use).size);
   if(cap<8064){
    const R=[...new Set(use.filter((j,i)=>use.indexOf(j)<i))].map(j=>X[j].y);
    if(!R.some((y,i)=>R.slice(i+1).some(z=>{
     const h=g(y/4,z/4);
     return [[297,4915],[1227,1229]].every(([r,j])=>
       [y,z].some(u=>Math.max(...window(u,r,j).map(Math.abs))<u/(4*h)));
    })))throw Error("no incompatible repeated pair");
   }
   return;
  }
  let v=-1,J,b=Infinity;
  for(let i=0;i<10;i++)if(N[i]){
   const Q=by[i].filter(j=>!(block>>BigInt(j)&1n)&&X[j].J.every(k=>N[k]>0));
   const merit=Q.length**N[i];if(!merit)return;
   if(merit<b){b=merit;v=i;J=Q;}
  }
  const B=by[v].reduce((s,j)=>s|1n<<BigInt(j),block);
  function take(i,k){
   if(!k){go(B);return;}
   for(;i<J.length;i++){
    const j=J[i],I=X[j].J;if(!I.every(v=>N[v]>0))continue;
    I.forEach(v=>N[v]--);use.push(j);take(i,k-1);use.pop();I.forEach(v=>N[v]++);
   }
  }
  take(0,N[v]);
 }
 const t=X.findIndex(x=>x.y===forced); if(t<0)return null;use.push(t,t);X[t].J.forEach(i=>N[i]-=2);go(0n);return best;
}

const winner=[3612,4888,5704,6016,6016,6192,7224,7316,7488,7544,9676,9676,11408,13104];
if(scan(13103,6016)!==null||scan(13104,6192)!==null||scan(13104,6016).join()!==winner.join())throw Error('pinned phase');
const boards=[[[3612,8469827,8552722,209],[4888,9862770,9939475,260],[5704,10683377,10707846,272],[6016,10976500,10991959,-180],[6016,10942720,11025891,-160],[6192,11134367,11153125,215],[7224,12033551,12039684,114],[7316,12072426,12153750,445],[7488,12233767,12275432,104],[7544,12289451,12311199,379],[9676,13903731,13957115,-40],[9676,13867295,13993787,60],[11408,15124583,15127155,25],[13104,16209700,16212876,780]],[[3612,8508925,8511019,100],[4888,9879206,9920137,72],[5704,10643124,10745309,-134],[6016,7909846,15249244,-376],[6016,10977941,10987413,-167],[6192,11135891,11148450,-150],[7224,12006230,12063674,70],[7316,12105450,12117172,-25],[7488,12244478,12261231,18],[7544,12269521,12327715,-435],[9676,13881207,13975815,-470],[9676,13864191,13992968,-287],[11408,15097044,15150470,-220],[13104,16199375,16218629,175]]];
for(const [s,r,k] of [[0,297,2791],[1,1227,-895]]){
 const N=6145*(2124*6145+k);
 const m=a.map(c=>(c*N-(c*(2124+k)-4*r+6144)%6144)/4);
 m.push(...m.map(x=>x+12));
 const L=boards[s],P=L.map(([y,x,z,d])=>{
  if(x*z!==y*N/4+d||!Number.isSafeInteger(x*z))throw Error('physical offset');
  const I=window(y,r,2124+k);if(d<I[0]||d>I[1])throw Error('strip');
  return x*z;
 });
 if(L.map(x=>x[0]).join()!==winner.join()||new Set(P).size!==14)throw Error('wrong stock');
 let D=14;
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)D=Math.min(D,P.reduce((z,p)=>z+((Math.floor(p/m[i])^Math.floor(p/m[j]))&1),0));
 if(D!==3)throw Error('distance');
}
if(boards[1][3].join()!==[6016,7909846,15249244,-376].join())throw Error('endpoint absent');
```
