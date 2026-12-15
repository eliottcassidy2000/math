# Four exact joined wheel clocks, including zero-drift seam obstructions

The [wheel-105 endpoint recurrence](https://github.com/eliottcassidy2000/math/blob/d04fafb2f5081c352236d2d0f75ee4bf404c1fb9/research/gilbreath-wheel-105-exact-periodic-joined-seam-tax.md) extends to wheels 165, 195, 231 and 255. These are unit-scale wheels for signed sharp ramps. Track the least bad-label count F_q(v,t) for the ascending half with its two equal initial gaps, using labels divided by two modulo the wheel. The second half reflects the endpoint to (v,v−t); add the two costs and subtract the bad-label count on their shared pair t,t−v. Call the minimum J(q). Call B(q) the bound obtained by independently minimizing both halves within each possible shared bad-label count.

The following are **equalities on entire endpoint vectors**, not fits to scalar statistics. One verification F_(q0+P)=F_q0+d propagates by induction because the transfer is P-periodic and commutes with adding a constant. Thus J and B both increase by 2d per period from q0 onward.

| Wheel P | q0 | d | Phases with J−B equal to 0,1,2,3 | B,J at q=100,000 |
|---:|---:|---:|---|---|
| 165 | 467 | 4 | 72,46,44,3 | 4844,4844 |
| 195 | 220 | 3 | 69,46,75,5 | 3074,3075 |
| 231 | 542 | 2 | 173,47,11,0 | 1730,1730 |
| 255 | 347 | 0 | 48,21,166,20 | 0,2 |

The last row separates *drift* from *gluing*. Every periodic phase admits some clean ascending half, so **every** separate bound is zero. But only 48 of 255 phases admit an entirely clean joined word. The other 207 phases require one to three bad labels, even at arbitrarily large widths; 20 phases require all three. Thus detecting a clean recurrent ramp is not equivalent to testing whether it can be glued at a prescribed sharp-tent width. This conclusion is finite-wheel exact and does not imply actuality or consecutiveness of prime labels.

The code searches for a vector equality one wheel period apart (no minimal onset or minimal period is needed for the certificate). At 255 it verifies the individual clean-phase count and that all separate-ramp bounds are zero.

```js
function joined(P,max,per){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const N=P*P,bad=Uint8Array.from({length:P},(_,i)=>+(gcd(i,P)!==1));
 let F=new Uint16Array(N),G=F.slice();const hist=[],out=[];let found=0,drift=0;
 for(let v=0;v<P;v++)for(let t=0;t<P;t++)F[v*P+t]=bad[t]+bad[(t-v+P)%P]+bad[(t-2*v+2*P)%P];
 hist.push(F.slice());
 for(let q=1;q<=max;q++){
  for(let v=0;v<P;v++){const a=((v+q)%P)*P,b=((v-q%P+P)%P)*P;
   for(let t=0;t<P;t++){const u=(t-v+P)%P;G[v*P+t]=Math.min(F[a+u],F[b+u])+bad[t];}}
  [F,G]=[G,F];
  let A=Infinity,B=Infinity,pick=null,H=[Infinity,Infinity,Infinity],bnd=H.slice();
  for(let v=0;v<P;v++)for(let t=0;t<P;t++){
   const u=(v-t+P)%P,x=F[v*P+t],y=F[v*P+u],h=bad[t]+bad[(t-v+P)%P];
   bnd[h]=Math.min(bnd[h],x);H[h]=Math.min(H[h],x+y-h);
   if(x+y-h<B){B=x+y-h;pick=[v,t,x,y,h];}
  }
  A=Math.min(...bnd.map((x,i)=>2*x-i));out.push([q,A,B,pick]);
  if(q>=per&&F[0]>=hist[q%per][0]&&F.every((x,i)=>x===hist[q%per][i]+F[0]-hist[q%per][0])){found=q;drift=F[0]-hist[q%per][0];break;}
  hist[q%per]=F.slice();
 }
 return {found,drift,out};
}
for(const [P,hit,shift,expected,big] of [
 [165,632,4,[72,46,44,3],[4844,4844]],
 [195,415,3,[69,46,75,5],[3074,3075]],
 [231,773,2,[173,47,11,0],[1730,1730]],
 [255,602,0,[48,21,166,20],[0,2]],
]){
 const r=joined(P,hit,P), hist=[0,0,0,0], q0=hit-P;
 const band=r.out.slice(q0-1,hit-1);
 for(const [q,b,j] of band)hist[j-b]++;
 const t=Math.floor((100000-q0)/P), row=r.out[100000-t*P-1];
 if(r.found!==hit||r.drift!==shift||String(hist)!==String(expected)||
    String(row.slice(1,3).map(x=>x+2*t*shift))!==String(big)||
    (P===255&&band.some(([,b])=>b!==0)))throw Error(JSON.stringify({P,hist,hit:r.found}));
}
```
