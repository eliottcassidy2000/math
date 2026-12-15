# Wheel 105: exact joined sharp-tent cost, including the seam

The [bare-ramp density](https://github.com/eliottcassidy2000/math/blob/b177654e4bd625839b1a3891bbe56eefe244c6fc/research/gilbreath-wheel-105-exact-defect-density.md) on wheel 105 is 4/105. The [joined-ramp seam](https://github.com/eliottcassidy2000/math/blob/42a6f3fbc5b094c1cb1103ca8166f4f2b0823dad/research/gilbreath-joined-ramp-seam-tax-wheel-1155.md) can require more than separately minimizing both halves, even when both are conditioned on the number of bad shared labels. Here the exact joined cost, not just its slope, has a finite certificate.

Use wheel 105 with scale a unit, fold phase q, half-gap v, and labels divided by two modulo 105 so the label move is +v (this preserves nonunits). Let F_q(v,t) be the least bad-label count ending at that state, beginning with the two equal initial gaps. Write b(t)=1 when t is a nonunit. The scalar transfer is
```
F₀(v,t) = b(t)+b(t−v)+b(t−2v),
F_q(v,t) = b(t)+min(F_(q−1)(v−q,t−v), F_(q−1)(v+q,t−v)).
```
Reflection joins (v,t) to (v,v−t). The physical cost is the sum of the two minima minus the number of bad labels among t and t−v. Minimizing this over all common addresses gives J(q); the separate bound B(q) instead minimizes independently within each shared bad-label count class.

**Verified vector identity:** F_346=F_241+4 at every one of the 11,025 endpoint states. Since q→q+105 preserves the transfer phase, and the transfer commutes with adding a constant, induction proves F_(q+105)=F_q+4 for all q≥241. Consequently B and J each increase by **eight** when q increases by 105, with no accumulated extra seam charge. This statement has free initial gaps and labels with the doubled initial gap condition; it does not assert period 105 for named-to-named transfer or for critical closed walks. The [critical graph](https://github.com/eliottcassidy2000/math/blob/f23593f60b0564db9bcf566b0e2a0c846c7f27b5/research/gilbreath-wheel-105-dual-potential-and-critical-core.md) has cyclicity 210, compatible with a 105-shift of these free-start costs.

Across the 105 phases, J−B takes the values 0,1,2,3 at respectively **33,24,47,1** phases. The unique three-label tax is at q≡27 mod 105. At q=100,000, the separate bound is 7,618 and the exact joined minimum is **7,619**. At q=100,003 it is 7,618 versus **7,620**. These counts concern wheel nonunits only; no prime occurrence or general prime-gap estimate is asserted.

```js
function joined105(P,max,per){
 const N=P*P,bad=Uint8Array.from({length:P},(_,i)=>+(i%3===0||i%5===0||i%7===0));
 let F=new Uint16Array(N),G=F.slice();const hist=[],out=[];let found=0;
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
  if(q>=per&&F.every((x,i)=>x===hist[q%per][i]+4*per/P)){found=q;break;}
  hist[q%per]=F.slice();
 }
 return {found,out};
}
const z=joined105(105,346,105), A=z.out.slice(240,345), hist=[0,0,0,0];
for(const [q,x,y] of A){hist[y-x]++; if(y-x===3&&q%105!==27)throw Error("phase");}
if(z.found!==346||String(hist)!=="33,24,47,1")throw Error(JSON.stringify(z));
function extrapolate(q){
 const t=Math.floor((q-241)/105),row=z.out[q-105*t-1];
 return row.slice(1,3).map(x=>x+8*t);
}
if(String(extrapolate(100000))!=="7618,7619"||
 String(extrapolate(100003))!=="7618,7620")throw Error("large width");
```
