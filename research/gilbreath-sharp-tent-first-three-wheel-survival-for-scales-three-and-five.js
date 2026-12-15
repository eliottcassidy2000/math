'use strict';

const mod=(x,M)=>(x%M+M)%M,gcd=(a,b)=>b?gcd(b,a%b):a;
function run(M){
 const good=t=>gcd(t,M)===1,P=Array.from({length:M*M},(_,k)=>k).filter(k=>good(k%M)),U=Array.from({length:M},(_,u)=>u).filter(good),out=[];
 // Scale is normalized to 1, entrance is varied.
 for(const u of U){
  const ms=Array.from({length:M},(_,m)=>m).filter(m=>good(mod(u+2*m,M))&&good(mod(u+4*m,M)));
  let F=ms.map(m=>new Set([mod(u+4*m,M)])),B=ms.map(m=>new Set(P.filter(k=>good(mod(k%M+2*(m+(k/M|0)),M)))));
  let seen=new Map(),alive=[],sizes=[],q=0;
  for(;q<=1000;q++){
   const sig=[q%M,...F,...B].map(x=>typeof x==="number"?x:[...x].sort((a,b)=>a-b).join(",")).join("|");
   if(seen.has(sig)){out.push({u,start:seen.get(sig),period:q-seen.get(sig),alive,sizes});break}seen.set(sig,q);
   const h=(q+1)%M;
   alive.push(F.some((a,i)=>[...a].some(k=>B[i].has(k))));sizes.push(F.reduce((s,a)=>s+a.size,0));
   F=F.map((A,i)=>{const res=new Set(),m=ms[i];for(const k of A)for(const d of [-h,h]){const z=mod((k/M|0)+d,M),t=mod(k%M+2*(m+z),M);if(good(t))res.add(M*z+t)}return res});
   B=B.map((A,i)=>{const res=new Set(),m=ms[i];for(const k of A){const z=k/M|0,t=mod(k%M-2*(m+z),M);if(good(t))for(const d of [-h,h])res.add(M*mod(z+d,M)+t)}return res});
  }
  if(q>1000)throw Error("too long "+M+" "+u);
 }
 return out;
}
const a=run(21),b=run(35),bad=L=>L.flatMap(x=>x.alive.flatMap((v,q)=>v?[]:[[x.u,q]]));if(JSON.stringify(bad(a))!=="[[10,22],[11,22]]"||bad(b).length||Math.max(...a.map(x=>x.start))!==54||Math.max(...b.map(x=>x.start))!==35||a.some(x=>x.period!==42)||b.some(x=>x.period!==35))throw Error("wheel atlas");console.log({active21:{bad:bad(a),lastPreperiod:54,period:42},active35:{bad:bad(b),lastPreperiod:35,period:35}});
