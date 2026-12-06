"use strict";
const assert=x=>{if(!x)throw Error("check failed")};
const mod=(x,p)=>(x%p+p)%p;
function conic(p){
 const sq=new Set(Array.from({length:p},(_,a)=>mod(a*a,p)));
 const C=[],L=[];
 for(let u=0;u<p;u++)for(let v=0;v<p;v++){
  const x=mod(u+v,p),y=mod(u-v,p);
  const onC=mod(x*x+3*y*y+2,p)===0,onL=x===0;
  if(onC)C.push([u,v]);if(onL)L.push([u,v]);
  assert((onC||onL)===(mod(2*u**3+u+2*v**3+v,p)===0));
 }
 const intersection=C.filter(([u,v])=>(u+v)%p===0).length;
 const sw=C.filter(([u,v])=>u===v).length, negsw=C.filter(([u,v])=>(u+v)%p===0).length;
 return {p,split:sq.has(mod(-3,p)),conic:C.length,intersection,sw,negsw,pairTotal:C.length+L.length-intersection};
}
const pResults=[5,7,11,13,17,19,23,29,31,47].map(conic);
for(const r of pResults)assert(r.conic===r.p+(r.split?-1:1));
assert(pResults.find(z=>z.p===13).pairTotal===25&&pResults.find(z=>z.p===23).pairTotal===47);
function sf(n){for(let p=2;p*p<=n;p++)while(n%(p*p)===0)n/=p*p;return n;}
const E=[17,35,55,61,73,79,80,200,206,213,225,309];
const roots=(e,d,p)=>Array.from({length:p},(_,a)=>a).filter(a=>mod(2*d*a*(a-d)+(2*d**3+d)/3+e,p)===0);
const errors=E.map(e=>({e,D:2*e+1,sf:sf(2*e+1),p13:roots(e,1,13),p23:roots(e,1,23)}));
assert(errors.filter(x=>[1,3].includes(x.sf)).map(x=>x.e).join(",")==="73");
assert(roots(80,1,23).join(",")==="12"&&roots(80,1,23**2).length===0);
const O=n=>(2*n**3+n)/3;
for(let a=3;a<100;a++)for(let d=1;d<=3;d++){
 const D=2*d*73+(d**4+2*d*d)/3;
 assert(2*d*(O(a)-O(a-d)+73)===(d*(2*a-d))**2+D);
}
assert(sf(300)===3&&sf(471)===471);
globalThis.poctOut={pResults,errors,shift3:roots(73,3,23)};
if(typeof console!=="undefined")console.log(JSON.stringify({pResults,errors},null,2));

assert(""+roots(73,3,23)==="0,3");
const p=23, M=([u,v])=>[mod(10*u+3*v,p),mod(-3*u-10*v,p)], pairs=[];
for(let u=0;u<p;u++)for(let v=0;v<p;v++)if(mod((u+v)**2+3*(u-v)**2+2,p)===0)pairs.push([u,v]);
for(const [u,v] of pairs){
  assert(pairs.some(x=>""+x===""+M([u,v])));
  assert(""+M(M([u,v]))===""+[mod(-u,p),mod(-v,p)]);
}
const w=[16,15], orbit=[w,M(w),M(M(w)),M(M(M(w)))];
assert(orbit.map(z=>z.join(",")).join(";")==="16,15;21,9;7,8;2,14");
