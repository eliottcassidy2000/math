'use strict';
const assert=(x,m)=>{if(!x)throw Error(m)};
function check(q){
  const mod=x=>((x%q)+q)%q;
  const key=a=>a.reduceRight((s,x)=>s*q+x,0);
  const det=a=>mod(a[0]*a[3]-a[1]*a[2]);
  const inv=x=>{for(let i=1;i<q;i++)if(mod(i*x)===1)return i;throw Error('singular')};
  const invert=a=>[a[3],-a[1],-a[2],a[0]].map(x=>mod(x*inv(det(a))));
  const mul=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]].map(mod);
  const row=(h,a)=>[h[0]*a[0]+h[1]*a[2],h[0]*a[1]+h[1]*a[3]].map(mod);
  let cubic;
  outer:for(let a=0;a<q;a++)for(let b=0;b<q;b++) for(let c=0;c<q;c++){
    if(Array.from({length:q},(_,x)=>x).some(x=>mod(x*x*x+c*x*x+b*x+a)===0))continue;
    cubic=[a,b,c];break outer;
  }
  assert(cubic,'irreducible cubic');
  const t=v=>[-cubic[0]*v[2],v[0]-cubic[1]*v[2],v[1]-cubic[2]*v[2]].map(mod);
  const maps=[];
  for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++){
    const u=t([a,b,c]),v=t(u);
    maps.push({M:[u[1],v[1],u[2],v[2]],h:[u[0],v[0]]});
  }
  assert(new Set(maps.map(x=>key(x.M))).size===q**3,'projection injective');
  const A=maps.filter(x=>det(x.M));
  const B=A.map(x=>{const M=invert(x.M);return {M,h:row(x.h,M),Mi:x.M}});
  assert(A.length===q**3-q**2,'full rank count');
  const bad=new Set();
  for(const a of A)for(const b of B)bad.add(key(mul(a.M,b.Mi))*q*q+key(a.h.map((x,j)=>mod(x-b.h[j]))));
  const valid=q*q*(q*q-1)*(q*q-q);
  assert(bad.size<=A.length**2 && valid-A.length**2===q**3*(q-1)**2,'budget');
  let chosen;
  search:for(let i=0;i<q**4;i++){
    const g=Array.from({length:4},(_,j)=>Math.floor(i/q**j)%q);
    if(!det(g))continue;
    for(let k=0;k<q*q;k++)if(!bad.has(i*q*q+k)){chosen={g,f:[k%q,Math.floor(k/q)]};break search;}
  }
  const {g,f}=chosen;
  const graphs=new Set(A.map(x=>key(x.M)*q*q+key(x.h)));
  assert(B.every(x=>!graphs.has(key(mul(g,x.M))*q*q+key(x.h.map((h,j)=>mod(h+f[j]))))),'independent collision check');
  // Point counts for both covers: normalize the first nonzero coordinate.
  const normalize=p=>key(p.map(x=>mod(x*inv(p.find(y=>y!==0)))));
  const points=(u,v)=>[normalize(v),...Array.from({length:q},(_,s)=>normalize(u.map((x,j)=>mod(x+s*v[j]))))];
  const d=new Map(), lines=new Set();
  function add(u,v){const P=points(u,v);const k=P.slice().sort((a,b)=>a-b).join(',');assert(!lines.has(k),'distinct line');lines.add(k);for(const p of P)d.set(p,(d.get(p)||0)+1);}
  const C=[1,0,0,0,0];
  for(const [i,j] of [[1,2],[3,4]]){
    const u=s=>Array.from({length:5},(_,k)=>k===i?1:k===j?s:0);
    for(let s=0;s<q;s++)add(C,u(s)); add(C,Array.from({length:5},(_,k)=>+(k===j)));
  }
  for(const {M:[a,b,c,e],h:[h,k]} of maps){
    add([h,1,0,a,c],[k,0,1,b,e]);
    add([mod(h+f[0]*a+f[1]*c),a,c,g[0],g[2]],[mod(k+f[0]*b+f[1]*e),b,e,g[1],g[3]]);
  }
  assert(lines.size===2*(q**3+q+1) && d.size===q**4+q**3+q*q+q+1,'cover size');
  for(const [p,w] of d)assert(w===(p===key(C)?2*q+2:2),'point degrees');
  return {q,cubic,rankFull:A.length,valid,bad:bad.size,free:valid-bad.size,chosen,points:d.size,lines:lines.size};
}
const results=[2,3,5,7,11].map(check);
console.log(JSON.stringify(results,null,2));
