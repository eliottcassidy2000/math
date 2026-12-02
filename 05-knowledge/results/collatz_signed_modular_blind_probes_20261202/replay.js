'use strict';

const mod=(x,m)=>(x%m+m)%m;
function U(x,e){return x%2?(3*x+e)/2:x/2;}
function tr(x,e,m,k){
 const r=[mod(x,m)],w=[];
 for(let i=0;i<k;i++){w.push(mod(x,2));x=U(x,e);r.push(mod(x,m));}
 return [r.join(','),w.join('')];
}
function ell(m){
 const e=1,inv=(m+1)/2,r=mod(-e*inv,m),q=[r],at=new Int32Array(m);
 at.fill(-1);at[r]=0;
 for(let i=0;i<q.length;i++){
  const a=q[i];for(const y of [a*inv,(3*a+e)*inv]){
   const b=mod(y,m);if(b===r)return at[a]+1;
   if(at[b]<0){at[b]=at[a]+1;q.push(b);}
  }
 }
 throw Error('no return');
}

function assert(t,m){if(!t)throw Error(m);}
function edges(r,e,m){let v=(m+1)/2;return [mod(r*v,m),mod((3*r+e)*v,m)];}
for(let m of [3,5,7,9,11,13,15,17,31,33,37])for(let k=1;k<=7;k++)for(let e of [-1,1]){
 const a=new Map,p=new Map,G=1<<k;
 for(let x=0;x<G*m;x++){
  const [r,w]=tr(x,e,m,k);
  a.set(r,(a.get(r)||0)+1);
  const r0=x%m, tag=[r0,w].join();
  assert(!p.has(tag),'unique parity lift');p.set(tag,x);
 }
 let best=0;
 for(let [g,n] of a){
  const R=g.split(',').map(Number);let b=0;
  for(let i=0;i<k;i++){const e2=edges(R[i],e,m);assert(e2.includes(R[i+1]),'valid edge');b+=e2[0]===e2[1];}
  assert(n===2**b,'exact fibre');
  best=Math.max(best,b);
 }
 assert(best===Math.ceil(k/ell(m)),'sharp shortest return budget');
}
const e3=[1,2,1,2,1].join();
for(let e of [1,-1]){
 const x=[];for(let i=1;i<48;i+=3){let [r,p]=tr(i,e,3,4);if(r===e3)x.push([i,p]);}
 assert(x.map(v=>v[0]).join()===(e>0?'1,4,16,37':'16,22,40,46'),'mod 48 example');
 console.log(JSON.stringify([e,x]));
}
for(let [x,k] of [[1,1],[5,3],[17,11]]){
 let y=x;for(let i=1;i<=k;i++){y=U(y,-1);assert((i===k)===(y===x),'cycle primitive period');}
}
console.log('All enumerated finite fibres and sharp return budgets passed.');
