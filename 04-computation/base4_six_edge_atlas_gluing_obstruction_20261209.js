'use strict';
const a=require('node:assert/strict');
const mod=(x,n)=>(x%n+n)%n;
const det=([a,b,c,d])=>a*d-b*c;
const mat=(x,y)=>[x[0]*y[0]+x[1]*y[2],x[0]*y[1]+x[1]*y[3],x[2]*y[0]+x[3]*y[2],x[2]*y[1]+x[3]*y[3]];
const inv=(x,n)=>{for(let i=1;i<n;i+=2)if(mod(x*i,n)===1)return i;throw Error('nonunit')};
function pj(v,n){v=v.map(x=>mod(x,n));const k=inv(v[1]%2?v[1]:v[0],n);return v.map(x=>mod(k*x,n));}
const dirs=n=>[...Array.from({length:n},(_,i)=>[i,1]),...Array.from({length:n/2},(_,i)=>[1,2*i])];
function act(M,n){const D=dirs(n);return D.map(([x,y])=>{const z=pj([M[0]*x+M[1]*y,M[2]*x+M[3]*y],n);return D.findIndex(v=>v[0]===z[0]&&v[1]===z[1]);});}
const sgn=p=>p.reduce((z,v,i)=>z+p.slice(i+1).filter(w=>w<v).length,0)%2;
const seen=new Set();let good=0, kernel=0;
for(let k=0;k<256;k++){const M=[0,2,4,6].map(i=>k>>i&3);if(det(M)%2===0)continue;const p=act(M,4);a.equal(sgn(p), +(mod(det(M),4)===3)^sgn(act(M,2)));
const key=p.join('');if(seen.has(key))continue;seen.add(key);if(!sgn(p)){good++;if(act(M,2).join('')==='012')kernel++}}
a.equal(seen.size,48);a.equal(good,24);a.equal(kernel,4);
let lifts=0;
for(let k=0;k<4096;k++){const M=[0,3,6,9].map(i=>k>>i&7);if(det(M)%2===0 || act(M,2).join('')!=='012')continue;
const p=act(M,4);if(sgn(p)||p.join('')==='012345')continue;
a.notEqual(act(mat(M,M),8).join(','),dirs(8).map((_,i)=>i).join(','));lifts++}
a(lifts>0);
for(const n of [4,16,64]){const c=Array(dirs(n).length).fill(0);for(const v of dirs(4*n)){const z=pj(v,n),i=dirs(n).findIndex(w=>w.join()===z.join());c[i]++;}a(c.every(x=>x===4));}
console.log('48 projectivities, 24 edge-compatible, 4 kernel; '+lifts+' nonsplitting lift checks; base-four fibers PASS');
