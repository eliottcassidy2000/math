'use strict';
const assert=require('node:assert/strict');
const r=n=>Array.from({length:n},(_,i)=>i);
const m=x=>(x%5+5)%5, digits=[1,2,4,3],inv=x=>r(5).find(y=>m(x*y)===1);
const I=[1,0,0,1];
const det=a=>m(a[0]*a[3]-a[1]*a[2]);
const scale=(a,x)=>a.map(y=>m(x*y));
const str=a=>a.join('');
const mul=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]].map(m);
const invm=a=>scale([a[3],-a[1],-a[2],a[0]],inv(det(a)));
const pnorm=a=>scale(a,inv(a.find(x=>x!==0)));
const vnorm=a=>[str(a),str(scale(a,4))].sort()[0];
const app=(a,v)=>[m(a[0]*v[0]+a[1]*v[1]),m(a[2]*v[0]+a[3]*v[1])];
const all=r(625).map(i=>r(4).map(j=>Math.floor(i/5**j)%5)).filter(a=>det(a)!==0);
const gl=all.filter(a=>str(a)===vnorm(a)), pg=all.filter(a=>str(a)===str(pnorm(a)));
const invEven=pg.filter(a=>str(a)!=='1001'&&str(pnorm(mul(a,a)))==='1001'&&[1,4].includes(det(a)));
const v4=new Map();
for(const a of invEven)for(const b of invEven){
 if(a===b)continue;
 const ab=pnorm(mul(a,b));
 if(str(ab)===str(pnorm(mul(b,a)))){const L=[a,b,ab].sort((x,y)=>str(x).localeCompare(str(y)));v4.set(L.map(str).join(':'),L);}
}
const V=[...v4.keys()].sort();assert.equal(V.length,5);
const rel=a=>V.map(k=>V.indexOf(v4.get(k).map(x=>str(pnorm(mul(mul(a,x),invm(a))))).sort().join(':')));
const pair=r(5).flatMap((x,i)=>r(5).slice(i+1).map(y=>[x,y]));
const arrow=(t,i,j)=>i<j? t>>pair.findIndex(([a,b])=>a===i&&b===j)&1: 1-arrow(t,j,i);
const perm=(t,p)=>{const q=r(5).map(i=>p.indexOf(i));return pair.reduce((z,[i,j],k)=>z+(arrow(t,q[i],q[j])<<k),0);};
const parity=p=>p.reduce((z,x,i)=>z+p.slice(i+1).filter(y=>y<x).length,0)%2;
const regular=r(1024).filter(t=>r(5).every(i=>r(5).filter(j=>j!==i&&arrow(t,i,j)).length===2));
assert.equal(regular.length,24);
const ps=gl.map(a=>[a,rel(a),digits.indexOf(det(a))]);
assert.equal(new Set(ps.map(([,p])=>str(p))).size,120);
for(const [,p,j] of ps)assert.equal(parity(p),j&1);
const arkey=(a,j)=>vnorm(app(a,[1,0]))+'/'+(j&1);
let map,eps,base;
for(const t of regular){
 const E=new Map;for(const [,p,j] of ps)E.set(perm(t,p),j&1);
 const M=new Map;let good=true;
 for(const [a,p,j] of ps){
  const s=arkey(a,j),v=perm(t,p)^(Math.floor(j/2)%2?1023:0);
  if(M.has(s)&&M.get(s)!==v){good=false;break;}
  M.set(s,v);
 }
 if(good&&M.size===24&&new Set(M.values()).size===24){map=M;eps=E;base=t;break;}
}
assert(map);
function tt(t,p,j){return perm(t,p)^(Math.floor((eps.get(t)+j)/2)%2?1023:0);}
for(const [a,p,j] of ps)for(const [key,t] of map){
 const [v,e]=key.split('/');
 assert.equal(tt(t,p,j),map.get(vnorm(app(a,[...v].map(Number)))+'/'+((+e+j)%2)));
}
const pc=x=>x?1+pc(x&(x-1)):0;
for(const [a,,j] of ps)if(j%2&&str(pnorm(mul(a,a)))==='1001')assert.equal(vnorm(mul(a,a)),vnorm(scale(I,2)));
function colored(t,k){
 const s=regular.filter(u=>pc(t^u)===4&&pair.every(([i,j],h)=>!((i===k||j===k)&&(t^u)>>h&1)));
 assert.equal(s.length,1);return s[0];
}
let charts=new Set();
for(const [k,t] of map)for(const [l,u] of map){
 if(t===u||eps.get(t)!==eps.get(u))continue;
 const [a,b]=[k,l].map(x=>[...x.split('/')[0]].map(Number));let d=m(a[0]*b[1]-a[1]*b[0]);
 if(pc(t^u)===4){
  charts.add(eps.get(t)+':'+m(d*d));
  const involutions=invEven.filter(g=>str(pnorm(app(g,a)))===str(pnorm(a))&&str(pnorm(app(g,b)))===str(pnorm(b)));
  assert.equal(involutions.length,1);
  const k=r(5).find(i=>colored(t,i)===u);
  assert.equal(rel(involutions[0])[k],k);
 }
}
assert.equal(charts.size,2);
for(const [k,t] of map)for(const [l,u] of map){
 if(t===u||eps.get(t)!==eps.get(u))continue;
 const [a,b]=[k,l].map(x=>[...x.split('/')[0]].map(Number));let d=m(a[0]*b[1]-a[1]*b[0]);
 assert.equal(pc(t^u)===4,charts.has(eps.get(t)+':'+m(d*d)));
}
for(const [i,j] of pair){
 for(const e of [0,1]){let todo=new Set(regular.filter(t=>eps.get(t)===e)),sizes=[];
 while(todo.size){const x=[...todo][0],Q=[x];todo.delete(x);
  for(const t of Q)for(const k of [i,j]){const u=colored(t,k);if(todo.delete(u))Q.push(u);}sizes.push(Q.length);}
 assert.deepEqual(sizes,[6,6]);}
}
function perms(xs){return xs.length?xs.flatMap((x,i)=>perms(xs.filter((a,j)=>i!==j)).map(a=>[x,...a])):[[]];}
for(const n of [4,5]){
 const P=perms(r(n)),E=r(n).flatMap((x,i)=>r(n).slice(i+1).map(y=>[x,y])),AL=(t,i,j)=>i<j?t>>E.findIndex(([a,b])=>a===i&&b===j)&1:1-AL(t,j,i);
 const classes=new Map();
 for(let t=0;t<1<<E.length;t++){
  if(!r(n-1).every(i=>AL(t,i,i+1)))continue;
  const iso=Math.min(...P.map(p=>E.reduce((x,[i,j],k)=>x+(AL(t,p[i],p[j])<<k),0)));
  const M=classes.get(iso)||{tiles:0,h:P.filter(p=>p.slice(1).every((j,i)=>AL(t,p[i],j))).length};
  M.tiles++;classes.set(iso,M);
 }
 console.log('tilings',n,[...classes.values()].sort((a,b)=>a.tiles-b.tiles||a.h-b.h));
 assert.deepEqual([...classes.values()].map(x=>x.tiles).sort((a,b)=>a-b),n===4?[1,1,1,5]:[1,1,1,1,3,5,5,5,9,9,11,13]);
}
console.log('base and determinant charts',base,[...charts].sort());
