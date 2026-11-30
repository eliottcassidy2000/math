'use strict';
const assert=require('node:assert/strict');
const c7=[0,1,2,3,4,5,6];
function count7(d,r,s,mr,ms){
  const p=x=>{let a=2n,b=BigInt(x);for(let i=2;i<=7;i++)[a,b]=[b,BigInt(x)*b-BigInt(d-1)*a];return b};
  const tr=p(d)+BigInt(mr)*p(r)+BigInt(ms)*p(s);
  assert.equal(tr%14n,0n);return tr/14n;
}
assert.equal(count7(3,1,-2,5,4),0n);
const ho=count7(7,2,-3,28,21),big=count7(57,7,-8,1729,1520);
assert.equal(ho,18000n);
assert.equal(big,123243120000n);
assert.equal(big/9n,13693680000n);
assert.equal((big-big/9n)/ho,6086080n);
console.log(String(ho),String(big),String(big/9n));
const V=Array.from({length:50},(_,i)=>[Math.floor(i/25),Math.floor(i/5)%5,i%5]);
const adj=V.map(([a,i,x],u)=>new Set(V.flatMap(([b,j,y],v)=> {
 const step=(y-x+5)%5;
 if(a===b)return i===j && (step===a+1||step===4-a)?[v]:[];
 return ((a===0?y-x:x-y)-i*j)%5===0?[v]:[];
})));
for(let u=0;u<50;u++){
 assert.equal(adj[u].size,7);
 for(let v=u+1;v<50;v++){
  assert.equal(Number(adj[u].has(v))+[...adj[u]].filter(w=>adj[v].has(w)).length,1);
 }
}
function common(u,v){return [...adj[u]].find(w=>adj[v].has(w));}
function step(X){const Y=new Set(X);for(const u of X)for(const v of X)if(u<v&&!adj[u].has(v))Y.add(common(u,v));return Y;}
const histogram={},closures={};
function check(C){
 const A=C.map((u,i)=>common(u,C[(i+3)%7]));
 const B=C.map((u,i)=>common(A[i],C[(i+5)%7]));
 const ports=new Set([...C,...A,...B]);
 assert.equal(ports.size,21);
 for(const x of A)for(const y of A)assert.equal(adj[x].has(y),false);
 const R=V.map((_,i)=>i).filter(v=>!C.includes(v)&&C.every(u=>!adj[u].has(v)));
 assert.equal(R.length,15);
 const n=[0,0,0,0];
 for(const v of R){
  const k=A.filter(u=>adj[v].has(u)).length;
  assert.equal([...adj[v]].filter(w=>R.includes(w)).length,k);
  n[k]++;
 }
 const m=n[3],X=new Set(C),Y=step(X),Z=step(Y);
 assert.equal(Y.size,14);assert.equal(Z.size,35-2*m);
 assert.deepEqual(n,[1-m,3*m,14-3*m,m]);
 histogram[m]=(histogram[m]||0)+1;
 const sizes=[7,14,Z.size];
 let T=Z;
 while(true){const U=step(T);if(U.size===T.size)break;sizes.push(U.size);T=U;}
 closures[sizes.join('/')]=(closures[sizes.join('/')]||0)+1;
}
for(let root=0;root<50;root++){
 function scan(C){
  if(C.length===7){
   if(adj[C[6]].has(root)&&C[1]<C[6])check(C);
   return;
  }
  for(const v of adj[C[C.length-1]])if(v>root&&!C.includes(v))scan(C.concat(v));
 }
 scan([root]);
}
assert.equal(Object.values(histogram).reduce((a,b)=>a+b,0),Number(ho));
assert.deepEqual(histogram,{0:18000});
assert.deepEqual(closures,{'7/14/35/50':18000});
console.log({histogram,closures});
