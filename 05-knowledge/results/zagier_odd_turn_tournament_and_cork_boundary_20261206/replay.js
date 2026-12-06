'use strict';
const assert=require('node:assert/strict');
const R=n=>Array.from({length:n},(_,i)=>i), key=x=>x.join(',');
const m=(a,b)=>(a%b+b)%b;
function F([x,y,z]){
 if(x<y-z)return [x+2*z,z,y-x-z];
 if(x<2*y)return [2*y-x,y,x-y+z];
 return [x-2*y,x-y+z,y];
}
const G=([x,y,z])=>[x,z,y], P=x=>G(F(x)), bit=([x,y,z])=>m((x-1)/2+y+z,2);
function table(n){
 const S=[];
 for(let x=1;x*x<n;x+=2){
  const q=(n-x*x)/4;
  for(let y=1;y*y<=q;y++)if(q%y===0){S.push([x,y,q/y]);if(y*y!==q)S.push([x,q/y,y]);}
 }
 return S;
}
function cert(n,checkArcs){
 const S=table(n),keys=new Set(S.map(key)),all=new Set(),index=new Map(),O=[];
 for(const x of S){
  assert(keys.has(key(F(x))));assert.deepEqual(F(F(x)),x);
  assert.equal(bit(x)^bit(P(x)),x[0]<x[1]-x[2]||x[0]>2*x[1]?1:0);
  if(all.has(key(x)))continue;
  let z=x,C=[];do{C.push(z);all.add(key(z));index.set(key(z),[O.length,C.length-1]);z=P(z);}while(key(z)!==key(x));
  O.push(C);
 }
 if(checkArcs){
  const id=index.get(key([1,1,(n-1)/4]))[0],ids=R(O.length),Ls=[],Rs=[];
  const used=new Set([id]);
  for(const j of ids)if(!used.has(j)){
   const [k]=index.get(key(F(O[j][0])));assert(j!==k);
   used.add(j);used.add(k);Ls.push(j);Rs.push(k);
  }
  const ord=Ls.concat([id],Rs.reverse());
  const arc=(x,y)=>{
   const [i,a]=index.get(key(x)),[j,b]=index.get(key(y));
   return i!==j?ord.indexOf(i)<ord.indexOf(j):m(b-a,O[i].length)<=(O[i].length-1)/2;
  };
  for(const x of S)for(const y of S)if(key(x)!==key(y)){
   assert.equal(arc(x,y),arc(P(x),P(y)));
   assert.equal(arc(x,y),!arc(F(x),F(y)));
   assert.equal(arc(x,y),!arc(G(x),G(y)));
  }
 }
 return O.map(L=>L.length).sort((a,b)=>a-b);
}
let N=0;
for(let p=5;p<=30000;p+=4)if(!R(Math.floor(Math.sqrt(p))-1).some(i=>p%(i+2)===0)){
 N++;
 const O=cert(p,p<=401);
 assert(O.every(n=>n%2));
 if(p===229)assert.deepEqual(O,[7,7,15]);
 const r=R(p).find(x=>x*x%p===p-1),k=Math.floor(Math.sqrt(p));
 const L=R(k+1).map(j=>[r*j%p,j]).sort((a,b)=>a[0]-b[0]);
 const cand=L.map(([x,i],a)=>{const [y,j]=L[(a+1)%L.length];return [m(y-x,p),j-i];}).sort((x,y)=>x[0]-y[0])[0];
 assert.equal(cand[0]**2+cand[1]**2,p);
}
assert.equal(N,1611);
assert(cert(21,false).includes(4));
console.log('Checked all',N,'prime discriminants through 30000; p=229 product periods 7,7,15.');
