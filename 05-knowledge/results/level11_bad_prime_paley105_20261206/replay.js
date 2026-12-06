'use strict';
const assert=require('node:assert/strict');
const R=n=>Array.from({length:n},(_,i)=>i),mod=(x,n)=>(x%n+n)%n;
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(t=>[x,...t])):[[]];
const p7=perms(R(7));
const paley=(i,j)=>[1,2,4].includes(mod(j-i,7));
const cut=(i,j)=>i!==j&&((i<j)!==Boolean((10>>i^10>>j)&1));
const obs=(A)=>[p7.filter(p=>p.slice(1).every((j,i)=>A(p[i],j))).length,p7.filter(p=>R(7).every(i=>R(7).every(j=>A(i,j)===A(p[i],p[j])))).length];
assert.deepEqual(obs(paley),[189,21]);assert.deepEqual(obs(cut),[105,1]);
const lines=D=>new Set(R(7).map(t=>D.map(x=>mod(x+t,7)).sort().join('')));
for(const D of [[0,1,3],[0,1,5]]){
 const L=lines(D);assert.equal(L.size,7);
 for(const b of R(7))for(const a of [1,2,4])for(const x of L){
    const im=[...x].map(v=>mod(a*Number(v)+b,7)).sort().join('');
    assert(L.has(im));
 }
}
const a11=new Set(R(3).map(i=>11**i%35));
assert.deepEqual([...a11],[1,11,16]);
assert.equal([...a11].flatMap(a=>R(35).map(b=>a+":"+b)).length,105);
const pr=(a,q)=>{const x=a.find(z=>z!==0);if(x===undefined)throw Error('zero');const y=R(q).find(y=>mod(x*y,q)===1);return a.map(z=>mod(z*y,q)).join(',');};
const mv=(A,v,q)=>[mod(A[0]*v[0]+A[1]*v[1],q),mod(A[2]*v[0]+A[3]*v[1],q)];
const MM=(A,B,q)=>[...mv(A,[B[0],B[2]],q),...mv(A,[B[1],B[3]],q)].map((_,i,a)=>a[[0,2,1,3][i]]);
function pow(A,k,q){let I=[1,0,0,1];while(k--)I=MM(A,I,q);return I;}
const P=[0,4,1,6], I=[1,0,0,1];
const act=pow(P,3,7);for(const [s,f] of [['gl',A=>String(A)],['sign',A=>[String(A),String(A.map(z=>mod(-z,7)))].sort()[0]],['projective',A=>pr(A,7)]]){
 let j=1;while(f(pow(P,j,7))!==f(I))j++;
 assert.equal(j,{gl:48,sign:24,projective:8}[s]);
}
const atlas=q=>new Map([...R(q).map(t=>[t,1]),[1,0]].map(v=>[pr(v,q),v]));
const L5=atlas(5),L7=atlas(7);
function orbits(X,f){const seen=new Set(),L=[];for(const a of X)if(!seen.has(a)){
 let x=a,n=0;do{seen.add(x);n++;x=f(x);}while(x!==a);L.push(n);
}return L.sort((a,b)=>a-b);}
const V=[...L5.keys()].flatMap(a=>[...L7.keys()].map(b=>a+'|'+b));
const sim=x=>{const [a,b]=x.split('|');return pr(mv([1,0,0,2],L5.get(a),5),5)+'|'+pr(mv(act,L7.get(b),7),7);};
assert.deepEqual(orbits(V,sim),[8,8,8,8,8,8]);
const sh=x=>{const s=x%4===1?1:-1,p=[1,7].includes(x%8)?1:-1;return [x%5,s,s*p];};
for(const x of R(40).filter(x=>x%2)){const [j,b,e]=sh(x),y=sh(3*x%40);assert.deepEqual(y,[3*j%5,-b,e]);}
console.log('Paley and rigid cut: [H,Aut]=',obs(paley),obs(cut));
console.log('105 local affine labels; six 8-cycles on good-prime joint directions verified');
