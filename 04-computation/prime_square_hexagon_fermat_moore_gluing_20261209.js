'use strict';
const a=require('node:assert/strict');
const mod=(x,m)=>(x%m+m)%m;
function gcd(a,b){return b?gcd(b,a%b):a}
function phiFaces(x){
 let F={};
 for(let k=1;k<4;k++){
 const A=x.slice(0,k),B=x.slice(k),dim=w=>w.every(y=>y===w[0])?0:w.length-1;
 const fac=w=>w.length<2?1:w.length*fac(w.slice(1));
 const verts=w=>fac(w)/[...new Set(w)].reduce((p,v)=>p*fac(w.filter(z=>z===v)),1);
 if(dim(A)+dim(B)===2){const v=verts(A)*verts(B);F[v]=(F[v]||0)+(k===2?6:4)}
 }return F;
}
for(const [x,F] of [[[0,1,2,3],{4:6,6:8}],[[0,0,1,2],{3:4,6:4}],[[0,1,1,2],{3:8,4:6}],[[0,0,1,1],{3:8}],[[0,0,0,1],{3:4}]])a.deepEqual(phiFaces(x),F);
for(const qs of [[5],[25],[5,13],[5,17],[5,13,17]]){
 const N=qs.reduce((x,y)=>x*y,1),d=2**qs.length;
 const K=Array.from({length:N},(_,i)=>i).filter(i=>mod(i*i,N)===1);a.equal(K.length,d);
 const c=new Map();for(const i of K)for(const j of K){const h=mod(i+j,N);c.set(h,(c.get(h)||0)+1);}
 a.equal([...c.values()].reduce((s,v)=>s+v*v,0),6**qs.length);
 const Q=Math.max(...qs);let t=0;const seen=new Set([0]);
 for(let j=0;j<Q;j++){const s=K.find(k=>qs.every(q=>mod(k,q)===mod(j<(Q+q)/2?1:-1,q)));t=mod(t+s,N);seen.add(t)}
 a.equal(t,0);a.equal(seen.size,Q);
}
const pow=(b,e,m)=>{let v=1n;for(;e;e>>=1n,b=b*b%m)if(e&1n)v=v*b%m;return v};
const leg=(p,q)=>pow(p,(q-1n)/2n,q)===1n?1:-1;
const fs=[3n,5n,17n,257n,65537n];
const isPrime=n=>{if(n<2||n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true};
for(const p of [...fs,641n,6700417n,274177n,67280421310721n])a.equal(isPrime(Number(p)),true);
a.equal(641n*6700417n,2n**32n+1n);
a.equal(274177n*67280421310721n,2n**64n+1n);
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){a.equal(leg(fs[j],fs[i]),i<2?-1:1);a.equal(leg(fs[i],fs[j]),i<2?-1:1);}
for(const p of [641n,6700417n,274177n,67280421310721n])a.deepEqual(fs.map(q=>leg(q,p)),p===641n?[-1,1,-1,-1,-1]:p===6700417n?[1,-1,-1,-1,-1]:p===274177n?[1,-1,1,1,1]:[-1,1,1,1,1]);
console.log('Coxeter facets, CRT cycle moments and Fermat pairing signs: PASS');
