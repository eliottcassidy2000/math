'use strict';
const assert=require('node:assert/strict');
const make=function doM(m){
const arr=Array.from({length:2*m},(_,i)=>i), match=(a)=>a.length===0?[[]]:a.slice(1).flatMap((x,i)=>match(a.slice(1).filter((_,j)=>i!==j)).map(M=>[[a[0],x],...M]));
const pp=(a)=>a.length===0?[[]]:a.flatMap((x,i)=>pp(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
const perms=pp(arr.slice(0,m)),canon=E=>E.map(e=>e.slice().sort((a,b)=>a-b)).sort((a,b)=>a[0]-b[0]).map(e=>e.join(",")).join("|");
const E=match(arr),map=new Map(E.map((e,i)=>[canon(e),i])),idxP=E.map(e=>Math.min(...perms.map(p=>map.get(canon(e.map(x=>x.map(i=>p[i%m]+(i>=m?m:0))))))));
const rep=[...new Set(idxP)].sort((a,b)=>a-b);
function adj(M){const N=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
 const [[a,b],[c,d]]=[M[i],M[j]], rest=M.filter((_,k)=>k!==i&&k!==j);
 for(const es of [[[a,c],[b,d]],[[a,d],[b,c]]])N.push(map.get(canon([...rest,...es])));
}return N;}
const types=rep.map(i=>{const f=Array(m).fill(-1);for(const [a,b] of E[i])if(a<m&&b>=m)f[a]=b-m;else if(b<m&&a>=m)f[b]=a-m; if(f.includes(-1))return null;const seen=new Set(),cs=[];for(let j=0;j<m;j++)if(!seen.has(j)){let k=j,t=0;do{seen.add(k);k=f[k];t++;}while(k!==j);cs.push(t);}return cs.sort((a,b)=>b-a).join("");});
const A=rep.map(i=>{const n=Array(rep.length).fill(0);for(const j of adj(E[i]))n[rep.indexOf(idxP[j])]++;return n;});
const root=rep.indexOf(idxP[map.get(canon(arr.slice(0,m).map(i=>[i,i+m])))]);return {rep,types,A,root};
};
const solve=function solve(A,B){const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;},p=(a,b=1n)=>{const q=gcd(a,b),v=b<0n?-q:q;return [a/v,b/v];},add=(x,y)=>p(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>p(x[0]*y[0],x[1]*y[1]),neg=x=>[-x[0],x[1]],iv=x=>p(x[1],x[0]);
const M=A.map((r,i)=>r.concat(B[i]).map(a=>p(BigInt(a)))); const n=A.length;
for(let k=0;k<n;k++){const i=M.findIndex((r,i)=>i>=k&&r[k][0]!==0n);[M[k],M[i]]=[M[i],M[k]];let z=iv(M[k][k]);M[k]=M[k].map(q=>mul(z,q));for(let j=0;j<n;j++)if(j!==k){let zz=neg(M[j][k]);M[j]=M[j].map((q,i)=>add(q,mul(zz,M[k][i])));}}
return M.map(r=>r.slice(n).map(x=>x.map(String).join("/")));
};
const {A,types,root}=make(4),n=types.filter(x=>x===null).length;
const ninth=12;
const U=solve(A.slice(0,n).map((r,i)=>r.slice(0,n).map((x,j)=>(i===j?ninth:0)-x)),A.slice(0,n).map(r=>r.slice(n)));
const starts=A[root].slice(0,n).flatMap((w,i)=>w?[i]:[]);
assert.deepEqual(starts,[5]);
const D=1359864n, C=U[starts[0]].map(s=>{const [a,b]=s.split('/').map(BigInt);assert.equal(D%b,0n);return a*(D/b);});
assert.deepEqual(C,[161047n,437330n,390456n,128429n,242602n]);
assert.equal(C.reduce((a,b)=>a+b,0n),D);
console.log({types:types.slice(n), classMasses:C.map(String), denominator:String(D)});