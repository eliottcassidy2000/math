'use strict';
const a=require('node:assert/strict');
const sum=x=>x.reduce((s,v)=>s+v,0);
const mul=(X,Y)=>X.map(row=>Y[0].map((_,j)=>sum(row.map((v,k)=>v*Y[k][j]))));
const tr=X=>X[0].map((_,j)=>X.map(r=>r[j]));
const I=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
const mod=(n,m)=>(n%m+m)%m;
const pairs=Array.from({length:5},(_,i)=>Array.from({length:4-i},(_,k)=>[i,i+1+k])).flat();
const B=pairs.map(t=>I(5)[0].map((_,j)=>+t.includes(j)));
const A=pairs.map(s=>pairs.map(t=>+s.every(i=>!t.includes(i))));
a.deepEqual(mul(A,B),mul(B,I(5).map(r=>r.map(v=>1-2*v))));
a.deepEqual(mul(tr(B),B),I(5).map(r=>r.map(v=>1+3*v)));
const outer=[0,2,4,1,3].map(i=>[i,(i+1)%5].sort((x,y)=>x-y));
for(let i=0;i<5;i++) a(outer[i].every(j=>!outer[(i+1)%5].includes(j)));
const N=[[1,2],[2,-1]];
a.deepEqual(mul(N,N),[[5,0],[0,5]]);
const H=[[2.5,12.5],[.5,2.5]], C=[[1,2.5],[0,.5]];
a.deepEqual(mul(H,C),mul(C,[[0,0],[1,5]]));
const Q=[[1,1],[1,0]], U=[[1,-13],[1,3]];
const perm=M=>[0,1,2,3,4,5].map(x=>{
 const y=x===5?M[0][0]:M[0][0]*x+M[0][1],z=mod(x===5?M[1][0]:M[1][0]*x+M[1][1],5);
 return z?mod(y*[0,1,3,2,4][z],5):5;
});
const gens=[perm(Q),perm(U)], todo=[I(6).map((_,i)=>i)], seen=new Set([todo[0].join('')]);
for(const w of todo)for(const g of gens){const s=w.map(i=>g[i]);if(!seen.has(s.join(''))){seen.add(s.join(''));todo.push(s)}}
a.equal(todo.length,60); a.equal(gens[0].filter((v,i)=>v===i).length,1);
for(const k of [1,2,3,4,5]) {const m=5**k;let b=0,c=1,t=0;do{[b,c]=[c,(b+c)%m];t++}while(b!==0);a.equal(t,m)}
const det=M=>M.length===1?M[0][0]:M[0].reduce((s,v,i)=>s+(-1n)**BigInt(i)*v*det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);
const amp=x=>[1n,x,x*x,0n,0n];
const press=x=>[0n,-3n*x*x,-4n*x*x*x+12n*x,-12n*x,6n];
for(const marks of [[-7,5,-1,2,3],[1,6,11,16,21],[0,7,19,22,51]]){
 const x=marks.map(BigInt);
 for(const t of pairs){const [d,e]=t.map(i=>x[i]);const [u,v,w]=x.filter((_,i)=>!t.includes(i));
 a.equal(det([amp(u),amp(v),amp(w),press(d),press(e)]),72n*(e-d)*(v-u)*(w-u)*(w-v));}
}
console.log('Petersen fold, golden periods, projective group, stress determinants: PASS');
