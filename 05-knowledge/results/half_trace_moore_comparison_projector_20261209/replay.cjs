"use strict";
const ck=(b,m)=>{if(!b)throw Error(m);};
const eq=(a,b,m)=>ck(JSON.stringify(a)===JSON.stringify(b),m+": "+JSON.stringify([a,b]));
const mod=(x,m)=>(x%m+m)%m, ids=n=>Array.from({length:n},(_,i)=>i);
const I=n=>ids(n).map(i=>ids(n).map(j=>+(i===j)));
const tr=A=>A.reduce((s,r,i)=>s+r[i],0);
const add=(A,B)=>A.map((r,i)=>r.map((x,j)=>x+B[i][j]));
const sc=(m,A)=>A.map(r=>r.map(x=>m*x));
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0)));
const modM=(A,m)=>A.map(r=>r.map(x=>mod(x,m)));
const det=A=>A[0][0]*A[1][1]-A[0][1]*A[1][0];
const C=ids(5).map(i=>ids(5).map(j=>Number([1,4].includes(mod(j-i,5)))));
const pairs=ids(5).flatMap(i=>ids(5).slice(i+1).map(j=>[i,j]));
const P=pairs.map(a=>pairs.map(b=>Number(b.every(x=>!a.includes(x)))));
for(const [G,n,d] of [[C,5,2],[P,10,3]]){
 eq(add(mul(G,G),G),add(sc(d-1,I(n)),ids(n).map(()=>ids(n).map(()=>1))),"Moore identity");
}
const L=pairs.map(a=>ids(5).map(x=>Number(a.includes(x))));
const W=ids(5).map(i=>ids(4).map(j=>(i===j?1:i===4?-1:0)));
eq(mul(P,mul(L,W)),sc(-2,mul(L,W)),"Petersen saturated -2 sheet");
const XiR=[[0,5],[1,0]], IR=[[2,5],[-1,-2]];
const XiO=[[1,2],[2,-1]], IO=[[1,1],[-2,-1]];
const c4=1; // Square root of -3/5 chosen positive modulo 4; only the residue is needed for projection.
const expected=[[[1,0],[1,0]],[[0,0],[0,1]]];
for(const [k,Xi,S] of [[0,XiR,IR],[1,XiO,IO]]){
 eq(mul(Xi,Xi),sc(5,I(2)),"Xi-square");
 eq(mul(S,S),sc(-1,I(2)),"quarter-turn-square");
 eq(add(mul(Xi,S),mul(S,Xi)),sc(0,I(2)),"anticommutator");
 const U=mul(add(sc(c4,Xi),sc(-1,I(2))),add(S,sc(-1,I(2))));
 ck(U.flat().every(x=>x%2===0),"hidden mod 2 at each endpoint");
 const H=sc(1/2,U), H2=modM(H,2);
 eq(H2,expected[k],"the two rank-one idempotents");
 eq(mul(H2,H2),H2,"idempotent");
 eq(tr(H),1,"closed half-trace");
}
const root=ids(256).find(c=>c%4===1&&mod(5*c*c+3,256)===0);
ck(root!==undefined,"branch with c = 1 mod 4 exists");
console.log("PASS: C5/Petersen incidence, local anticommuting matrices, and both hidden-projector residues.");
