"use strict";
const assert=require("node:assert/strict");
function graph(n,f){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&!!f(i,j)));}
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
const P=graph(10,(a,b)=>pairs[a].every(x=>!pairs[b].includes(x)));
const q=x=>(x%5+5)%5;
const H=graph(50,(a,b)=>{
 if(a>=25&&b<25)[a,b]=[b,a];
 const i=Math.floor(a%25/5),j=Math.floor(b%25/5),x=a%5,y=b%5;
 if(a<25&&b>=25)return q(y-x-i*j)===0;
 return i===j&&[a<25?1:2,a<25?4:3].includes(q(y-x));
});
function rank(A,p) {
 if(!A.length)return 0;A=A.map(r=>r.map(x=>(x%p+p)%p));
 let k=0;
 for(let j=0;j<A[0].length&&k<A.length;j++){
  const u=A.findIndex((r,i)=>i>=k&&r[j]);if(u<0)continue;
  [A[k],A[u]]=[A[u],A[k]];
  let v=1;while((v*A[k][j])%p!==1)v++;
  for(let i=k+1;i<A.length;i++)if(A[i][j]){
   const w=A[i][j]*v%p;
   for(let l=j;l<A[i].length;l++)A[i][l]=(A[i][l]-w*A[k][l]+p*p)%p;
  }
  k++;
 }
 return k;
}
for(let G of [P,H]){
 const n=G.length,d=G[0].filter(Boolean).length;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
  const S0=G[a].flatMap((x,i)=>x||G[b][i]?[i]:[]);
  const K=rank(G.map(r=>S0.map(j=>+r[j])),2);
  const D=rank(G.map((r,i)=>S0.map(j=>1+Number(i===j)+Number(r[j]))),2);
  assert.equal(S0.length-K,G[a][b]?1:0);assert.equal(S0.length-D,2);
 }
 const masks=G.map(r=>r.reduce((s,e,i)=>e?s|(1n<<BigInt(i)):s,0n));
 const t=(d+1)/2,c=new Map;
 function visit(pos,amount,value){
   if(!amount){c.set(value,(c.get(value)||0)+1);return;}
   for(let i=pos;i<=n-amount;i++)visit(i+1,amount-1,value^masks[i]);
 }
 visit(0,t,0n);
 const hist={};for(const k of c.values())hist[k]=(hist[k]||0)+1;
 if(d===3)assert.equal(JSON.stringify(hist),'{"1":15,"2":15}');
 console.log({d,firstCollisionLayer:t,multiplicities:hist});
 if(d!==7)continue;
 const m=d-1,z=m-2,heads=G[0].flatMap((x,i)=>x?[i]:[]);
 const blocks=heads.map(h=>G[h].flatMap((x,i)=>x&&i!==0?[i]:[]));
 const cols=blocks.flatMap(B=>B.slice(0,z).map(a=>[a,B[z]]));
 const row=blocks.flatMap(B=>B.slice(0,z).map(a=>[a,B[m-1]]));
 const Q=row.map(([a,b])=>cols.map(([c,e])=>+G[a][c]-G[a][e]-G[b][c]+G[b][e]));
 for(let p of [2,3]){
  const K=Q.length,K0=rank(Q,p),K1=rank(Q.map((r,i)=>r.map((x,j)=>x+Number(i===j))),p);
  assert.equal(K0+K1,K);
  console.log({d,p,zero:K1,minusOne:K0});
  for(let a=0;a<d;a++)for(let b=a+1;b<d;b++){
   const T=Q.map((_,i)=>i).filter(i=>[a,b].includes(Math.floor(i/z))),J=Q.map((_,i)=>i).filter(i=>!T.includes(i));
   assert.equal(rank(J.map(i=>T.map(j=>Q[i][j])),p),2*z);
  }
 }
}
assert.equal(54*27-1407,51);assert.equal(54*28-1462,50);
console.log("Two-neighborhood shortening and two-branch transmission checks passed.");


function detMod(A,p) {
 A=A.map(r=>r.map(x=>(x%p+p)%p));let det=1;
 for(let i=0;i<A.length;i++){
  let u=i;while(u<A.length&&!A[u][i])u++;if(u===A.length)return 0;
  if(u!==i){[A[u],A[i]]=[A[i],A[u]];det=(p-det)%p;}
  const x=A[i][i];det=det*x%p;let v=1;while(v*x%p!==1)v++;
  for(let j=i+1;j<A.length;j++)if(A[j][i]){
   const a=A[j][i]*v%p;
   for(let k=i+1;k<A.length;k++)A[j][k]=(A[j][k]-a*A[i][k]+p*p)%p;
  }
 }
 return det;
}
const frame=(skip)=>{
 const m=56, N=3*(m-1), ts=Array.from({length:55},(_,i)=>i).filter(i=>i!==skip);
 const shifts=t=>[0,t,(2*t+Number(t>=28))%56];
 const diffs=Array.from({length:3},()=>Array.from({length:3},()=>Array(m).fill(0)));
 for(const t of ts){const a=shifts(t);for(let i=0;i<3;i++)for(let j=0;j<3;j++)diffs[i][j][(a[j]-a[i]+m)%m]++;}
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)if(Math.max(...diffs[i][j])>1)throw Error("4-cycle");
 return Array.from({length:N},(_,a)=>Array.from({length:N},(_,b)=>{
  const i=Math.floor(a/55),j=Math.floor(b/55),x=a%55,y=b%55;
  const f=diffs[i][j];return 225*Number(a===b)-4*(f[(x-y+m)%m]-f[(x-55+m)%m]);
 }));
};

const v=detMod(frame(0),11);
assert.equal(v,8);
assert(!Array.from({length:11},(_,a)=>a*a%11).includes(v));
const G0=Array.from({length:56},(_,i)=>[Math.floor(i/8),i%8]);
const mult=s=>(s<<1)^((s&4)?11:0), mod7=x=>(7+x%7)%7;
const translations=G0.filter(([r,s])=>s!==0||r>1);
const shifts=translations.map(([r,s])=>[[0,0],[r,s],[2*r%7,mult(s)]]);
const missing={};
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
 const hit=new Set(shifts.map(a=>8*mod7(a[j][0]-a[i][0])+(a[j][1]^a[i][1])));
 assert.equal(hit.size,54);
 missing[""+i+j]=G0.filter(([r,s])=>!hit.has(8*r+s));
 assert.equal(missing[""+i+j].length,2);
 assert(missing[""+i+j].every(c=>c[1]===0));
}
for(const rows of Object.values(missing)) assert.notEqual(rows[0][0],rows[1][0]);
let tr=0;
for(const [a,u] of missing["01"])for(const[b,w]of missing["02"])
 if(missing["12"].some(([c,y])=>mod7(a+c)===b&&(u^y)===w))tr++;
assert.equal(tr,2);
console.log("Two rooted C3/C4-free cross panels rejected: determinant mod 11 = 8; equal pair cycle profiles but only two unused triangles per slot.");
