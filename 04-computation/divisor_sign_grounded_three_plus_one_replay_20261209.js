'use strict';

function ok(x){if(!x)throw Error("replay failed");}
const V=[0,1,2,3,4],ch=[[0,2],[0,3],[0,4],[1,3],[1,4],[2,4]],edges=V.flatMap(i=>V.slice(i+1).map(j=>[i,j]));
function perms(V){return V.length?V.flatMap((x,i)=>perms(V.filter((_,j)=>j!==i)).map(t=>[x,...t])):[[]];}
const S=perms(V);
function label(x){
 let A=V.map((u)=>V.map(v=>v===u+1?1:u===v+1?0:0));
 ch.forEach(([i,j],k)=>{A[i][j]=(x>>k)&1;A[j][i]=1-A[i][j];});
 return Math.min(...S.flatMap(a=>{const y=edges.reduce((y,[i,j])=>2*y+A[a[i]][a[j]],0);return [y,1023-y];}));
}
const C=Array.from({length:64},(_,x)=>label(x));
function pairs(V){if(!V.length)return [[]];const [a,...R]=V;return R.flatMap((b,i)=>pairs(R.filter((_,j)=>j!==i)).map(t=>[[a,b],...t]));}

const parity=x=>x.toString(2).replaceAll('0','').length%2;
const signedLift=new Set(C.map((c,x)=>c+":"+parity(x)));
ok(signedLift.size===16);
const labels=[200,0,2,8], witnesses=[[31,63],[47,63],[15,31]];
for(const [x,y] of witnesses)ok((x^y)>0&&((x^y)&((x^y)-1))===0);
for(let x=0;x<64;x++)for(let k=0;k<6;k++)if(C[x]===200&&C[x^(1<<k)]!==200)ok(!labels.includes(C[x^(1<<k)]));
ok(parity(47)!==parity(15)&&C[47]===8&&C[15]===8);
function det(M){
 if(!M.length)return 1n;
 return M[0].reduce((s,x,j)=>s+(j%2?-1n:1n)*x*det(M.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
}
function ground(N,edges,root=0){
 const I=Array.from({length:N},(_,i)=>i).filter(x=>x!==root);
 const B=I.map(i=>edges.map(([u,v,s])=>BigInt(Number(i===u)-s*Number(i===v))));
 const L=B.map(a=>B.map(b=>a.reduce((s,x,j)=>s+x*b[j]*BigInt(edges[j][3]??1),0n)));
 return {B,L,D:det(L)};
}
const U=[[1,2,1],[2,3,1],[3,1,1]], Sg=[[1,2,-1],[2,3,-1],[3,1,-1]];
ok(ground(4,U).D===0n&&ground(4,Sg).D===4n);
ok(det(ground(4,Sg).B)**2n===4n);
for(let t=0;t<=10;t++){
 ok(ground(4,[...U,[0,1,1,t]]).D===3n*BigInt(t));
 ok(ground(4,[...Sg,[0,1,1,t]]).D===4n+3n*BigInt(t));
}
function partitions(k,m){
 let a=0n,b=0n;for(let d=1;d<=k;d+=2)for(let c=3;d*c<=k;c+=2){
  a+=BigInt(d);if(d%4===3&&c%4===3)b+=BigInt(d);
 }
 return [a,b];
}
for(const X of [10,20,50,100,1000]){
 const [M,F]=partitions(X);let a=0n,b=0n;
 for(let n=1;n<=X;n+=2)for(let d=1;d<n;d+=2)if(n%d===0){
   a+=BigInt(d);if(d%4===3&&(n/d)%4===3)b+=BigInt(d);
 }
 ok(a===M&&b===F);
}
const few=[];
for(const q of [3n,7n,11n])for(let n=1n;n<=12n;n++){
 let U=0n,V=0n;
 for(let i=0n;i<n;i++){U+=q**(n+i);if(i%2n&&((n-i)%2n))V+=q**(n+i);}
 ok(U===q**n*(q**n-1n)/(q-1n));
 ok(n%2n?V===0n:V*(q+1n)===U*q);
 if(q===3n&&n<=5n)few.push([String(n),String(U),String(V)]);
}
let G=0;for(let i=0;i<100000;i++)G+=(i%2?-1:1)/(2*i+1)**2;
const A=Math.PI**2/8-1, B=(Math.PI**2/8-G)/2;
const result={sheetStates:signedLift.size,witnesses,threePlusOne:[0,4],threePlusOneWithBridge:["3t","4+3t"],fractionOddIntegers:B/(2*A),q3CumulativeEven:27/40,q3CumulativeOdd:3/40,few};
if(typeof console!=="undefined")console.log(JSON.stringify(result,null,2));
