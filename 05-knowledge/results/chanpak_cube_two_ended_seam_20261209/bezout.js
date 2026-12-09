// node bezout.js

function test(x,msg){if(!x)throw Error(msg);}
function arcs(n,m) {
 let A=Array.from({length:n},()=>Array(n).fill(0)); let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 A[i][j]=1-(m>>k++&1);A[j][i]=1-A[i][j];}
 return A;
}
function join(...bs){const V=bs.flatMap((B,i)=>B.map((_,j)=>[i,j]));
 return V.map(([i,j])=>V.map(([u,v])=>i===u?bs[i][j][v]:+(i<u)));
}
function apex(D,w){const n=D.length, cols=D.map((_,i)=>w>>i&1);
return D.map((r,i)=>r.concat(1-cols[i])).concat([cols.concat(0)]);}
function pad(A,a,right){return A.map((r,i)=>r.concat(+(right?(i!==a):(i===a))))
 .concat([A.map((_,i)=>+(right?(i===a):(i!==a))).concat(0)]);}
function count(A){
 const n=A.length, all=(1<<n)-1, f=Array.from({length:all+1},()=>new Float64Array(n));
 for(let s=1;s<=all;s++)for(let j=0;j<n;j++)if(s>>j&1){
  const t=s^(1<<j);if(!t){f[s][j]=1;continue;}
  let z=0;for(let i=0;i<n;i++)if(A[i][j])z+=f[t][i];f[s][j]=z;
 }
 return f[all].reduce((p,q)=>p+q,0);
}

const U=arcs(8,262150667), V=arcs(8,205273167);
test(count(U)===89&&count(V)===237,'Bezout deletion counts');
const G=join(U,V), us=[241,234],vs=[58,139];
const N=count(apex(G,us[0]|vs[0]<<8));
const counts=us.flatMap((a,i)=>vs.map((b,j)=>{
 const got=count(apex(G,a|b<<8));
 test(got===N+1422*i+1424*j,'Bezout closure');
 return got;
}));
console.log({N,counts,unitPair:[counts[2],counts[1]]});
