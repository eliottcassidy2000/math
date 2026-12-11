// node petersen_norm_R10_lattice_20261211.js
'use strict';
const V=[],e=[[0,1,2,3,4]],counts={},abs=Math.abs;
const det=A=>A.length===1?A[0][0]:A[0].reduce((s,x,j)=>s+x*(j%2?-1:1)*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);
for(let i=0;i<5;i++){
 for(const S of [[5,i,(i+1)%5],e[0].filter(j=>j!==i&&j!==(i+2)%5)])
  V.push(Array.from({length:6},(_,j)=>S.includes(j)?1:-1));
}
const A=V.filter((_,i)=>i%2===0),B=V.filter((_,i)=>i%2);
if(abs(det(A.map(v=>v.slice(0,5))))!==16)throw Error('basis determinant');
for(let i=0;i<5;i++)for(let j=0;j<6;j++)
 if(B[i][j]!==-A[(i+2)%5][j]+A[(i+3)%5][j]-A[(i+4)%5][j])throw Error('basis coordinates');
let observed=new Set();
const dot=(a,b)=>a.reduce((s,x,j)=>s+x*b[j],0);
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(dot(V[i],V[j])===2){
 let d=V[i].map((x,k)=>x-V[j][k]),root=d.map((x,k)=>x?k:-1).filter(x=>x>=0);
 if(root.length!==2||!root.every(k=>abs(d[k])===2)||d[root[0]]!==-d[root[1]]||observed.has(root.join(',')))throw Error('edge-root bijection');
 observed.add(root.join(','));
}
if(observed.size!==15)throw Error('root coverage');
for(let mask=0;mask<1024;mask++){
  const S=V.filter((_,i)=>mask>>i&1);if(S.length!==5)continue;
  const d=abs(det(S.map(v=>v.slice(0,5))));counts[d]=(counts[d]??0)+1;
}
if(counts[0]!==90||counts[16]!==162||Object.keys(counts).length!==2)throw Error('bases');
function code(q){
 let a=Array(q).fill(0),out=Array(11).fill(0);
 if(q===2){
   for(let t=0;t<2;t++)for(let bits=0;bits<16;bits++){
     const a=Array.from({length:5},(_,i)=>i===4?0:bits>>i&1);let w=0;
     for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)w+=(a[i]+a[j]+t)%2;
     out[w]++;
   }
 }else{
   for(let n=0;n<q**5;n++){let x=n;for(let i=0;i<5;i++){a[i]=x%q;x=Math.floor(x/q);}
     let w=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)w+=+((a[i]+a[j])%q!==0);
     out[w]++;
   }
 }
 return Object.fromEntries(out.map((v,i)=>[i,v]).filter(([,v])=>v));
}
const binary=code(2),ternary=code(3),quinary=code(5);
if(binary[4]!==15||ternary[4]!==30||ternary[6]!==60||ternary[7]!==120||ternary[9]!==20||ternary[10]!==12||quinary[4]!==60)throw Error('weight control');
console.log({edgeRoots:observed.size,indexCounts:counts,binary,ternary,quinary});
