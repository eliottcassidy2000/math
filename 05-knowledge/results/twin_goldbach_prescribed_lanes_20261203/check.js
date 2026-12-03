"use strict";
const A=require("node:assert/strict"), N=10_000_000, X=Math.floor((N-1)/6);
const O=new Uint8Array(N+1), P=new Uint8Array(X+1),C=new Uint8Array(X+1);
for(let p=2;p<=N;p++)if(!O[p])for(let q=p;q<=N;q*=p){for(let n=q;n<=N;n+=q)O[n]++;if(q>N/p)break;}
for(let k=1;k<=X;k++)if(O[6*k-1]===1&&O[6*k+1]<=2){C[k]=1;if(O[6*k+1]===1)P[k]=1;}
function pairs(B){
 const A=Array.from({length:4},()=>[]), r=[];
 for(let k=1;k<=X;k++)if(B[k])A[k%4].push(k);
 for(let a=0;a<4;a++)for(let b=a;b<4;b++){
  let count=0,last=0,list=[];
  for(let m=2+((a+b-2+8)%4);m<=X;m+=4){
   let ok=false;
   for(const k of A[a]){if(k>=m || (a===b&&2*k>m))break;if(B[m-k]){ok=true;break;}}
   if(!ok){count++;last=m;if(B===C)list.push(m);}
  }
  r.push([a,b,count,last,list]);
 }
 return r;
}
const p=pairs(P),c=pairs(C);
A.deepEqual(p.map(row=>row.slice(2,4)),[[189,19944],[43,4089],[35,2526],[41,5051],[100,21146],[16,4819],[26,3336],[81,30684],[18,5541],[121,17826]]);
A.deepEqual(c.map(row=>row[4]),[[4,28],[],[2],[3],[],[],[],[8],[],[2]]);
let last=0, same=[4,1,2,3];
for(let i=0;i<4;i++){A.equal(C[same[i]],1);A.equal(same[i]%4,i);}
for(let a=0;a<4;a++)for(let b=a;b<4;b++)for(let d=b;d<4;d++)
 for(let m=3;m<=32;m++){if((m-a-b-d)%4!==0)continue;
   let ok=false;
   for(let k=1;k<m-1;k++)for(let l=1;l<m-k;l++){let s=m-k-l;
      if(C[k]&&C[l]&&C[s]&&k%4===a&&l%4===b&&s%4===d)ok=true;}
   if(!ok)last=Math.max(last,m);
 }
A.equal(last,10);
// For m>=33, removing same[a] leaves a checked compatible pair, 29<=m-same[a]<=X
// when m<=X+1.
console.log({p,c,last,pairLimit:X,tripleLimit:X+1});
