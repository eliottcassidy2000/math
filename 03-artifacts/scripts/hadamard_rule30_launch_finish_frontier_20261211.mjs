import assert from "node:assert/strict";

const specifications = [
 // d, first eligible adversarial crop, wide upper crop, wide finish, fixed seed, seed width
 [5,21,22,30,1009634,32],
 [6,12,12,23,18928368,25],
 [7,12,12,24,60229408,26],
 [8, 9, 9,22,11038908,24],
 [9, 9, 9,23,23887816,25],
 [10,8, 8,22,5916279,24],
];

function finish(n,d,cap=40){
 const N=1<<n, M=N-1, R=N>>1;
 let live=Uint32Array.from({length:N},(_,i)=>i), next=new Uint32Array(N);
 const seen=new Uint16Array(N);
 let length=N;
 for(let t=1;t<=cap;t++){
  let count=0,bad=0;const pulse=+(t===d+1);
  for(let j=0;j<length;j++){
   const x=live[j], w=(((x<<1)|pulse)^(x|(x>>>1)))&M;
   if(seen[w]!==t){seen[w]=t;next[count++]=w;bad+=+((w&7)!==5);}
   if((x&R)===0){
    const u=w^R;
    if(seen[u]!==t){seen[u]=t;next[count++]=u;bad+=+((u&7)!==5);}
   }
  }
  if(t===d+1 && seen[0]===t)return null;
  if(t>=d+1 && bad===0)return t;
  [live,next]=[next,live];length=count;
 }
 throw Error("horizon exhausted");
}
function fixed(n,d,T,x){
 const mask=n===32 ? 0xffffffff : (1<<n)-1;
 for(let j=0;j<T;j++)x=((((x<<1)|+(j===d))^(x|(x>>>1)))&mask)>>>0;
 return x&7;
}
for(const [d,first,upper,T,x,n] of specifications){
 assert.equal(finish(first-1,d),null);
 assert.equal(finish(upper,d),T);
 assert.equal(n,T+2);
 assert.equal(fixed(n,d,T-1,x),3);
}
assert.equal(finish(21,5),31);
console.log({specifications, borderline:[21,5,31]});