"use strict";
const assert=require("node:assert/strict");
const N=1_000_000,M=new Uint16Array(N+1);
const step=x=>x%2===0?x/2:3*x+1;
function delay(n){
 let x=n,C=0,path=[];
 while(x!==1&&(x>N||!M[x])){
  path.push(x);x=step(x);assert.equal(Number.isSafeInteger(x),true);
 }
 C=x===1?0:M[x];
 for(let i=path.length-1;i>=0;i--){C++;if(path[i]<=N)M[path[i]]=C;}
 return C;
}
const records=[];
for(let i=1,best=-1;i<=N;i++){
 const t=delay(i);
 if(t>best){records.push([i,t]);best=t;}
}
assert.deepEqual(records.slice(0,10),[[1,0],[2,1],[3,7],[6,8],[7,16],[9,19],[18,20],[25,23],[27,111],[54,112]]);
assert.deepEqual(records.at(-1),[837799,524]);
for(let i=1;i<records.length;i++){
 const [n,t]=records[i];
 if(n%2===0){const [p,d]=records[i-1];assert.deepEqual([n,t],[2*p,d+1]);}
 else assert.equal(n%8===5,false);
 if(n>2)assert.equal(n%3===2,false);
 if(n>2&&n%2===0)assert.equal(n%6,0);
 if(n>1&&n%3===1&&i+1<records.length){
  const x=(4*n-1)/3;
  assert.equal(records[i+1][0]<=x,true);
  assert.equal(delay(x),t+3);
 }
 let x=n,j=0;
 while(x!==1){
  if(x%2===0){x/=2;continue;}
  let y=3*x+1,k=0;while(y%2===0){y/=2;k++;}
  if(j<=5)assert.equal(k<=2*3**j+(y===1?2:0),true);
  x=y;j++;
 }
}
// Finite first-hit layers and the valuation of their threshold complements.
let P=[1n],seen=new Set(),r=1;
for(let k=0;k<=28;k++){
 assert.equal(r,records.find(([,d])=>d>=k)[0]);
 assert.equal(new Set(P).size,P.length);
 for(const n of P){
  assert.equal(seen.has(n),false);
  if(n<=BigInt(N))assert.equal(M[Number(n)],k);
  seen.add(n);
 }
 while(seen.has(BigInt(r)))r++;
 const next=[];
 for(const n of P){next.push(2n*n);if(n%6n===4n&&n!==4n)next.push((n-1n)/3n);}
 P=next;
}
console.log({recordCount:records.length,first:records.slice(0,15),last:records.slice(-8),rankThresholdTest:28});
