'use strict';
const assert=require('node:assert/strict');
const mod=(x,m)=>((x%m)+m)%m, c=[0n,20n,30n];
function direct(H,k){
 const m=9**k;
 const F=Array.from({length:m},(_,x)=>{
  if(!x)return 0n;
  let z=1n;
  while(x%9===0){x/=9;z*=3n;}
  return z*c[x%3];
 });
 let s=0n;
 for(let x=0;x<m;x++)s+=H.reduce((r,h)=>r*F[mod(x+h,m)],1n);
 return s;
}
function trie(H,k){
 if(!H.length)return 9n**BigInt(k);
 if(!k)return 0n;
 let sum=0n;
 for(let a=0;a<3;a++){
   let v=1n;const cluster=[];
   for(const h of H){const b=mod(a+h,3);if(b)v*=c[b];else cluster.push(h);}
   if(!cluster.length)sum+=v*3n*9n**BigInt(k-1);
   else if(cluster.every(h=>mod(h-cluster[0],9)===0)){
     const shift=mod(-cluster[0],9);
     sum+=v*3n**BigInt(cluster.length)*trie(cluster.map(h=>(h+shift)/9),k-1);
   }
 }
 return sum;
}
const fixtures=[[0],[0,3],[0,1,2],[0,1,3],[0,2,3],[0,1,2,3,4],[0,1,2,3,4,5],[0,1,2,3,4,14],[0,9,18],[0,0,3]];
for(let k=1;k<=4;k++)for(const H of fixtures)assert.equal(trie(H,k),direct(H,k));
let tested=0,zero6=0;
function subsets(H,j){
 if(H.length){
  const t=trie(H,2);assert.equal(t,direct(H,2));tested++;
  if(H.length<=5)assert(t>0n);
  if(H.length===6&&t===0n)zero6++;
 }
 if(H.length===6)return;
 for(let i=j;i<9;i++)subsets(H.concat(i),i+1);
}
subsets([],0);
assert.equal(zero6,27);
console.log('40 depth checks, '+tested+' subset checks, '+zero6+' vanishing six-subsets modulo nine');
