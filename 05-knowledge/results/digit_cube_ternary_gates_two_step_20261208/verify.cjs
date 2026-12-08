'use strict';
const a=require('node:assert/strict');
const F=x=>[...String(x)].reduce((s,d)=>s+Number(d)**3,0);
const label=n=>{const v=[],m=new Map();while(!m.has(n)){m.set(n,v.length);v.push(n);n=F(n)}const z=v.slice(m.get(n)),i=z.indexOf(Math.min(...z));return z.slice(i).concat(z.slice(0,i))};
const cycles=[...new Map(Array.from({length:2188},(_,i)=>label(i+1)).map(v=>[v[0],v])).values()].sort((x,y)=>x[0]-y[0]);
a.deepEqual(cycles,[[1],[55,250,133],[136,244],[153],[160,217,352],[370],[371],[407],[919,1459]]);
const v=cycles.flat(), non=cycles.filter(z=>z.length>1).flat();a.equal(v.length,15);a.equal(non.length,10);a.equal(non.every(x=>x%3===1),true);
a.deepEqual(v.filter(x=>x%9===1).sort((x,y)=>x-y),[1,55,136,217,244,352,370,919,1459]);
a.equal(Math.max(...Array.from({length:2916},(_,i)=>F(i+1))),2188);
for(let k=1;k<=4;k++)a.equal(new Set(Array.from({length:10**k},(_,n)=>[n%9,F(n)%9].join(','))).size,3*Math.min(2*k+1,9));
function predecessor(m,r,Y,t){
 const M=3n**BigInt(m), arr=[...Array(t).fill(2),...Array(Y-8*t).fill(1)];
 const d=arr[0], staticRes=arr.slice(1).reduce((s,x,i)=>(s+BigInt(x)*10n**BigInt(i))%M,0n);
 let p=10n**BigInt(arr.length), o=Math.max(1,3**(m-2));
 for(let j=0;j<o;j++,p*=10n){
  if((p*BigInt(d)+staticRes)%M===BigInt(r)){
   const result=String(d)+'0'.repeat(j+1)+arr.slice(1).reverse().join('');
   a.equal(F(result),Y);a.equal(BigInt(result)%M,BigInt(r));return result;
  }
 }
 throw Error('unreachable');
}
for(let k=2;k<=5;k++)for(let Y=16;Y<=19;Y++)for(let r=Y%3;r<3**k;r+=3){
 const t=[0,1,2].find(t=>(Y-6*t)%9===r%9);predecessor(k,r,Y,t);
}
console.log('Verified the minimal trapping interval, the two nines, and exact inverse lifts.');
