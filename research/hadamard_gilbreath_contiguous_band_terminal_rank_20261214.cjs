'use strict';
const assert=require('node:assert/strict');
const bitcount=x=>{let w=0;for(;x;x&=x-1)w++;return w;};
let bankTests=0;
for(let a=0;a<32;a++)for(let L=1;L<=8;L++){
 const seen=new Set();
 for(let x=0;x<2**L;x++){
  let word=0;
  for(let i=0;i<L;i++){
   let mask=0;
   for(let j=0;j<L;j++)if((j&(a+i))===j)mask|=1<<j;
   word|=(bitcount(mask&x)&1)<<i;
  }
  seen.add(word); bankTests++;
 }
 assert.equal(seen.size,2**L);
}
const N=32768,LIM=450000,sieve=new Uint8Array((LIM>>1)+1),ps=[];
for(let p=3;p*p<=LIM;p+=2)if(!sieve[p>>1])for(let j=p*p;j<=LIM;j+=2*p)sieve[j>>1]=1;
for(let p=3;p<=LIM&&ps.length<=N;p+=2)if(!sieve[p>>1])ps.push(p);
assert.equal(ps.length,N+1);
let old=new Int16Array(N),neu=new Int16Array(N),dmax=0,lastOuterCap=0,lastBudget=0,minOdd=1,minAt=0,finalOdd=0;
for(let n=1;n<=N;n++){
 const x=(ps[n]-ps[n-1])/2-1;dmax=Math.max(x,dmax);neu[0]=x;
 for(let j=1;j<n;j++){const y=neu[j-1]-old[j-1];neu[j]=y>=0?y:-y;}
 const b=Math.ceil(n/2);let odds=0;
 for(let j=b;j<n;j++){odds+=neu[j]&1;if(neu[j]>1)lastOuterCap=n;}
 if(neu[b-1]>1)lastOuterCap=n;
 if(odds<dmax)lastBudget=n;
 if(n>=1024&&odds/n<minOdd){minOdd=odds/n;minAt=n;}
 const tmp=old;old=neu;neu=tmp;finalOdd=odds;
}
assert.deepEqual([ps[N],lastOuterCap,lastBudget,minAt,finalOdd,dmax],[386119,0,14,1447,8304,55]);
assert.equal(minOdd,318/1447);
console.log({bankTests,lastPrime:ps[N],lastOuterCap,lastBudget,minOdd,minAt,finalOdd,dmax});
