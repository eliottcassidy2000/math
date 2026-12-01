"use strict";
const assert=require("node:assert/strict");
const rem=(m,n)=>((m%n)+n)%n;
function step(m){
 for(let k=0n;k<=3n;k++){
  const u=m*2n**k;
  if([2n,5n].includes(rem(u,9n))) return [(u+1n)/3n,k];
 }
 throw Error("outside unit domain");
}
function trace(m,count){
 const out=[];for(let j=0;j<count;j++){const [next,k]=step(m);out.push([next,k]);m=next;}
 return out;
}
function accepts(m,r){
 for(let i=0;i<r;i++){
  let [u,k]=step(m);if(k!==3n)return false;
  let [v,j]=step(u);if(j!==0n)return false;
  m=v;
 }
 return true;
}
assert.deepEqual(trace(4n,2),[[11n,3n],[4n,0n]]);
assert.deepEqual(trace(49n,2),[[131n,3n],[44n,0n]]);
assert.deepEqual(trace(94n,2),[[251n,3n],[335n,2n]]);
assert.deepEqual([49n,58n,67n,76n,85n,94n].map(m=>accepts(m,1)),[true,true,false,true,true,false]);
for(let r=1;r<=30;r++){
 const P=9n**BigInt(r), t=r%2?5n:15n;
 const m=4n+P*t;
 assert.equal(m%10n,9n);assert(accepts(m,r));assert(!accepts(m,r+1));
 for(let s=5n;s<t;s+=10n)assert(!accepts(4n+P*s,r));
}
for(let m=1n;m<=10000n;m++)if(m%3n)for(let r=1;r<=4;r++){
 const P=9n**BigInt(r), t=(m-4n)/P;
 const criterion=(m-4n)%P===0n&&[0n,2n].includes(rem(8n**BigInt(r-1)*t,3n));
 assert.equal(accepts(m,r),criterion);
}
console.log("Verified both reversals, the gap two-cycle, and the decimal minimal-lift formula.");
