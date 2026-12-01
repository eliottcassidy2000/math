"use strict";
const assert=require("node:assert/strict");
const F=[[297n,13n],[39n,11n],[15n,2n],[39n,1n]];
const step=n=>{for(const [a,b] of F)if(n*a%b===0n)return n*a/b;throw Error("halt");};
let n=2n;assert.equal(n=step(n),15n);n=step(n);
const route=(m,r)=>{for(let j=0;j<2*r;j++){
 let k=0n;for(;k<=3n;k++)if([2n,5n].includes((2n**k*m)%9n))break;
 if(k!==(j%2?0n:3n))return false;
 m=(2n**k*m+1n)/3n;
}return true;};
for(let r=1;r<=25;r++){
 const P=9n**BigInt(r),t=r%2?5n:15n,tag=r%2?13n:11n,m=n/tag+4n;
 assert.equal(n%tag,0n);assert.equal(m,4n+P*t);assert.equal(m%10n,9n);
 assert(route(m,r));assert(!route(m,r+1));n=step(n);
}
const og=[2,3,5,7,11,13,17,19,23,29,31,41,47,59,71];
const maz=[...Array.from({length:10},(_,i)=>i+1),12,4,8,12,16];
const phases=L=>[0,1,2].map(r=>L.filter(s=>s%2===1&&s%3===r));
assert.deepEqual(phases(og),[[3],[7,13,19,31],[5,11,17,23,29,41,47,59,71]]);
assert.deepEqual(phases(maz),[[3,9],[1,7],[5]]);
for(const L of [og,maz])for(const s of L)for(const r of [1,2]){
 const m=4n+9n**BigInt(r)*5n*BigInt(s);
 const predicted=s%2===1&&(s%3===0||s%3===(r%2?1:2));
 assert.equal(m%10n===9n&&route(m,r),predicted);
}
const support=[2,3,5,7,11,13,17,19,23,29,31].filter(p=>maz.some(g=>g%p===0));
assert.deepEqual(support,[2,3,5,7]);
console.log("Verified exact FRACTRAN states and both 15-object guard partitions.");
