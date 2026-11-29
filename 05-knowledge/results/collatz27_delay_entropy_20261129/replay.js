"use strict";
const assert=require("node:assert/strict");
const pow3=[1n];for(let i=1;i<4097;i++)pow3.push(3n*pow3[i-1]);
const ceil=(a,b)=>(a+b-1n)/b;
let max=0n,where,jA=0;
for(let j=1;j<=4096;j++){
 const p=1n<<BigInt(j);
 while(pow3[jA+1]<p)jA++;
 let v=ceil(BigInt(jA)*pow3[jA],3n*(p-pow3[jA]));
 if(v>max){max=v;where=[j,jA];}
}
assert.equal(max,860180n);assert.deepEqual(where,[3647,2301]);
let counts=[1n],moment=0n,first99, aMin=0;
const cdfs={};
for(let t=0;t<=4096-58;t++){
 let total=counts.reduce((a,b)=>a+b,0n),d=1n<<BigInt(t),j=t+58;
 if(t<=1000)moment+=total<<BigInt(1000-t);
 if(j===70)assert.equal(total,367n);
 if(first99===undefined&&100n*total<=d)first99=j;
 if([59,61,62,70,99,100,158].includes(j)){
  cdfs[j]=String((100000000n*(d-total))/d);
 }
 const p=2n*(1n<<BigInt(j));
 while(pow3[37+aMin]<p)aMin++;
 const next=Array(t+2).fill(0n);
 for(let a=aMin-1;a<=t;a++)if(a>=0&&counts[a]){
  if(a>=aMin)next[a]+=counts[a];
  next[a+1]+=counts[a];
 }
 counts=next;
}
assert.equal(first99,100);
const den=1n<<1000n,scale=100000000000000n;
assert.equal(moment*scale>500667160177418n*den,true);
const nTail=1000n*483n**1001n,dTail=17n*500n**1001n;
assert.equal((moment*dTail+nTail*den)*scale<500667160177424n*den*dTail,true);
// Extended Euclidean inverse is unnecessary in base two: lift the bit.
const A=pow3[37];
for(let k=1;k<=100;k++){
 let q=0n;
 for(let j=0;j<k;j++){let b=1n<<BigInt(j);if((A*q+47n)&b)q+=b;}
 assert.equal((A*q+47n)%(1n<<BigInt(k)),0n);
 let x=46n+A*q;
 for(let j=0;j<k;j++){assert.equal(x%2n,1n);x=(3n*x+1n)/2n;}
}
console.log({uniformThreshold:String(max+1n),where,first99,cdfs,conditionalMeanLower:"5.00667160177418",conditionalMeanUpper:"5.00667160177424"});
