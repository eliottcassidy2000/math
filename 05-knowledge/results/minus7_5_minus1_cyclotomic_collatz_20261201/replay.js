"use strict";
const assert=require("node:assert/strict");
const mod=(a,m)=>(a%m+m)%m;
const u=[-7,5,-1], y=u.map(x=>(x-1)/2);
for(let i=0;i<3;i++){
 assert.equal((u[i]**2-29)/4,u[(i+1)%3]);
 assert.equal(y[i]*(y[i]+1)/2-4,y[(i+1)%3]);
}
assert.equal(u[0]*u[1]+u[1]*u[2]+u[2]*u[0],-33);
const F=x=>(x*x-29)/4;
let S=new Set([-7,-5,-3,-1,1,3,5,7]);
const sizes=[S.size];for(let i=0;i<2;i++){S=new Set([...S].map(F));sizes.push(S.size);}
assert.deepEqual(sizes,[8,4,3]);
const a6=[[-12,1],[-3,-2],[-6,1],[-12,-1],[-3,2],[-6,-1]];
for(let i=0;i<6;i++){
 const[a,b]=a6[i];
 assert.deepEqual([(a*a+33*b*b-213)/12,a*b/6],a6[(i+1)%6]);
 assert.deepEqual([a,-b],a6[(i+3)%6]);
}
const signs=a6.map(([a,b])=>mod((3*mod(a+b,4)-1)/2,2));
assert.deepEqual(signs,[1,0,0,0,0,1]);
function parity(word,B){let m=1<<word, inv3=1;while((3*inv3)%m!==1)inv3++;const out=Array(m).fill(-1);
 for(let a=0;a<m;a++){
  let code=0,x=a;
  for(let i=0;i<word;i++){
   code|=(x&1)<<i;
   x=mod(x*(x+1)/2-B*inv3,m>>(i+1));
  }
  assert.equal(out[code],-1);out[code]=a;
 }
 return out;
}
for(let n=3;n<=11;n++){
 const one=parity(n,12),two=parity(n,10);
 for(let i=0;i<one.length;i++)assert.equal(mod(two[i]-one[i],8),4);
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const f=(x,D)=>x%2===0?x/2:(3*x+D)/2;
for(let a=1;a<=3;a++){
 const N=3+2**a,D=55,g=gcd(N,D);
 let x=N/g;const y=D/g;let word="";
 for(let i=0;i<6;i++){word+=x%2;x=f(x,y);}
 assert.equal(x,N/g);assert.equal(word,["110000","101000","100100"][a-1]);
 assert.equal(y,[11,55,5][a-1]);
}
let x=4;
for(let i=0;i<3;i++){assert.equal(x,[4,2,1][i]);x=f(x,5);}
assert.equal(x,4);
console.log({numeratorCycle:u,triangularCycle:y,word3:"001",word6:"110000",denominators:[11,55,5],matchingWordsCheckedThrough:11});
