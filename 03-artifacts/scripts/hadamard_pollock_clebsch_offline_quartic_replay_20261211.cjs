const assert=require("node:assert/strict");
const f=(u,v)=>325n*u**4n-70n*u**3n*v-169n*u*u*v*v-28n*u*v**3n+52n*v**4n;
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;};
const mod=(x,p)=>(x%p+p)%p;
const residues=Array.from({length:7},(_,i)=>Number(mod(f(BigInt(i),1n),7n)));
assert(residues.every(Boolean));assert(325%7!==0);
let n=0;
for(let A=1;A<=325;A++)if(325%A===0)for(let C=1;C<=52;C++)if(52%C===0){
 const D=325/A,G=52/C;
 for(let B=-260;B<=260;B++){
  if(B*B>=4*A*C)continue;
  const E=(-70-B*D)/A;
  if(!Number.isInteger(E)||E*E>=4*D*G)continue;
  assert(!(A*G+B*E+C*D===-169&&B*G+C*E===-28));n++;
 }
}
const values=new Set();let primitive=0;
for(let i=0;i<40;i++)for(let j=0;j<40;j++){
 const u=1n+3630n*BigInt(i),v=1n+3630n*BigInt(j);
 if(gcd(u,v)!==1n)continue;
 const A=-5n*u+4n*v,B=5n*u*u-2n*v*v;
 const x=[2n*B-u*A,-2n*B-v*A,3n*B+u*A,-3n*B,v*A];
 assert.equal(x.reduce((a,b)=>a+b,0n),0n);
 assert.equal(x.reduce((a,b)=>a+b**3n,0n),0n);
 assert.equal(x.reduce((a,b)=>a+b*b,0n)/2n,f(u,v));
 assert.equal(mod(f(u,v),121n),110n);
 assert.equal(x.reduce(gcd,0n),1n);
 primitive++;
 if(new Set(x).size===5)values.add(f(u,v).toString());
}
console.log({residues,quadraticFactorCandidates:n,primitive,distinctValues:values.size});
