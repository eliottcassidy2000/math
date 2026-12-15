'use strict';
const assert=require('node:assert/strict');
const gcd=(a,b)=>b?gcd(b,a%b):a,mod=(a,b)=>(a%b+b)%b;
function run(ps){
 const W=ps.reduce((a,b)=>a*b,1),rs=ps.map(p=>(p-1)/2),L=rs.reduce((a,b)=>a*b/gcd(a,b),1);
 if(L<2)return;
 const inv4=Array.from({length:W},(_,i)=>i).find(a=>4*a%W===1);
 const vals=Array.from({length:L},(_,i)=>{let a=0;
  for(let j=0;j<ps.length;j++){const p=ps[j];while(a%p!==mod(2*(2*(i%rs[j])+1),p))a+=ps.slice(0,j).reduce((x,y)=>x*y,1);}
  return a;
 }).sort((a,b)=>mod(b*inv4,W)-mod(a*inv4,W));
 assert.equal(new Set(vals).size,L);
 let Q=0;for(let j=0;j<L;j++){
 const a=vals[j],b=vals[(j+1)%L],d=mod((a-b)*inv4,W);
 assert.equal(gcd(a,W),1);assert.equal(gcd(a+2,W),1);assert.equal(mod(a+2+2-4*(1+d),W),b);Q+=1+d;
 }
 assert.equal(Q,L+W);
 for(const p of ps)for(let i=1;i<p;i++)assert.equal(vals.filter(a=>a%p===i).length+vals.filter(a=>(a+2)%p===i).length,2*L/(p-1));
 if(W===15)assert.equal(vals.filter(a=>[1,2,13].includes(a)).length+vals.filter(a=>[1,2,13].includes((a+2)%W)).length,L);
 return [W,L,Q];
}
console.log([run([3,5]),run([3,5,7]),run([3,5,7,11,13,17])]);