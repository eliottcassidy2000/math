"use strict";
const assert=require("node:assert/strict");
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0)+(b[i]??0));
const m=(a,b)=>a.reduce((s,x,i)=>add(s,[...Array(i).fill(0),...b.map(y=>x*y)]),[]);
const scale=(a,k)=>a.map(x=>k*x);
const D=[0,0,1,2,1],u=[1,1],u3=m(u,m(u,u)),u4=m(u,u3);
const F=add(add(m([0,2,1],D),m([0,2],u3)),[0,0,-1]);
const G=add(add(add(m([0,0,1],D),[0,0,2,2]),scale(u4,-1)),m([0,2],u3));
const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
assert.deepEqual(trim(add(m([-1,0,1],F),scale(m([0,2,1],G),-1))),scale(m([0,0,0,1],m([1,1],[2,1])),-4));
const f=n=>(n*n-29)/4;
const I=[-7,-5,-3,-1,1,3,5,7], image=S=>[...new Set(S.map(f))].sort((a,b)=>a-b);
assert.deepEqual(image(I),[-7,-5,-1,5]);assert.deepEqual(image(image(I)),[-7,-1,5]);
assert.deepEqual([-7,5,-1].map(f),[5,-1,-7]);
const V=[[-12,1],[-3,-2],[-6,1],[-12,-1],[-3,2],[-6,-1]];
const mod=(n,p)=>(n%p+p)%p;
const norms=[];
for(let i=0;i<6;i++){
 const [a,b]=V[i];
 assert.deepEqual([(a*a+33*b*b-213)/12,a*b/6],V[(i+1)%6]);
 assert.deepEqual([a,-b],V[(i+3)%6]);
 for(let j=i+1;j<6;j++){
  const [x,y]=V[j];let n=Math.abs((a-x)**2-33*(b-y)**2);
  norms.push(n);for(const p of [2,3,11])while(n%p===0)n/=p;assert.equal(n,1);
 }
}
const inv=(a,p)=>Array.from({length:p},(_,i)=>i).find(i=>mod(i*a,p)===1);
const reduced=V.slice(0,3).map(([a])=>mod(a*inv(12,11),11));
assert.deepEqual(reduced,[10,8,5]);assert.equal(mod(reduced.reduce((x,y)=>x*2*y,1),11),10);
for(const p of [5,7,13,17,53]){
 const sq=new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2,p)));
 const chi=Number(sq.has(33%p))*2-1;
 if([5,7,53].includes(p))assert.equal(chi,-1);
}
assert.equal(87-71,16);
console.log({compatibilityPolynomial:"-4 a^3(a+1)(a+2)",rationalOrbit:[-7,5,-1],quadraticOrbit:V,norms,collapseMod11:reduced});
