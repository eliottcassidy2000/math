"use strict";
const A=require("node:assert/strict");
const mod=(x,q)=>(x%q+q)%q;
const f=(s,b,j,q)=>mod(s*j+b,q);
for(const q of [5,55]){
 const rows=[];for(let s=1;s<q;s++)for(let b=0;b<q;b++)rows.push([s,b]);
 for(let a=0;a<5;a++)for(let b=a+1;b<5;b++){
  const P=new Set(rows.map(([s,t])=>f(s,t,a,q)+","+f(s,t,b,q)));
  A.equal(P.size,q*(q-1));
  for(let x=0;x<q;x++)for(let y=0;y<q;y++)A.equal(P.has(x+","+y),x!==y);
 }
 if(q===5){
  const key=([s,b])=>s+","+b;
  const edge=([s,b],[t,u])=>s===t&&(mod(u-b,q)===s||mod(u-b,q)===q-s);
  for(const p of rows){
   const N=rows.filter(r=>edge(p,r));
   A.equal(N.length,2);
   const [s,b]=p;
   const neg=([s,b])=>[q-s,mod(-b,q)];
   for(const r of rows) A.equal(edge(p,r),edge(neg(p),neg(r)));
   for(let j=0;j<5;j++){
    const banned=new Set([j,mod(j-2,5),mod(j+2,5)].map(k=>f(s,b,k,q)));
    A.deepEqual(N.map(([t,u])=>f(t,u,j,q)).sort(),[0,1,2,3,4].filter(a=>!banned.has(a)));
   }
   for(const r of rows)if(key(p)!==key(r)){
    const share=[0,1,2,3,4].some(j=>f(...p,j,q)===f(...r,j,q));
    const paths=Number(edge(p,r))+N.filter(z=>edge(z,r)).length;
    A.equal(paths,share?0:1);
   }
  }
 }
}
const options=[];
for(let s5=1;s5<=54;s5+=3)for(let s11=1;s11<=54;s11+=3)for(let s55=1;s55<=54;s55+=3){
 const orbits=2*s5+5*s11+20*s55;
 const tr=2*orbits;
 const f=(tr+447)/15;
 if(orbits<=54&&Number.isInteger(f)&&0<=f&&f<=63)options.push([s5,s11,s55,f,orbits]);
}
A.deepEqual(options,[[7,1,1,35,39],[7,4,1,37,54]]);
A.equal(options.every(row=>row.slice(0,3).some(x=>x%2!==0)),true);
console.log({verifiedArrays:[5,55],quotientOptions:options});
