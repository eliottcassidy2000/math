const assert=require("node:assert/strict");
for(let q=3;q<=100;q++){
  const d=q*(q-1), N=q*q+q-1, B=2*d-3;
  for(let s=2;s<=Math.floor(N/2);s++)assert(s*(d-s+1)>B);
  if(q>=4)assert(q*q*(q*q-1)/2-Math.floor(N*N/4)>B);
}
const E=[];
for(let i=0;i<11;i++)for(let j=i+1;j<11;j++)if(i<9&&(j>=9||(i%3!==j%3&&Math.floor(i/3)!==Math.floor(j/3))))E.push([i,j]);
assert.equal(E.length,36);
let max=0;
for(let s=0;s<1024;s++) max=Math.max(max,E.reduce((n,[i,j])=>n+(((s>>i)^(s>>j))&1),0));
assert.equal(max,24);
const P=[];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
  const w=[i,j,k], pivot=w.find(x=>x);
  if(pivot===1)P.push(w);
}
assert.equal(P.length,13);
const dot=(a,b)=>a.reduce((v,x,i)=>v+x*b[i],0)%3;
const L=P[0], on=P.map((p,i)=>dot(L,p)===0?i:-1).filter(i=>i>=0);
const triangles=[];
for(let i=0;i<13;i++)for(let j=i+1;j<13;j++)for(let k=j+1;k<13;k++)
  if(!P.some(l=>[i,j,k].every(u=>dot(l,P[u])===0)))triangles.push([i,j,k]);
assert.equal(triangles.length,234);
const count=f=>triangles.filter(t=>{const w=t.filter(i=>on.includes(i));return w.length===2&&f(w);}).length;
assert.equal(count(w=>on.slice(0,2).every(i=>w.includes(i))),9);
assert.equal(count(w=>w.every(i=>on.slice(0,2).includes(i))||w.every(i=>on.slice(2).includes(i))),18);
console.log("Order three: comparison max cut 24; 234 reports; single abstract pair has weight 9; balanced physical line has weight 18.");
