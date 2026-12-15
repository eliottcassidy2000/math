const assert=require('node:assert/strict');
const irr=[0,3,7,11,19,37];
for(let m=1;m<=5;m++){
 const q=1<<m;
 const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&q)x^=irr[m];}return z;};
 const vals=Array.from({length:q},(_,i)=>i),norm=(x,y,a)=>mul(x,x)^mul(x,y)^mul(a,mul(y,y));
 const a=vals.find(a=>vals.every(t=>norm(t,1,a)!==0)); assert.notEqual(a,undefined);
 const dots=(h,p)=>h.reduce((s,x,i)=>s^mul(x,p[i]),0);
 const projective=vals.flatMap(x=>vals.map(y=>[1,x,y])).concat(vals.map(z=>[0,1,z]),[[0,0,1]]);
 for(let d=1;d<=q;d*=2){
  const A=vals.flatMap(x=>vals.filter(y=>norm(x,y,a)<d).map(y=>[x,y,1]));
  assert.equal(A.length,(d-1)*q+d);
  const counts=projective.map(h=>A.filter(p=>dots(h,p)===0).length);
  assert(counts.every(k=>k===0||k===d));
 }
 if(q===4){
  const A=projective.filter(p=>p.filter(Boolean).length===2),counts=projective.map(h=>A.filter(p=>dots(h,p)===0).length);
  assert.equal(A.length,9);assert(counts.every(k=>k===1||k===3));
  assert.equal(projective.length-A.length,12);
 }
 console.log({q,doublingLoads:m+1});
}
