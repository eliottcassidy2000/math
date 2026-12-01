"use strict";
const assert=require("node:assert/strict");
const mod=(x,p)=>(x%p+p)%p;
const range=n=>Array.from({length:n},(_,i)=>i);
for(const [p,edges] of [[2,1],[3,3],[7,21],[11,55]]){
  assert.equal(p*(p-1)/2,edges);
  if(p===2)continue;
  const H=new Set(range(p).slice(1).map(x=>x*x%p));
  const key=(a,b)=>[Math.min(a,b),Math.max(a,b)].join(",");
  const orbit=new Set();
  for(const h of H)for(let a=0;a<p;a++)orbit.add(key(a,mod(a+h,p)));
  assert.equal(orbit.size,edges);
  if(p===11){
    const rows=range(p).map(a=>[...H].map(h=>key(mod(a-h,p),mod(a+h,p))));
    assert(rows.every(row=>row.length===5&&new Set(row).size===5));
    assert.equal(new Set(rows.flat()).size,55);
    assert(rows[1].includes("0,2"));
    for(let s=0;s<1<<11;s++){
      const v=range(11).filter(i=>s>>i&1),u=range(11).filter(i=>!(s>>i&1));
      if(!v.length||!u.length)continue;
      const d=(a,V)=>V.filter(b=>H.has(mod(b-a,11))).length;
      if(!v.every(a=>2*d(a,v)===v.length-1))continue;
      assert.notEqual(v.length,7);
      const k=u.length,m=v.length;
      const c=k*(k-1)*(k-2)/6-u.reduce((s,a)=>s+d(a,u)*(d(a,u)-1)/2,0);
      assert.equal(24*c,k*(k*k-1-3*m));
    }
  }
}
function inv(a){
  const cols=range(a),B=cols.flatMap(i=>cols.filter(j=>j-i>=2).map(j=>[i,j]));
  const tau=B.map(([i,j])=>B.findIndex(([k,l])=>k===a-1-j&&l===a-1-i));
  const s=tau.filter((j,i)=>i===j).length,m=B.length;
  const flip=(1<<m)-1;
  const apply=x=>tau.reduce((y,j,i)=>y|((x>>i&1)<<j),0);
  let blue=0,black=0;
  for(let x=0;x<=flip;x++){
    const y=x^flip;if(x>y)continue;
    const z=apply(x);
    assert.notEqual(z,y);
    if(z===x)blue++;else black++;
  }
  assert.equal(blue,2**((m+s)/2-1));assert.equal(black%2,0);
  return [blue,black];
}
assert.deepEqual(range(4).map(k=>inv(k+3)),[[1,0],[2,2],[8,24],[32,480]]);

// c swaps the two odd cycles of the ordered two-triangle join.
let tot=[0,0,0],fix=[0,0,0];
for(let a=-1;a<2;a++)for(let b=-1;b<2;b++){
  const k=+(a!==-1)+ +(b!==-1);tot[k]++;fix[k]+=+(a===b);
}
assert.deepEqual(tot,[1,4,4]);assert.deepEqual(fix,[1,0,2]);

const phiMul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d].map(x=>mod(x,11));
let u=[1,0];for(let i=0;i<10;i++)u=phiMul(u,[-1,1]);
assert.deepEqual(u,[1,0]); // -55 lift equals 1, evaluated at both roots.
const s=[-1,1].map(z=>mod(1+z,11)).sort((a,b)=>a-b);
assert.deepEqual(s,[0,2]);
console.log("Verified the pair flags, Paley nonnesting, metagraph orbit counts, and twisted half-pair control.");

