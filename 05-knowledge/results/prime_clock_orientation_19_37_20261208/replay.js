'use strict';
const assert=require('node:assert/strict');
function test(p,q,l){
  const power=[1];for(let i=1;i<p-1;i++)power.push(2*power.at(-1)%p);
  assert.equal(new Set(power).size,p-1);assert.equal(2*power.at(-1)%p,1);
  const D=new Set(power.filter((_,i)=>i%q<q/2)), d=(x)=>(x+p)%p;
  const s=(x)=>x===0?0:D.has(x)?1:-1;
  for(let a=1;a<p;a++){assert.equal(s(a),-s(p-a));assert.equal(s(a),s(a*power[q]%p));}
  for(let t=0;t<p-1;t++){
    const a=power[t],lambda=[...D].filter(b=>D.has(d(b+a))).length;
    assert.equal(lambda,l[t%2]);let g=0;
    for(let z=0;z<p;z++)g+=s(z)*s(d(z-a));
    assert.equal(g,4*l[t%2]-p+2);
  }
  return [...D].sort((a,b)=>a-b);
}
console.log(test(19,2,[4,4]),test(37,4,[7,10]));
