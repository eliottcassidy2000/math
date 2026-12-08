'use strict';
const assert = require('node:assert/strict');
const tri = n => n*(n+1)/2;
const tet = x => (x*x*x-x)/6;
const oct = x => (2*x*x*x+x)/3;
const sum = xs => xs.reduce((a,b)=>a+b,0);
for (let m=1;m<=50;m++) for(let t=0;t<=m;t++) {
  const M=2*m+1;
  assert.equal(tet(m-t)+tet(m+1+t)-tet(m)-tet(m+1),M*tri(t));
  assert.equal(oct(m-t)+oct(m+1+t)-oct(m)-oct(m+1),4*M*tri(t));
}
for(const M of [3,9,27,81,243]) {
 const image=new Set(Array.from({length:4*M},(_,u)=>oct(3*u)%(4*M)));
 assert.equal(image.size,4*M);
}
const offsets=[-9,-5,-1,7,8];
assert.equal(sum(offsets),0);
assert.equal(sum(offsets.map(x=>x**3)),0);
assert.equal(sum(offsets.map(x=>x*x)),220);
for(let k=1;k<=50;k++) {
 const M=9*k+1;
 assert.equal(sum(offsets.map(x=>tet(M+k*x))),5*tet(M)+110*M*k*k);
}
const F=2**32+1;
const pairs=[];
for(let a=1;a*a<F/2;a++) { const b=Math.floor(Math.sqrt(F-a*a)); if(a*a+b*b===F)pairs.push([a,b]); }
assert.deepEqual(pairs,[[1,65536],[20449,62264]]);
assert.equal(F,641*6700417);
for(const [a,b] of pairs) assert.equal((BigInt(a)**2n+BigInt(b)**2n)%BigInt(F),0n);
const spherical=[],flat=[];
for(let p=3;p<=15;p++)for(let q=3;q<=15;q++){
 const k=(p-2)*(q-2);
 if(k<4)spherical.push([p,q]); else if(k===4)flat.push([p,q]);
}
assert.deepEqual(spherical,[[3,3],[3,4],[3,5],[4,3],[5,3]]);
assert.deepEqual(flat,[[3,6],[4,4],[6,3]]);
let mixed=0,marked=0;
for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++) {
 const sign=(-1)**(3-a-b-c);
 mixed += sign*(a*b*c+(1-a)*(1-b)*(1-c)); marked+=sign*a*b*c;
}
assert.equal(mixed,0); assert.equal(marked,1);
console.log('Verified wedge, curvature, centered repairs and marked triangle identities.');
