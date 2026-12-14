'use strict';
const assert = require('node:assert/strict');
let checks=0;
for (const p of [3,5,7,11]) for(let j=1;p**j<=150;j++){
  const N=p**j, squares=new Set();
  for(let a=1;a<N;a++) if(a%p) squares.add(a*a%N);
  const val=(n)=>{ if(!n)return j; let k=0;while(n%p===0){k++;n/=p;}return k; };
  for(let m=1;m<N;m++) {
    const allowed=[...squares].filter(s=>(s-1)*m%N===0);
    for(let c=0;c<N;c++){
      const stride=p**Math.min(j,j-val(m)+val(c));
      const orbit=new Set(allowed.map(s=>s*c%N));
      assert.equal(orbit.size,N/stride);
      for(const d of orbit) assert.equal((d-c)%stride===0,true);
      checks++;
    }
  }
}
console.log(checks+' finite wild orbits match the sharp precision rule');
