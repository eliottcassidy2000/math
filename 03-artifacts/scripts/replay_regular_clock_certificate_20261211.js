// node replay_regular_clock_certificate_20261211.js
const assert = require('node:assert/strict');
for (const n of [3,5,7]) {
  const r=(n-1)/2, arcs=[];
  for(let a=0;a<n;a++) for(let l=1;l<=r;l++) arcs.push([a,(a+l)%n,l]);
  let count=0;
  for(let mask=0;mask<(1<<arcs.length);mask++){
    const score=new Int8Array(n); let b=0,cost=0,d=0;
    for(let i=0;i<arcs.length;i++){
      const [a,z,l]=arcs[i], flip=(mask>>i)&1;
      score[flip?z:a]++;
      b += flip ? a<z : a>z;
      if (flip) {cost+=n-2*l;d++;}
    }
    if(!score.every(v=>v===r))continue;
    count++;
    const e=b-r*(r+1)/2,k=Math.floor(d/n),t=d-k*n;
    assert.equal(n*e,cost);
    assert.ok(n*e>=n*k*k+(2*k+1)*t);
  }
  console.log(n,count);
}