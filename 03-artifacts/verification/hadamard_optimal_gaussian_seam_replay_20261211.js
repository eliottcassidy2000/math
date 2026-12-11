// node hadamard_optimal_gaussian_seam_replay_20261211.js
const assert = require('node:assert/strict');
const slots = (n,k) => Array.from({length:n-1},(_,i)=>i+2).filter(d=>k%d>n%d);
const packet = (n,a,b) => {
  const A=slots(n,a), B=slots(n,b);
  return [A.filter(d=>!B.includes(d)),B.filter(d=>!A.includes(d))];
};
function cyclotomics(n){
  const P=[[]];
  for(let d=1;d<=n;d++){
    let f=Array(d+1).fill(0n); f[0]=-1n; f[d]=1n;
    for(let j=1;j<d;j++) if(d%j===0){
      const g=P[j], out=Array(f.length-g.length+1).fill(0n);
      for(let i=out.length-1;i>=0;i--){
        out[i]=f[i+g.length-1];
        for(let l=0;l<g.length;l++) f[i+l]-=out[i]*g[l];
      }
      assert(f.every(x=>x===0n)); f=out;
    }
    P.push(f);
  }
  return P;
}
const P=cyclotomics(78);
const times=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
const z3=f=>f.reduceRight(([a,b],c)=>[c-b,a-b],[0n,0n]);
const [A,B]=packet(78,1,9);
assert.deepEqual(A,[3]);
const [u,v]=B.map(d=>z3(P[d])).reduce(times,[1n,0n]);
assert.equal(u*u-u*v+v*v,10000n);
assert.equal(u%100n,0n);assert.equal(v%100n,0n);
for (let q=0n;q<100n;q++) for (const p of [2n,5n]) {
  assert.notEqual((q*q+q+1n)%p,0n);
}
const [U,V]=packet(26,4,13).map(row=>row.filter(d=>[2,6,18,54].includes(d)));
assert.deepEqual(U,[6]);assert.deepEqual(V,[2,18]);
console.log('Rank 78 quotient index 10000, no integer reads; rank 26 ramification fixture verified');