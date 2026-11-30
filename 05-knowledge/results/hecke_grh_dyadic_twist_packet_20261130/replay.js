const assert=require('node:assert/strict');
function power(a,n,q) {
  let r=1n; a=BigInt(a); n=BigInt(n); q=BigInt(q);
  while(n){if(n&1n)r=r*a%q;a=a*a%q;n>>=1n;}return r;
}
let cases=0;
for (let X of [8,15,16,31,64,117]) for(let t=0;t<=6;t++){
  let Q=1;
  while(Q<=2**(t+1)*X)Q*=2;
  for(let n=1;n<=X;n+=2)for(let m=1;m<=X;m+=2){
    assert.equal(power(n,2**t,Q)===power(m,2**t,Q),n===m);cases++;
  }
}
assert(7*5**5<22*4**5); // ratio < 1/7
assert(16*6*22**2+7*4**5<6*22**3); // sum < 1
let x=1n,y=0n;
for(let k=1;k<=50;k++){
  [x,y]=[-7n*x-24n*y,24n*x-7n*y];
  assert(2n*x%5n!==0n);
  if(k===1)assert.equal(2n*x,-14n);
  if(k===2)assert.equal(2n*x,-1054n);
}
console.log('Exact dyadic collision checks: '+cases+'; Gaussian rational bounds and p=5 coefficients passed.');
