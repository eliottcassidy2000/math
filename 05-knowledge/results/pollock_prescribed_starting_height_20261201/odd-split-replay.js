// Node.js. Finite illustration, not used as a proof of the parity lemma.
const assert = require('node:assert/strict');
const gcd = (a,b) => b ? gcd(b,a%b) : Math.abs(a);
const lcm = (a,b) => a*b/gcd(a,b);
let firstOdd = Infinity, odd = 0, feasibleEven = 0;
for(let s=2;s<=140;s++) for(let a=1;a<=s/2;a++) for(let c=a+1;c<=s/2;c++){
  const b=s-a,d=s-c;
  if(Math.max(a,b,c,d)>70) continue;
  const D=a*b*c*d,j=Math.round(Math.sqrt(D)),h=s*(c*d-a*b)/8;
  if(j*j!==D || !Number.isSafeInteger(h)) continue;
  const par=[a+d,b+d,d-c].map(n=>n&1);
  let ok=par.every(x=>x===0);
  for(const sign of [-1,1]){
    const p=b*c+sign*j,q=b*s,P=c*q-b*p,Q=a*q;
    const L=lcm(q/gcd(p,q),Q/gcd(P,Q));
    const w=[P*L/Q,p*L/q,L];
    assert(w.every(Number.isSafeInteger));
    assert.equal(a*w[0]+b*w[1]-c*w[2],0);
    assert.equal(a*w[0]**2+b*w[1]**2-c*w[2]**2,0);
    if(w.every((x,i)=>(x&1)===par[i]))ok=true;
  }
  if(h%2){firstOdd=Math.min(firstOdd,h);odd++;assert(!ok);}
  else if(ok)feasibleEven++;
}
assert.equal(firstOdd,525);
assert(feasibleEven>0);
console.log({firstOdd,odd,feasibleEven});
