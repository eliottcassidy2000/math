// Replay: node MARKED-SQUAREFREE-NORMS.js [bound]
'use strict';
const assert = require('node:assert/strict');
const N = Number(process.argv[2] || 100000);
assert(Number.isSafeInteger(N) && N >= 100 && N <= 1000000);
const spf = new Int32Array(N+1), primes = [];
for (let n=2; n<=N; n++) if (!spf[n]) {
  primes.push(n);
  for (let j=n; j<=N; j+=n) if (!spf[j]) spf[j]=n;
}
function pow(a,e,p) {
  let v=1n; for (a=BigInt(a),e=BigInt(e),p=BigInt(p); e; e>>=1n,a=a*a%p)
    if (e&1n) v=v*a%p;
  return v;
}
const t=new Int8Array(N+1), det=new Int8Array(N+1);
for (const p of primes) if (p>=5) {
  det[p]=(p%3===1?1:-1);
  t[p]=(p%3===2?0:(pow(2,(p-1)/3,p)===1n?2:-1));
  assert.equal(t[p]**2,1+det[p]+t[p]);
}
const a = new Int32Array(N+1), c = new Int32Array(N+1), omega = new Int8Array(N+1),
      parity = new Int32Array(N+1), h = new Int32Array(N+1);
a[1]=c[1]=h[1]=parity[1]=1;
for(let n=2;n<=N;n++) {
  const p=spf[n]; let m=n/p,j=1;
  while(m%p===0){m/=p;j++;}
  if(j===1){
    c[n]=t[p]*c[m]; parity[n]=-t[p]*parity[m];
  }
  omega[n]=1+omega[m];
  let v=1,u=0;
  for(let k=1;k<=j;k++){const next=t[p]*v-det[p]*u;u=v;v=next;}
  a[n]=a[m]*v;
  if(p>=5&&j===2)h[n]=-(1+t[p])*h[m];
  if(p>=5&&j===3)h[n]=t[p]*det[p]*h[m];
}
const ah=new Int32Array(N+1), mark=new Int32Array(N+1), mirror=new Int32Array(N+1);
for(let m=1;m<=N;m++) {
 if(h[m])for(let n=m;n<=N;n+=m) ah[n]+=h[m]*a[n/m];
 if(c[m])for(const p of primes){
   if(p*m>N)break;
   if(m%p!==0) mark[p*m]+=t[p]*c[m];
 }
 if(parity[m])for(let n=m;n<=N;n+=m)mirror[n]+=parity[m]*c[n/m];
}
for(let n=1;n<=N;n++){
  assert.equal(ah[n]+0,c[n]+0);
  assert.equal(mark[n]+0,c[n]*omega[n]+0);
  // D_1 D_-1 has coefficients only on squares, and is multiplicative.
  const s=Math.floor(Math.sqrt(n));
  let test=0;
  if(s*s===n){
    test=1;let m=s;
    while(m>1){const p=spf[m];m/=p;if(m%p===0){test=0;break;}test*=-(t[p]**2);}
  }
  assert.equal(mirror[n]+0,test+0);
}
console.log({verifiedN:N,primeRows:primes.length-2, squarefreeTagged:c.filter(Boolean).length});
