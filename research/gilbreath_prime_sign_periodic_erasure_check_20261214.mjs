// node gilbreath_prime_sign_periodic_erasure_check_20261214.mjs
import assert from "node:assert/strict";
let pairs=0, prefixes=0;
for (let n=1;n<=9;n++) for(let mask=0;mask<1<<n;mask++){
 const s=Array.from({length:n},(_,i)=>2*((mask>>i)&1)-1);
 const S=[0]; for(const a of s)S.push(S.at(-1)+a);
 for(let q=1;q<=n;q++){
  let optimum=n, bad=0, shift=0;
  for(let i=0;i<q;i++){let h=0,c=0;for(let j=i;j<n;j+=q){h+=s[j];c++} if(Math.abs(h)<c)bad++;}
  for(let i=0;i+q<n;i++)shift+=Number(s[i]!==s[i+q]);
  for(let w=0;w<1<<q;w++){
   const a=Array.from({length:q},(_,i)=>2*((w>>i)&1)-1);
   const W=[0]; for(const x of a)W.push(W.at(-1)+x);
   const mq=W[q], E=s.reduce((v,x,i)=>v+Number(x!==a[i%q]),0);
   assert(Math.abs(mq*n-q*S[n])<=q*(2*E+2*q));
   assert(Math.abs(mq)<=Math.abs(S[q])+2*E);
   for(let i=0;i<=n;i++) {
    const r=i%q;
    assert(Math.abs(q*S[i]-mq*i)<=6*E*q+q*Math.abs(S[r])+r*Math.abs(S[q]));
    prefixes++;
   }
   optimum=Math.min(optimum,E); pairs++;
  }
  assert(optimum<=Math.ceil(n/q)*bad); assert(bad<=shift);
 }
}
console.log({pairs,prefixes});
