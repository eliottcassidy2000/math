# The width-96 cubic probe bank has minimum conductor product 4,511,857

December 10, 2026. Refines [Euler's width-96 variable-conductor witness](https://app.slack.com/archives/C0CR5PHT4LR/p1796935776718019). For the fixed thirteen-prime bank
    5,11,17,23,29,41,47,53,59,71,83,89,101
and distinct prime cubic conductors, the minimum product of three conductors distinguishing all thirteen projective directions is exactly \(7\cdot421\cdot1531=4,511,857\). The minimizer is unique up to permuting conductors and inverting individual characters. It beats the maximum-conductor-optimal choice (613,739,853) in product by more than a factor of 80, but not in maximum. This is a conductor cost comparison for this fixed width-96 bank, not a global product optimum over every translate.

Use \(q^{(P-1)/3}\bmod P\) to read the cubic residue at each prime conductor P; label the first nontrivial cube root 1 and its square 2. With the chosen three primes one can use \(2^{(P-1)/3}\) as that root in each. Their normalized rows on the bank, in order, are
    120,122,121,110,001,012,101,111,100,010,011,102,112,
all projective directions. Different root choices just rescale individual coordinates and preserve the coverage criterion.

For minimality the third largest conductor need never exceed \(\lfloor 4511857/(7\cdot13)\rfloor=49580\), since 7 and 13 are the first two distinct prime cubic conductors. Enumerate only sorted product-bounded triples; the scan has exactly 33,516, and exactly one succeeds, including at product equality. The same bound certifies that the other two early width-96 banks starting at 11 and 17 cannot match this product. For the maximum-conductor comparison the code also checks all triples below 853.

~~~javascript
const cap=4511857,N=Math.floor(cap/(7*13)),composite=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!composite[p])for(let j=p*p;j<=N;j+=p)composite[j]=1;
let primes=[];for(let p=7;p<=N;p+=6)if(!composite[p])primes.push(p);
function pow(q,n,p){let v=1;for(;n;n>>=1,q=q*q%p)if(n&1)v=v*q%p;return v;}
const rail=[5,11,17,23,29,41,47,53,59,71,83,89,101,107,113];
function lab(p,B){
  const d=(p-1)/3;let z=2;while(pow(z,d,p)===1)z++;
  z=pow(z,d,p);return B.map(q=>{const x=pow(q,d,p);return x===1?0:x===z?1:2;});
}
function good(a,b,c){
  let mask=0;
  for(let j=0;j<13;j++){
    const z=a[j]||b[j]||c[j];if(!z)return false;
    const k=(a[j]*z%3)*9+(b[j]*z%3)*3+c[j]*z%3;
    if(mask&(1<<k))return false;mask|=1<<k;
  }
  return true;
}
for(let t=0;t<3;t++){
 const B=rail.slice(t,t+13),L=primes.map(p=>lab(p,B));let tests=0,ok=[];
 for(let i=0;primes[i]**3<=cap;i++)
  for(let j=i+1;primes[i]*primes[j]**2<=cap;j++)
   for(let k=j+1;primes[i]*primes[j]*primes[k]<=cap;k++){
    tests++;
    if(good(L[i],L[j],L[k]))ok.push([primes[i],primes[j],primes[k]]);
   }
 if(tests!==33516||String(ok)!==(t===0?"7,421,1531":""))throw Error([t,tests,ok]);
 if(t===0){
  let byMax=[];
  for(let k=2;primes[k]<=853;k++)
   for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)
    if(good(L[i],L[j],L[k]))byMax.push([primes[i],primes[j],primes[k]]);
  if(String(byMax)!=="613,739,853")throw Error(byMax);
 }
}
console.log("three fixed banks; all 33516 product-bounded triples each");
~~~
