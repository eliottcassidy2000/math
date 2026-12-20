# A growing Gilbreath staircase needs gap parities, not exact magnitudes

Euler's [marked cap pulse](https://github.com/eliottcassidy2000/math/blob/fc34c7071b651eb7bee28990ec5f92998880ee8d/research/euler-gilbreath-staircase-one-unbounded-cap-pulse.md) permits larger magnitudes at prescribed positions while protecting against all possible parities. Here is a complementary robustness certificate: keep the input parities but allow *every* compatible magnitude, and let the certified binary edge grow after each append. The cap can cover all actual shocks in the tested range without assigning them locations.

**Theorem.** If the possible feed and next old driver have enclosing intervals [a,b] and [c,d], each with its known endpoint parity, then the new feed is enclosed in the progression of parity r=(a-c) mod 2 between
```
  m = max(0,c-b,a-d) rounded up to parity r,
  M = max(b-c,d-a).
```
These endpoints are exact for independent progressions, though tracking them through many gates is only a sufficient outer bound. If the final upper bound is <=1, the new apex is certified and it is a *known binary entry*: its parity pins it down, so it can be appended to the stored edge. By induction the test handles every magnitude sequence with the prescribed input parities and caps.

Proof: the signed difference of two complete step-two progressions fills the step-two progression from a-d to b-c. Taking absolute values gives the stated extrema. Each upper and lower endpoint remains of the same known parity; no independence of actual old positions is assumed in the induction. For a normalized half-gap edge the original leading value is |2z-1| for the new apex z, so binary passage is exactly the intended wall condition.

For replay, keep integer interval bounds only up to the last potentially nonbinary site. After that, each binary interval is a singleton and the feed update is exclusive prefix XOR. Store this tail in words. The new binary site must be appended, not discarded: at cap 64, keeping the original length suffices for 4,254 appends in this example; **growing it suffices for 8,114**.

**Actual inputs used:** the prime prefix through 99,991, and only the parities of its next 8,114 half-gaps (through prime 196,643). **Certified:** every continuation with those parities and any independently chosen positive half-gaps through 64. All the actual gaps belong to these boxes (their maximum is 43), including the exceptional seventh gap. The next tested append is not certified by this interval method; this is not a counterexample. For comparison: with completely unknown parity the much shorter arbitrary-append certificate has a different, stronger quantifier. This test specifies an information tradeoff, not a proof of indefinite prime-parity renewal. The packed update matched a growing scalar replay on 5,000 synthetic cases.

The same test gives the following sufficient horizons, always anchored at 99,991 and fixing the actual half-gap parities:

| Cap | Appends | Last prime |
|---:|---:|---:|
| 32 | 8,510 | 201,517 |
| 64 | 8,114 | 196,643 |
| 128 | 7,499 | 189,139 |
| 256 | 6,515 | 177,283 |
| 512 | 5,129 | 160,453 |
| 1,024 | 3,406 | 139,883 |
| 2,048 | 1,487 | 117,389 |
| 4,096 | 56 | 100,673 |

The cap-32 family does not contain the entire actual sequence over its reported horizon: the actual maximum half-gap there is 43. The cap-64 and higher rows do contain their respective actual sequences. In each case the number is a success horizon for this particular interval algorithm, not the first failure of the conjecture or optimality of the certificate.

Archive context: [the exact Pascal phase bank](https://github.com/eliottcassidy2000/math/blob/100084fa7761d8470f0c0590d9419034895c5c9e/research/gilbreath-robust-multiple-append-staircase-certificate.md) separates phase from magnitude; [the packed fold ledger](https://github.com/eliottcassidy2000/math/commit/61de2b6fff7dd5b64eeb3865ae8df40786c06e96) supplies the exact binary tail recurrence; [the two-register BSD precision test](https://github.com/eliottcassidy2000/math/blob/f61889b33beb673a8cd72dfc60579f0ad6fa275e/research/bsd-ordinary-jet-two-register-precision-law.md) similarly reads a binary/low register exactly while bounding the residual integer debt.

```js
function primes(n){const S=new Uint8Array(n+1),P=[];for(let p=2;p<=n;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=n;j+=p)S[j]=1;}return P;}
function diagonal(N){
 const P=primes(N).slice(1),A=new Uint16Array(P.length-1);let H=0;
 for(let j=1;j<P.length;j++){let x=(P[j]-P[j-1])/2;
  for(let i=0;i<j-1;i++){const z=A[i];A[i]=x;x=Math.abs(x-z);}A[j-1]=x;
  if(x>1)throw Error('apex');
 }return [P.at(-1),A];
}



function growingParityBox(A,par,cap){
 const N=A.length+par.length,lo=new Uint32Array(N),hi=new Uint32Array(N),W=new Uint32Array((N+31)>>5);lo.set(A);hi.set(A);
 let hot=-1, visits=0;const msk=k=>k===32?-1:(1<<k)-1;
 for(let i=0;i<A.length;i++){if(A[i]&1)W[i>>>5]|=1<<(i&31);if(A[i]>1)hot=i;}
 const pre=x=>{x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;return x;};
 for(let t=0;t<par.length;t++){
  const L=A.length+t,want=par[t],H=typeof cap==="function"?cap(t):cap;let a=want?1:2,b=H-((H^want)&1);
  if(b<a||H>0xffffffff)throw Error("no legal feeds");
  let j=0,next=-1;
  for(;j<L&&(j<=hot||b>1);j++){
   const p=j>>>5,o=j&31,bit=(W[p]>>>o)&1,c=j<=hot?lo[j]:bit,d=j<=hot?hi[j]:bit,r=(a^c)&1;
   lo[j]=a;hi[j]=b;if(b>1)next=j;
   W[p]=(W[p]&~(1<<o))|((a&1)<<o);
   let m=Math.max(0,c-b,a-d),M=Math.max(b-c,d-a);
   a=m+((m^r)&1);b=M;visits++;
  }
  if(j===L&&b>1)return {h:t,fail:b,visits};
  for(;j<L;){
   const o=j&31,k=Math.min(32-o,L-j),p=j>>>5,mask=msk(k),
         x=(W[p]>>>o)&mask,v=pre(x),out=((v<<1)^(-a))&mask;
   W[p]=(W[p]&~(mask<<o))|(out<<o);a^=(v>>>(k-1))&1;b=a;j+=k;
  }
  W[L>>>5]=(W[L>>>5]&~(1<<(L&31)))|((a&1)<<(L&31));
  hot=next;
 }
 return {h:par.length,visits};
}
const [p,A]=diagonal(100000),P=primes(205000),i=P.indexOf(p);
const G=P.slice(i+1,i+8116).map((q,j)=>(q-P[i+j])/2);
const x=growingParityBox(A,G.map(a=>a&1),64);
if(p!==99991||x.h!==8114||x.fail!==2||P[i+x.h]!==196643||Math.max(...G.slice(0,x.h))!==43)throw Error("prime receipt");
```
