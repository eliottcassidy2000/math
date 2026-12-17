# Two fixed-ascent dyadic guards on one suffix force exactly 01011

This is a common-suffix test, not a claim that the two different branches must have a common suffix. Use the [landing-4/5 scanner](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md), its two adjacent landing parameters, and the [normalized suffix decoder](https://github.com/eliottcassidy2000/math/blob/6b0375e91f18899c8d9cbf954df06c87e8ad92c9/research/collatz-width83-prefix-free-dyadic-suffix-library.md).

For a suffix of length at least 20, its normalized carry y (start at zero, update by 2y or (2y−1)/3) removes the incoming carry from both dyadic gates. Landing 4 requests y−7 or y−7+27·2^17 to be square mod 2^20; landing 5 requests y−10 or y−10+81·2^16 to be square mod 2^19. If the **same suffix** is used, its y is identical on both landings. Modulo 8 the two reads differ by 3 and the only possible square pair is (4,1). Therefore the second gate is automatic once the first passes and y≡3 mod 8. The first value then has exact valuation two, so its square condition is just y−7≡4 mod 32. Both allowed additions preserve all these residues, hence the combined gate is exactly y≡11 mod 32.

The last five moves alone give y mod 32. Inverting from 11 yields the unique suffix **01011** by parity at each inverse step (bits listed in traversal order). For a shared length-s suffix (s≥5) there are exactly 2^(s−5) possibilities; with j prescribed odd moves the count is C(s−5,j−3). In particular length 20 gives 32,768 words, or 6,435 at ten odds. For 5≤s<20 the full incoming carry need not vanish, but it does vanish mod 32 at each landing. The joint condition is still sufficient: valuation-two squares are determined at mod 32 and unit squares at mod 8. This is Lagrange's sharper starting depth, established in the seminar. No independent prime, exponent phase, or global Collatz claim is made.

```js
const M=1<<20;
const S=new Uint8Array(M);
for(let i=0;i<M;i++)S[Math.imul(i,i)&(M-1)]=1;
let n=0,j10=0;
for(let y=0;y<M;y++){
  const A=S[(y-7)&(M-1)]||S[(y-7+(27<<17))&(M-1)];
  const B=S[(y-10)&((M>>1)-1)]||S[(y-10+(81<<16))&((M>>1)-1)];
  if(Boolean(A&&B)!==((y&31)===11))throw Error('common dyadic seam');
  if(!A||!B)continue;
  let z=y,w='',j=0;
  for(let i=20;i>0;i--){
    const b=z&1;j+=b;w=b+w;
    z=(b?(3*z+1)>>1:z>>1)&((1<<(i-1))-1);
  }
  if(!w.endsWith('01011'))throw Error('inverse decoder');
  n++;j10+=j===10;
}
if(n!==32768||j10!==6435)throw Error('suffix counts');
```
