# First three-cell dyadic jump on the actual singleton Rule 30 rim

Use the right-moving coordinate, R_j(t)=cell(t,t−j), and let s(T) be the first difference from the singleton row at time T. The first jump s(2T)−s(T)=3 occurs at T=2^20: s(T)=51 and s(2T)=54. The next two jump-three examples through T=2^24 occur at T=2^22 and T=2^24. Thus the earlier negative scans were finite, and the third post-return bit can genuinely decide a jump length on the orbit.

The exact addresses for free exponents k=0,...,25 are:

    1,3,4,6,7,9,15,16,24,25,27,29,34,36,37,39,41,43,48,49,51,54,55,58,60,63.

For T=2^20 the 60-bit rims at T and 2T are respectively 0xac8000000000001 and 0x340000000000001. The two endpoint marks at addresses 52,53 both vanish. The [third-rim packet](./rule30-third-rim-bit-six-bit-composable-packet.md) evaluated independently on the first phase gives output (0,0,1), confirming that this is a third-bit decision with no earlier bit already set. The [second-rim ordered parity](./gauss-rule30-second-jump-ordered-parity.md) alone cannot certify the exact length here, whereas all three output bits do. This has no consequence for the fixed stationary center.

The sheared map is triangular, so discarding bits 64 and higher cannot change any tested address. This uses the same finite-scope logic as the [no-consecutive-unit-jumps proof](./fermat-rule30-moving-edge-no-consecutive-unit-jumps.md); the numerical census is not an asymptotic bound.

```js
const want=[1,3,4,6,7,9,15,16,24,25,27,29,34,36,37,39,41,43,48,49,51,54,55,58,60,63];
let a=1,b=0,k=0;
for(let t=1;t<=2**25;t++){
 const A=a,B=b;
 a=A^((A<<1)|(A<<2));
 b=B^(((B<<1)|(A>>>31))|((B<<2)|(A>>>30)));
 if(t===2**k){
  const x=a^1, y=x||b;
  if(!y || (x?0:32)+31-Math.clz32(y&-y)!==want[k++])throw Error(t);
 }
}
const T=2**20,M=(1n<<60n)-1n, tape=new Uint8Array(T);
const step=s=>(s^((s<<1n)|(s<<2n)))&M;
let s=1n;
for(let t=0;t<T;t++){tape[t]=Number(s>>50n&15n);s=step(s);}
if(s!==0xac8000000000001n)throw Error("T");
const Z=Number(s>>52n&1n), W=Number(s>>53n&1n);
let z=Z,w=W,v=0;
for(const x of tape){
 const B=x&1,C=x>>1&1,D=x>>2&1,E=x>>3&1;
 v^=(w&(1^D))^(z&(1^E))^(w&z);w^=1^D^(z&C);z^=1^B;s=step(s);
}
if(s!==0x340000000000001n||(z^Z)||(w^W)||v!==1)throw Error("2T");
```
