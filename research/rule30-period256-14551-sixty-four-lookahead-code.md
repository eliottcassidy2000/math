# A 660-bit decoding certificate for the 14,551-column Rule 30 witness

Start with the [period-256 physical lower-bound witness](https://github.com/eliottcassidy2000/math/blob/c16c3a69485d8e3d951b6a1cad83c79a14be6e82/research/rule30-period256-14551-physical-lower-bound-and-forced-bit-code.md). Its one-step parity gate stored 8,229 bits, plus the length. By testing whether either child can survive the next **64** columns, the same fixed alternating-phase word needs **660 stored bits**, plus the length. Ten steps need 2,427 bits and twenty need 1,500. These are certificate lengths for this decoder, not lower bounds on all descriptions or all witnesses.

At each valid pair of columns integrate the cyclic difference equation. For each complementary child, test existence of a continuation of length min(64, remaining requested length), independently. Delete the next initial bit precisely when one side fails this test. The actual remaining witness always keeps one child live, so when only one child passes the test no stored bit is needed. The decoder repeats exactly these tests and consumes a bit only when both pass. This is a finite lookahead search, not a claim that any locally live choices can be combined freely. It preserves the same physical witness, not just its rotation orbit.

The following self-contained decoder returns the 14,551 post-defect bits with the first alternating phase fixed. Prepend 111 for the known physical seed. The decoded word was compared directly with the [original physical seed](https://github.com/eliottcassidy2000/math/blob/2f3b6757e3e965a6cbc7bd3a1b96f237c4133dbc/research/rule30-period256-14551-witness.txt).

```js
function decode(bits,N,L){
 const P=256n,M=(1n<<P)-1n;
 function step(a,b){let f=a|b;for(let k=1n;k<P;k<<=1n)f^=f<<k;return f & (1n<<(P-1n)) ? null : (f<<1n)&M;}
 function live(a,b,k){if(!k)return true;const c=step(a,b);return c!==null&&(live(b,c,k-1)||live(b,c^M,k-1));}
 let a=M/3n,b=a,pos=0,out="";
 for(let i=0;i<N;i++){
  const c=step(a,b);if(c===null)throw Error(i);
  const k=Math.min(L,N-i-1), one=live(b,c,k), two=live(b,c^M,k);
  if(!one&&!two)throw Error("invalid code at "+i);
  const bit=one&&two?bits[pos++]:one?"0":"1";
  if(bit!=="0"&&bit!=="1")throw Error("truncated code");
  out+=bit; a=b;b=bit==="0"?c:c^M;
 }
 if(pos!==bits.length)throw Error("unused code bits");
 return out;
}
const bitstream="001001101001101101000000001010011000100100010000111111111001001101110011010000001111011101011110010101100111011000001000001011110101011010000000010110110110010100001001110111110100001111111111111010101010100001101011011010101000001100001100101101000000000010101010111001010010110011010110101111000101101101100010110011111110010111011110110110010111101000011111101100010111111011001011001111110110000001010111001110101001111110001110010101101000110111111010010101101101101001010010101111111110100011011010011111011110101100001001000011111100001111100011110001010011100010001011100001010100110001001010001000011011001010111111001100110001001110101111111101100001";
if(bitstream.length!==660)throw Error("wrong code length");
const witness="111"+decode(bitstream,14551,64);
for(const bit of ["0","1"]){
 const v=Uint8Array.from(witness+bit,Number),u=v.slice();
 for(let t=1;t<=512;t++){
  for(let j=u.length-1;j>=1;j--)u[j]^=u[j-1]|(j>=2?u[j-2]:0);
  const f=u.findIndex((z,j)=>z!==v[j]);
  if((t===128&&f!==1876)||(t===256&&f!==14554)||(t===512&&f!==-1))throw Error(t);
 }
}
```
