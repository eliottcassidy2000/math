# A 348-bit hybrid certificate for the 14,771-column period-256 seed

Combine the [seven-bit precursor rank](https://github.com/eliottcassidy2000/math/blob/4b1c14596333f4c9c59c84dacc4592281fe2a9b2/research/rule30-period256-14771-1850-band-optimum-and-rank-code.md) with the [64-column bounded-lookahead code](https://github.com/eliottcassidy2000/math/blob/0dea67d947fe7dbf15868d92cfae99e34df5c591/research/rule30-period256-14551-sixty-four-lookahead-code.md). Given the lengths, seven bits select precursor rank 11 and **341 stored branch bits** recover the whole remaining physical word. The doubling phase is canonical and needs no bit. A plain 64-lookahead code for this record uses 677 bits. The eight-bit fully enumerative code is shorter, but it has to solve the 52,787,917-node optimum problem on the chosen precursor; the hybrid decoder does not search for any maximum.

The independently replayed hybrid output agrees bit for bit with the [physical record seed](https://github.com/eliottcassidy2000/math/blob/625c20ec464451cc3f0bdebafae258a1a184dcdb/research/rule30-period256-14771-witness.txt). A physical replay is included. These are payload lengths in the declared decoder model, not an unrestricted minimum description claim.

```js
/* Shannon's full-prefix phase quotient for the P=128 gate; exact
 * P=256 continuation enumeration for terminal prefixes of length >=1900.
 * No tail cap is used. Local moving-edge row evolution checks each maximum.
 */
function exact(P) {
 const n=BigInt(P), mask=(1n<<n)-1n, a=mask/3n, path=[];
 let TT=[];let count=0, depth=-1, ties=0, terminal=0, witness="", per={};
 function walk(a,b,p,d) {
   ++count; per[p]=(per[p]??0)+1;
   if(d>depth){depth=d;ties=0;witness=path.slice(0,d).join("");}
   if(d===depth)++ties;
   let f=a|b;
   for(let s=1n;s<n;s<<=1n) f^=f<<s;
   f&=mask;
   if(f>>(n-1n)){++terminal;if(d===1873)TT.push(path.slice(0,d).join(''));return;}
   const c=(f<<1n)&mask;
   const doubles=p<n&&((c^(c>>p))&(mask>>p))!==0n;
   path[d]=0;walk(b,c,doubles?2n*p:p,d+1);
   if(!doubles){path[d]=1;walk(b,c^mask,p,d+1);}
 }
 walk(a,a,2n,0);
 return TT;
}


function decode(bits,N,L,prefix){
 const P=256n,M=(1n<<P)-1n;
 function step(a,b){let f=a|b;for(let k=1n;k<P;k<<=1n)f^=f<<k;return f & (1n<<(P-1n)) ? null : (f<<1n)&M;}
 function live(a,b,k){if(!k)return true;const c=step(a,b);return c!==null&&(live(b,c,k-1)||live(b,c^M,k-1));}
 let a=M/3n,b=a,pos=0,out="";
 for(let i=0;i<N;i++){
  const c=step(a,b);if(c===null)throw Error(i);
  const k=Math.min(L,N-i-1), one=live(b,c,k), two=live(b,c^M,k);
  if(!one&&!two)throw Error("invalid code at "+i);
  const bit=i<prefix.length?prefix[i]:one&&two?bits[pos++]:one?"0":"1"; if(bit==="0"&&!one||bit==="1"&&!two)throw Error("prefix viability");
  if(bit!=="0"&&bit!=="1")throw Error("truncated code");
  out+=bit; a=b;b=bit==="0"?c:c^M;
 }
 if(pos!==bits.length)throw Error("unused code bits");
 return out;
}
const starts=exact(128);
if(starts.length!==91)throw Error("precursor census");
const tail="11011001011110100001111110110001011111101100101100111111011000000101011100111010100111111000111001010110100011011111101001010110110110100101001010111111111010001101101001111101111010110000100100001111110000111110001111000101001110001000101110000101010011000100101000100001101100101011111100110011000100111011100110001011000100101010111011010";
if(tail.length!==341)throw Error("tail");
const witness="111"+decode(tail,14771,64,starts[11]+"0");
for(const bit of ["0","1"]){
 const init=Uint8Array.from(witness+bit,Number),v=init.slice();
 for(let t=1;t<=512;t++){
  for(let j=v.length-1;j>=1;j--)v[j]^=v[j-1]|(j>=2?v[j-2]:0);
  const f=v.findIndex((z,j)=>z!==init[j]);
  if((t===128&&f!==1876)||(t===256&&f!==14774)||(t===512&&f!==-1))throw Error(t);
 }
}
```
