# Width 26 retains the exact 3/16 Rule 30 gap share

The [full width-25 subset computation](https://github.com/eliottcassidy2000/math/blob/f6e8c154fcf8f751aed76f56c4a3ea3ccf2adeb3/research/hadamard-rule30-width25-exact-both-rates-and-critical-cycles.md) gives 16K−3m ≤ 91, where K counts three-zero gaps in m complete gaps. Deleting the outermost retained site projects width 26 to width 25 with a legal free exterior, so the same upper bound holds at width 26. Here is an explicit width-26 lower witness:
    
    gap word:           3424414134113411
    initial strip:     20161404
    114 exterior bits: 000000000000000000000000010000000001001000000110001000000100000000000000100010000000010000000000010000000000000000

The observation starts immediately after the sample containing the initial mark was processed. Thus each gap in this replay contributes its zeros and then its final mark. Each observed sample is followed by two updates, with center 0 then 1 and one independently prescribed exterior bit per update. The word has three three-zero gaps in sixteen complete gaps (57 sample intervals). After the word, the 26-bit strip and the phase return exactly, so repetition proves the asymptotic optimum **3/16** for the actual finite free-exterior strip, not only for a factor-relaxation graph. The 91 finite allowance is still sharp: the seven consecutive size-three gaps saturating the width-25 bound survive at width 26, as checked below. The explicit repeating witness gives an elapsed-share lower bound of 12/57=4/19, without asserting the elapsed optimum.

This is a conditional strip result. It neither constructs a single-impulse orbit with this history nor proves anything about alternation of its fixed center.

## Replay

```js
const w="3424414134113411", ext="000000000000000000000000010000000001001000000110001000000100000000000000100010000000010000000000010000000000000000";
const bits=[...w].flatMap(g=>[...Array(+g).fill(0),1]);
const H=2**25,M=2**26-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e?H:0))))&M;
const start=20161404;
let s=start;
for(let j=0;j<bits.length;j++){
 if((s&1)!==bits[j])throw Error("sample "+j);
 s=F(F(s,0,+ext[2*j]),1,+ext[2*j+1]);
}
if(s!==start||bits.length!==57||ext.length!==114||w.length!==16
 ||[...w].filter(g=>g==="3").length!==3)throw Error("return");

// Exact unrestricted scan of the finite saturating word.
function exact(start,stop,w=26){
 const word="3333333",bits=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);
 const N=2**w,H=N/2,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|e)))&M;
 let A=new Int32Array(N>>>5),B=new Int32Array(N>>>5);A.fill(-1);const out=[];
 for(let j=start;j<stop;j++){
  let n=0;B.fill(0);const parity=bits[j%bits.length]?0xaaaaaaaa:0x55555555;
  for(let i=0;i<A.length;i++){
   let u=A[i]&parity;
   while(u){
    const s=32*i+31-Math.clz32(u&-u),a=F(s,0,0),b=F(s,0,H);u&=u-1;
    let z=F(a,1,0),k=z>>>5,q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(a,1,H);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(b,1,0);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(b,1,H);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
   }
  }
  [A,B]=[B,A];out.push(n);if(!n)break;
 }
 return out;
}
if(exact(0,29,26).at(-1)<=0)throw Error("seven-gap strip");
```
