# The hidden-time Selfridge address problem: twelve probes and one unavoidable bit

Begin with the atlas's [arithmetic aliases](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/selfridge-rule90-arithmetic-aliases-and-sidecars.md), [one-cell recurrence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-cell-circulant-recurrence-and-rule90-readout.md), and [valid-address decoder](https://github.com/eliottcassidy2000/math/commit/b104f1d3b22b855f8dbff5e5958fbc3eb5b19c18). Extend [the eight-query result with known time](https://github.com/eliottcassidy2000/math/commit/665cc1629b24985edf2d4b06e858978416b6f72d) by hiding the elapsed time. The input is still promised to be one of the 144 valid Selfridge-bank XOR masks; there is no claim about arbitrary residue classes.

## Output classification with an unknown elapsed time

Write W for the 144 valid XOR masks on the 36 sites and T for Rule 90. The complete family of snapshots at all elapsed times is the **disjoint** union of 16 families T^t W, 0≤t≤15, each with 144 words. At a stable time t≥2, the full snapshot identifies t modulo 14 and a normalized initial mask. It cannot distinguish two possibilities for the actual initial mask: the normalized one and its spatial translate by 18. They are always different. Time 0 and time 1 are each recognized separately and the mask is then unique.

The finite test verifies all 2,304 words at times 0 through 15 are distinct. On the ring of length 36, using X for one spatial shift, T^16=X^18 T²; this follows from T^16=X^16+X^(−16). Thus beyond the transient T^(t+14)=X^18 T^t. The initial family is closed under a simultaneous translation of seven address marks. The distinctness and exact period of the initial words are known in the [address atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/88ac100bc7212434b8ce4920248e510f6b4dab97); the 18-translation cannot fix one of them. For an actual signed address this shift multiplies its multiplier class by 2^(−18)≡2^18 modulo P=3·5·7·13·19·37·73=70,050,435. In particular **78,557 and 68,468,753** give indistinguishable full snapshots with elapsed times differing by 14 in the stable region. Both are valid, not a valid/invalid collision. One bit about the actual time—whether its stable residue modulo 28 lies in the first or second block of 14—or one bit of side information indicating whether the multiplier residue mod 5 is in {1,2} versus {3,4}, resolves the ambiguity, since the shift acts by negation modulo 5.

## Raw-bit costs and an error distinction

**Exactly 12 adaptive raw position queries** recover the normalized snapshot class (jointly time phase and normalized mask). Eleven cannot distinguish 2,304 equipossible classes; the replay verifies a single deterministic decision tree: greedily use the most balanced admissible coordinate, breaking ties by coordinate index, and require both children to stay within remaining binary capacity. No assumption of a free choice of linear read. With the extra side bit described above, this identifies the actual mask; counting 4,320 phase-and-mask cases modulo 28 shows 13 total bits are necessary if the full transient-or-elapsed-phase pair modulo 28 is requested.

The **minimum distance between distinct time families is six** (the minimum over all snapshots is only two). With the full 36-bit snapshot, the transient-or-phase label can tolerate two unknown wrong bits; three can be ambiguous. The initial normalized mask need not tolerate even one wrong bit. Accuracy requirements therefore differ for the clock and the encoded object. This sharpens rather than contradicts the known-time eight-query decoder; neither classifies whether an arbitrary multiplier covers.

## Exact replay

```js
const M=[2,4,3,12,18,36,9], F=(1n<<36n)-1n;
const R=M.map(m=>Array.from({length:m},(_,r)=>{let z=0n;for(let i=r;i<36;i+=m)z|=1n<<BigInt(i);return z;}));
let W=[];
function gen(i,or,xor){if(i===R.length){if(or===F)W.push(xor);return;}for(const m of R[i])gen(i+1,or|m,xor^m);}
gen(0,0n,0n);
if(W.length!==144)throw Error('count');
const pc=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};
const step=x=>((x<<1n)&F)^(x>>35n)^(x>>1n)^((x&1n)<<35n);
const PH=[];
for(let t=0;t<16;t++){PH.push(W.slice());W=W.map(step);}
const Q=PH.flat(), X=Q.length;
if(X!==2304||new Set(Q).size!==X)throw Error("time-phase separation");
const T=W.slice();for(let t=16;t<30;t++){
 const shift=x=>(x>>18n)^((x<<18n)&F);
 if(W.some((x,i)=>x!==shift(PH[t-14][i])))throw Error("half-period relation");
 W=W.map(step);
}
let mn=36, cross=36;
for(let i=0;i<X;i++)for(let j=0;j<i;j++){
 const d=pc(Q[i]^Q[j]);mn=Math.min(mn,d);
 if((i/144|0)!==(j/144|0))cross=Math.min(cross,d);
}
if(mn!==2||cross!==6)throw Error("distance");
const A=Array.from({length:36},(_,j)=>Q.reduce((m,x,i)=>m|(((x>>BigInt(j))&1n)<<BigInt(i)),0n));
const cap=(S,n,d)=>{
 if(n===1)return true;
 if(n>2**d)return false;
 let best=null;
 for(const a of A){
   const y=S&a;if(!y||y===S)continue;
   const i=pc(y), j=n-i;if(Math.max(i,j)>2**(d-1))continue;
   const w=Math.max(i,j);
   if(best===null||w<best[0])best=[w,y,i,j];
 }
 if(best===null)return false;
 const [,y,i,j]=best;
 return cap(y,i,d-1)&&cap(S^y,j,d-1);
};
if(!cap((1n<<BigInt(X))-1n,X,12))throw Error("query tree");
const P=70050435n; if(78557n*(1n<<18n)%P!==68468753n)throw Error("CRT half-turn");

```
