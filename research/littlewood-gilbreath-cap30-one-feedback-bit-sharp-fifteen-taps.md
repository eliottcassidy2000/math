# One feedback bit saves the fifteenth physical tap on the cap-30 seam

**Finite-exact.** The [cap-30 seam family](littlewood-gilbreath-wheel128-exact-wall-alias-and-third-moment.md) has 2,048 seams and 30 nonconstant physical mask types. The [fixed physical optimum](littlewood-gilbreath-wheel128-seam-clean-and-one-lie-read-budgets.md) is 16 distinct depths with up to one arbitrary wrong reply. The adaptive optimum is **15**: read **14 fixed depths**, then use **one bit of feedback** to select the final depth from two options. The physical pool has 16 depths, which is also minimum.

This is the binary-seam analogue of keeping separate zero-lie and spent-lie candidates in the [adaptive cubic-residue work](https://github.com/eliottcassidy2000/math/blob/eb2cc6ec55aef3ceb1a6b622aa7c4c9c5740d150/research/gilbreath-cubic-residue-fully-adaptive-one-lie-sharp-caps.md). Here a linear first bank compresses the entire decision to one syndrome bit. It is not a reconstruction of the 14 invisible swap bits, or a statement about the prime wall.

## Protocol

All depths are zero-based. Normalize a reply to the binary alphabet by using 0 for the unedited seam value and 1 for the other value. If an erroneous raw reply is neither value, map it arbitrarily to a bit. This cannot create more than one wrong bit.

1. Read depths `102, 110, 124, 112, 30, 32, 86, 126, 94, 122, 120, 62, 104, 118`. The first eleven masks form a basis. Let z be the candidate obtained by treating those eleven replies as exact.
2. If depth 62 disagrees with the prediction from z, read depth **77**; otherwise read **106**.
3. Return the unique candidate at distance at most one from the fifteen replies on that branch.

### Why the two-way choice works

The first fourteen taps form a binary linear [14,11] code. Its three syndrome coordinates can be taken to be agreement bits at depths 62, 104, and 118 relative to the first eleven. The fourteen syndrome columns are the seven nonzero length-three vectors, each twice. Syndrome zero therefore already identifies the seam (any one-bit error would change it); each nonzero syndrome leaves exactly two candidates, both with their lie already spent. Their difference is the unique weight-two codeword supported at the two positions carrying that syndrome.

| Pair of erroneous depths that give the same syndrome | Syndrome bit at 62 | Distinguishing final depths |
|---|---:|---|
| 30, 62 | 1 | 77 |
| 102, 112 | 1 | 77 |
| 126, 104 | 0 | 106 |
| 94, 122 | 0 | 106 |
| 32, 120 | 1 | 77, 106 |
| 110, 118 | 0 | 106 |
| 124, 86 | 1 | 77, 106 |

For clarity, the syndrome bit in the table is 1 for the pairs with differences 33, 240, 860, and 1539, and 0 for 416, 544, and 1536. No one extra available depth finishes this first bank: the two choices cover different pairs. The stronger fixed-bank obstruction is in the preceding note and allows changing the entire bank.

For the lower bound, a depth-q binary protocol with one lie needs at least `2048(q+1)` leaves in its padded reply tree: every message yields one truthful and q distinct one-lie transcripts. At q=14 this exceeds `2^14`; at q=15 it equals `2^15`. Thus every branch of an optimal 15-tap protocol must use 15 distinct physical depths. If its total pool also had only 15, reading that whole pool once would simulate it, contradicting the fixed lower bound. This proves optimality of both the per-run budget and pool size.

## Standalone replay (32,768 complete transcripts)

```js
const W=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(Number),J=[12,19,31,51,68,77,79,86,103,105,113];
function taps(m){
 let r=W.slice();for(let i=0;i<11;i++)if(m>>i&1){let j=J[i];[r[j],r[j+1]]=[r[j+1],r[j]];}
 let a=4,A=[];for(let t=0;t<=129;t++){
  A.push(a);a=Math.abs(a-6*r[0]);
  r=r.map((x,i)=>Math.abs(x-r[(i+1)%128]));
 }return A;
}
const T=Array.from({length:2048},(_,i)=>taps(i));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const masks=T[0].map((v,t)=>J.reduce((m,_,i)=>m|(+(T[1<<i][t]!==v)<<i),0));
const I=[102,110,124,112,30,32,86,126,94,122,120],F=[...I,62,104,118],X=77,Y=106;
const bit=(x,t)=>+(T[x][t]!==T[0][t]);
const pack=(x,D)=>D.reduce((v,t,i)=>v|(bit(x,t)<<i),0);
for(let t=0;t<130;t++){
 if(new Set(T.map(row=>row[t])).size>2)throw Error("alphabet");
 for(let x=0;x<2048;x++)if(bit(x,t)!==(pc(x&masks[t])&1))throw Error("affine");
}
const basis=new Map(Array.from({length:2048},(_,x)=>[pack(x,I),x]));
if(basis.size!==2048||new Set([...F,X,Y]).size!==16)throw Error("bank");
const seen=new Int16Array(32768).fill(-1);
for(let x=0;x<2048;x++)for(let l=-1;l<15;l++){
 const r=pack(x,F)^(l>=0&&l<14?1<<l:0),z=basis.get(r&2047);
 const t=(((r>>11)&1)^bit(z,62))?X:Y;
 const transcript=r|((bit(x,t)^(l===14))<<14);
 if(seen[transcript]>=0)throw Error("collision");
 seen[transcript]=x;
}
if(seen.some(x=>x<0))throw Error("hole");
```
