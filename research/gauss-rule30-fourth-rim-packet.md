# Fourth Rule 30 rim bit: exact 12-bit packet

Extend [Kaczynski's six-bit third-rim packet](./rule30-third-rim-bit-six-bit-composable-packet.md). This is the abstract unrestricted symbol transducer for the moving edge of the public singleton, not an assertion about the set of actual singleton phase words or the fixed center.

Write z,w,v,y for the four successive phase-difference bits after the first changed site; its own difference is 1. Let B,C,D,E,F be the five original column values from immediately before that site to three beyond it. One time symbol adds the following to the respective bits, using old values and arithmetic in F2:

    z : 1+B
    w : 1+D+z C
    v : w(1+D)+z(1+E)+w z
    y : v(1+E)+w(1+F)+v w

The last two identities are the difference of two ORs. For known endpoint marks one can run four bits in one pass; the post-return bits are the final edge differences XOR the starting marks. For an offline composable packet, arbitrary actions are triangular maps
     
    (z,w,v,y) -> (z+A, w+P(z), v+Q(z,w), y+R(z,w,v))

with 15 truth-table entries before constraints. For even words exactly three independent linear parity constraints suffice at lengths >=6:

* Q has even total parity over its four inputs.
* For each fixed z, R has even parity over its four (w,v) inputs.

These conditions define a subgroup H: the lower triangular action permutes the inputs of Q and sends each fixed-z fiber of R bijectively onto a fixed-z fiber. Composition therefore preserves the conditions. Each two-symbol product satisfies all three constraints by the exact 32-letter enumeration below, hence every even word is in H. There are 4096 elements of H. The exact counts at lengths 2,4,6 are respectively 572,3968,4096. Once all H is reached, appending any fixed two-letter action permutes H, so every larger even length realizes all H. Thus the 12-bit budget is sharp, including with a fixed block length, from length 6 on. Unlike for the third bit, the identity is not itself a two-letter action.

The parity checks pair the fourth output by the *named first bit*, not by total Hamming weight. This is the same distinction between keeping a named fiber and collapsing it that occurs in the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The [second-rim ordered parity](./gauss-rule30-second-jump-ordered-parity.md) supplies the prior stage; the [stationary phase-comb rank](./fermat-rule30-stationary-dyadic-phase-comb-rank.md) is a separate invariant with different hypotheses.

## Replay

```js
const N=16,id=Array.from({length:N},(_,i)=>i);
const comp=(x,y)=>x.map(v=>y[v]);
const encode=g=>{let mask=0;for(let k=0;k<4;k++)for(let x=0;x<(1<<k);x++)mask|=((g[x]>>k)&1)<<((1<<k)-1+x);return mask;};
const letters=Array.from({length:32},(_,a)=>id.map(i=>{const [z,w,v,y]=[0,1,2,3].map(k=>i>>k&1),[B,C,D,E,F]=[0,1,2,3,4].map(k=>a>>k&1);
return (z^1^B)|((w^1^D^(z&C))<<1)|((v^(w&(1^D))^(z&(1^E))^(w&z))<<2)|((y^(v&(1^E))^(w&(1^F))^(v&w))<<3)}));
const even=new Map();for(const x of letters)for(const y of letters){let q=comp(x,y);even.set(encode(q),q);}
const par=z=>{let s=0;while(z){s^=1;z&=z-1}return s};
const H=i=>[120,10880,21760].every(m=>!par(i&m));
if(![...even.keys()].every(H))throw Error("constraints");
let current=new Map([[0,id]]);
for(const [len,expected] of [[2,572],[4,3968],[6,4096]]){
 const next=new Map();
 for(const a of current.values())for(const b of even.values()){
  const q=comp(a,b);next.set(encode(q),q);
 }
 if(next.size!==expected)throw Error(len);
 current=next;
}

```
