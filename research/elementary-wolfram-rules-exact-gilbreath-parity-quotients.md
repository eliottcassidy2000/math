# Which elementary Wolfram rules have a Gilbreath-style parity quotient?

All 256 elementary Wolfram rules are included. Let F be the radius-one binary update on bi-infinite rows, and define the adjacent XOR projection (Dx)_i=x_i⊕x_(i+1). This is precisely the parity of an adjacent absolute integer difference. Ask for a local rule G with D F = G D for **every input row**. This is different from asking whether the [public Rule 30 center column](https://rule30prize.org/) is aperiodic or equidistributed.

**Exact census.** There are 32 rules F with such a quotient, giving 16 distinct rules G. Exactly 16 of the original 32 pass down a second rung, and those 16 pass down every rung. They are precisely the affine rules. The other 16 have a nonlinear first quotient that does not itself descend through D. Rule 30 fails already at the first rung.

## Local proof

Write f(a,b,c) for the truth table. Adjacent XOR is onto on full bi-infinite binary rows, with fibers {x,x⊕1}: fix one bit, then integrate in both directions. The map DF is constant on those fibers precisely when
```
f(a,b,c) ⊕ f(a⊕1,b⊕1,c⊕1) = κ
```
is independent of the triple. Indeed invariance of DF says that the expression at consecutive triples must agree for every four-bit word, and the directed overlap graph on the eight triples is connected. The converse is immediate. Consequently, with α,β,γ,δ bits,
```
f(a,b,c) = κ b ⊕ h(a⊕b,b⊕c),     h(u,v)=δ⊕αu⊕βv⊕γuv.
```
This gives exactly 32 distinct f. Direct substitution gives the induced quotient on adjacent differences:
```
g(u,v,w)=αu ⊕ (κ⊕α⊕β)v ⊕ βw ⊕ γv(u⊕w).
```
The constant δ cancels, and the remaining four parameters give all 16 images. For γ=0 this map is linear and commutes with D. For γ=1 the complement change includes the nonconstant term u⊕w, so the same test fails. Since D is onto, a quotient at a second successive rung for F would require the first quotient G to descend; thus the count is exact. Rule 30 has convention f(a,b,c)=a⊕(b∨c). The two four-bit words 0001 and 1110 both have adjacent XOR word 001, but their two output bits differ in one case and agree in the other.

## Checked dictionary

```
0→0, 15→240, 23→132, 24→116, 36→72, 43→184, 51→204, 60→60, 66→46, 77→222, 85→170, 90→90, 102→102, 105→150, 113→226, 126→18, 129→18, 142→226, 150→150, 153→102, 165→90, 170→170, 178→222, 189→46, 195→60, 204→204, 212→184, 219→72, 231→116, 232→132, 240→240, 255→0
```

Here standard Wolfram numbering is bit 4a+2b+c. An exhaustive finite replay is:

```js
const f=(r,a,b,c)=>(r>>(4*a+2*b+c))&1;
const found=[];
for(let r=0;r<256;r++){
 const q=Array.from({length:8},()=>[]);
 for(let x=0;x<16;x++){
  const [a,b,c,d]=[3,2,1,0].map(j=>(x>>j)&1);
  q[4*(a^b)+2*(b^c)+(c^d)].push(f(r,a,b,c)^f(r,b,c,d));
 }
 if(q.every(x=>x[0]===x[1]))found.push([r,q.reduce((s,x,i)=>s+(x[0]<<i),0)]);
}
if(found.length!==32||new Set(found.map(x=>x[1])).size!==16
  ||found.filter(x=>found.some(y=>y[0]===x[1])).length!==16||
  found.some(x=>x[0]===30))throw Error("census");
```

The half-lattice geometry of iterating adjacent XOR gives the familiar Pascal/Rule 90 structure. It can track the parity of the Gilbreath rows, not their magnitudes: a leading odd entry need not be one. The [earlier moving-characteristic notebook](https://github.com/eliottcassidy2000/abstract-structures/blob/b712239caf8b8202e04b77bf3726043025557323/abstract-concepts/rule30-quiet-prefix-left-clock-and-observable-split.md) likewise keeps its observation map separate from the vertical column. This census gives a precise obstruction to transferring that parity-only mechanism to Rule 30. It does not resolve any of the prize questions.
