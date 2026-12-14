# A cubic erasure-blind checksum on the certified eight-tap support

[The exact eight-tap zero-fill repair](https://github.com/eliottcassidy2000/math/blob/3f4ab7cadb43dc1d5fe2146b0c856b266e4d7a8b/research/hardy_cap14_eight_taps_erasure_blind_nonlinear_checksum_20261214.md) gave a truth table. On its certified support T=[3,4,41,78,90,102,165,166], the least algebraic degree of a **single** Boolean checksum valid for any erased raw bit, or no erasure, is exactly **three**. This is a statement about this support, not a lower bound for all eight-tap supports. By contrast [the six-tap erasure-aware solution](https://github.com/eliottcassidy2000/math/blob/9eebf06556518f39bed4f9301eed91dc7cce4762/research/gilbreath_cap14_bit_erasure_quadratic_vs_linear_20261214.md) uses degree two, changing polynomial with the erased index.

Use the sorted tap array for mask coordinates. The cubic is the XOR of the monomials whose support masks are
```
3, 5, 12, 14, 17, 20, 21, 24, 26, 32, 34, 35, 38, 40, 42, 50, 64, 65, 70, 80, 84, 88, 97, 128, 131, 138, 148, 164, 168, 194, 208.
```
Support mask M means AND the variables corresponding to its set bits. For example mask 14 uses positions 1,2,3 (zero-based). Decoder may still know the erasure index.

**Exact test.** For each union-graph edge (a,b), monomial m contributes [m⊆a] XOR [m⊆b] to the equation enforcing opposite outputs. Insert one variable per nonconstant monomial of degree ≤h. The constant is irrelevant. There are 36 variables at h=2 and 92 at h=3. Gaussian elimination over F₂ finds an inconsistent row at h=2, while direct evaluation of the displayed cubic certifies h=3. The signed-degree distinction is on the actual surviving input bits, not the trusted coarse block: no coefficient is allowed to depend on which block was seen or which tap vanished.

## Replay
Take the 20 conflict pairs, raw bit vectors and `edges` function from the eight-tap proof above. Here `edges(T,[-1,...range(8)])` includes the un-erased case.

```js
const T=[3,4,41,78,90,102,165,166], U=edges(T,[-1,...range(8)]);
const pop=x=>{let r=0;while(x){x&=x-1;r++;}return r;};
const mon=Array.from({length:255},(_,i)=>i+1).filter(m=>pop(m)<=2);
const mask=x=>mon.reduce((a,m,j)=>a|((x&m)===m?1n<<BigInt(j):0n),0n);
const top=1n<<BigInt(mon.length), basis=new Map();
let inconsistent=false;
for(const [a,b] of U){
 let y=top| (mask(a)^mask(b));
 while(y&(top-1n)){
  const l=y&-y;if(!basis.has(l)){basis.set(l,y);y=0n;break;}y^=basis.get(l);
 }
 if(y===top){inconsistent=true;break;}
}
const cubic=[3,5,12,14,17,20,21,24,26,32,34,35,38,40,42,50,64,65,70,80,84,88,97,128,131,138,148,164,168,194,208];
const f=x=>cubic.reduce((p,m)=>p^+((x&m)===m),0);
if(mon.length!==36||!inconsistent||cubic.some(m=>pop(m)>3)||
 !U.every(([a,b])=>f(a)!==f(b)))throw Error('cubic certificate');
```

This is a marked Boolean-compression calculation for the capped shape chart, with no implication for the prime wall.
