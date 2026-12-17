# Arbitrary two-slip audits need 24 Frobenius-permuted wires for three wrong reports

For the trusted calibration register, identify any subset of at most two of the 18 slipped vertices, with common reversal invisible. Impose that full Frobenius acts by a literal permutation of the binary XOR report wires. Then the sharp wire budget is **18 for required distances 1–6, and 24 for distances 7–8**. In particular three wrong wire reports or seven flagged erasures need 24. These are faults in the *audit*, in addition to the up-to-two displaced sheet names being audited.

The [restricted cross-sheet swap audit](https://github.com/eliottcassidy2000/math/blob/d69c4513c7d5b47db6e11e1136c783a39f0bc161/research/gilbreath-period37-cross-swap-two-error-permuted-audit.md) also found distance six from the orbit of mask 2959. That very orbit works for **all** two-slip patterns. The best distance of a single 18-orbit is six, attained by exactly 24 orbits. At 24 wires, take one orbit of mask 303 and one of mask 12483, of lengths 18 and 6, giving distance eight.

## Lower bounds and replay

Order the vertices in Frobenius order, so each wire orbit is a cyclic rotation of its even mask. Any nonzero input difference of weight ≤4 occurs between two possibilities. Its output Hamming weight is unchanged by rotation, leaving 228 difference representatives. The [exact two-slip cyclic checksum census](https://github.com/eliottcassidy2000/math/blob/5dafffbbc5b2c1f8a3c53b4c54ce1d84839dd1fe/research/gilbreath-period37-two-slip-calibration-syndrome-bit-price.md) shows that **every** Frobenius-equivariant linear kernel separating them has quotient polynomial divisible by (X⁶+X³+1)². Its order-18 primary part cannot occur with wire periods proper divisors of 18, since each such period at most nine either misses that factor or contains it only once. Thus one full 18-orbit is compulsory. A physical permutation cycle longer than its actual mask period simply supplies repeated copies of that mask orbit and does not escape this argument.

Below 24 wires, the extras after the full orbit all have period dividing three (mask period two with even weight is already constant). They vanish on the 45 difference representatives which have even weight in every position class modulo three. On those representatives, no full orbit has distance more than six, as the second exact enumeration checks. Hence below 24 one cannot reach distance seven, regardless of the shorter extras.

```js
const ALL=(1<<18)-1;
const rotate=x=>(x<<1&ALL)|(x>>>17);
const wt=x=>{let w=0;while(x){x&=x-1;w++;}return w;};
function orbit(x){const a=[];let y=x;do{a.push(y);y=rotate(y);}while(y!==x);return a;}
const E=[];for(let x=1;x<=ALL;x++)
 if(wt(x)<=4&&Math.min(...orbit(x))===x)E.push(x);
const B=E.filter(e=>[0x09249,0x12492,0x24924].every(k=>wt(e&k)%2===0));
if(E.length!==228||B.length!==45)throw Error("difference orbits");
const d=(E,O)=>Math.min(...E.map(e=>O.reduce((s,w)=>s+(wt(e&w)%2),0)));
let H={},J={};
for(let x=1;x<=ALL;x++){
 if(wt(x)%2)continue;
 const O=orbit(x);if(O.length!==18||Math.min(...O)!==x)continue;
 const a=d(E,O),b=d(B,O);H[a]=(H[a]||0)+1;J[b]=(J[b]||0)+1;
}
if(JSON.stringify(H)!=='{"0":308,"2":1394,"4":5526,"6":24}'||
   JSON.stringify(J)!=='{"0":84,"2":496,"4":5328,"6":1344}')throw Error("orbit census");
if(d(E,orbit(2959))!==6||orbit(303).length!==18||orbit(12483).length!==6||
   d(E,orbit(303).concat(orbit(12483)))!==8)throw Error("witness");
```

This audits displaced vertex sheets, not the signs of a quadrilateral; the two sources of error have different codewords.
