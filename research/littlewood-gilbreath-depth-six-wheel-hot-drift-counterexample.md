# A depth-six hot wheel can have two different drifts

Dropping the fixed residue hypothesis from the [depth-six progression theorem](https://github.com/eliottcassidy2000/math/blob/6e81b3c926f19a8a60892b0b9f33c683aaf7f38a/research/littlewood-gilbreath-depth-six-constant-potential-phase.md) cannot be justified by the same mod-15 potential test alone. Here are two closed walks through the *same* six-letter state and the same marked residue, with different mean half-gap. This is a counterexample to a wheel method, not an actual-prime counterexample to Gilbreath or to a possible unconditional run bound.

Use B=15, H=31 and let digits 0,1,2 mean the lower half-gaps 15,16,17, digits 3,4,5 the upper half-gaps 46,47,48. Start at residue 1 mod 15. Take the words

    A = 0005401000255001
    B = 000540000003400000145001

Both begin with 000540, and both return to residue 1 mod 15. All prime-candidate marks stay nonzero modulo 3 and 5. The sixth absolute differences within the two cyclic words have minima 23 and 26, both above 10. Because a sixth cell uses seven letters and both following blocks start with the very same six letters, these checks apply to every arbitrary concatenation, including across mixed seams. Their high/low bits are both repetitions of 00011000; the upper-band count gives no way to distinguish their drift.

The first word advances the prime candidate by 750 over 16 steps; the second by 1110 over 24. At the shared 48-step clock, AAA advances by 2250, while BB advances by 2220. The same state therefore carries two incompatible cycle means; no constant drift plus a state potential works even in the particular component, and the finite accumulated-palette hypothesis cannot simply be substituted. Indeed use N copies of the first 48-step block followed by N copies of the second. For every affine reference stride at least one arm has N+1 distinct accumulated offsets at the clock boundaries. This works with N arbitrary in the synthetic wheel.

The two loops do not have a fixed sixth-row residue modulo 4, and do not furnish genuine prime sequences. They show exactly where the coarser observation drops the invariant.

```js
const words=["0005401000255001","000540000003400000145001"];
const df=x=>{while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]};
const out=words.map(w=>{
 if(w.slice(0,6)!=="000540"||[...w].map(x=>+(x>=3)).join("")!=="00011000".repeat(w.length/8))throw Error("boundary");
 const h=[...w].map(x=>15+(x>=3?31:0)+x%3);
 let p=1,lo=Infinity;
 for(let i=0;i<h.length;i++){
  lo=Math.min(lo,df(Array.from({length:7},(_,j)=>h[(i+j)%h.length])));
  p+=2*h[i];
  if(p%3===0||p%5===0)throw Error("wheel");
 }
 if(p%15!==1)throw Error("return");
 return [p-1,lo];
});
if(JSON.stringify(out)!=="[[750,23],[1110,26]]")throw Error("certificate");
```
