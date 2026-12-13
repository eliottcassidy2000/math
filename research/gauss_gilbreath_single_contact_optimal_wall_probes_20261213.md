# Optimal wall probes for one eligible Gilbreath contact

Scope: all widths and block lengths in the cap-two boundary model. This is a detection theorem, not a proof that prime blocks have sparse contacts or that Gilbreath holds.

Start with [Euler's common expiry](https://github.com/eliottcassidy2000/abstract-structures/commit/208452b6644e650afd0befd38df4d75c382959bc) and [the first-hit formula](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02). The [marked K4 contact inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md) reconstructs one specified input amidst arbitrary contacts. Here we ask a different question: with at most one contact anywhere in the block, how many named wall times are needed just to decide whether there is a contact?

## Exact detection budget

Fix width r>=1. Take a parity-zero wall block ending before time h, after an odd reset. Discard times too early for any arrival. Let N be the remaining number of wall times (also the number of eligible launch times). Label wall times backwards from h-1 by v=0,...,N-1; a launch is labelled by u, the offset of its *first arrival*. Set a=r-1. Its support is exactly
```
S_u = {v: 0<=v<=u, (u-v)&a=0}.
```
Indeed its response at v is binomial(r-1+u-v,r-1) modulo 2. The Lucas carry test becomes a no-carry addition of r-1 to u-v. Keep the marked K4 channels separate: the route comes from a named launch, whereas the observed register is the XOR of possible launches. The parity-zero block ensures the shared expiry in this calculation.

**The exact worst-case number of individual wall reads is the number of submasks of a smaller than N**, even with adaptive reads. Read all offsets v that are such submasks. For any u, take v=u&a. This is an allowed offset and u-v has disjoint binary support from a, so that probe detects the launch. Conversely, take candidate launches u that are themselves submasks of a. Their response supports are pairwise disjoint. If a probe v were shared by u and w, the least differing binary place of u and w, equivalently the dyadic valuation of u-w, would belong to a. But u-v and w-v are both supported on the complementary positions, so the same least differing place would lie outside a. This is impossible. Each witness support therefore needs a different read; for an adaptive reader the all-zero reply path must meet them all. The result includes N=0, where no reads are needed.

For N>=r the budget saturates at 2^popcount(r-1), with the final r slots always sufficient for this promise. At dyadic r it is min(N,r). If r=2^j+1 and N>=r it is just two, at offsets 0 and 2^j. For arbitrary contacts, by contrast, the shifted first-hit map is unit triangular, so all N probes are required in the unrestricted linear model: an unread output can be a unit vector with a unique nonzero contact preimage. Even two contacts remove the sparse saving for dyadic r: at u>=r, the two launch offsets u and u-r differ in response only at wall offset u; at u<r a single launch has support {u}. Thus every output position can be the sole positive one. Under the same model, this proves the exact sharp distinction between the one-contact and two-contact budgets at every dyadic width. None of the lower bounds assumes that the model's individual synthetic boundary schedules are realized by actual consecutive primes.

## Replay
```js
let checks=0;
for(let r=1;r<=25;r++)for(let N=1;N<=11;N++){
 const a=r-1;
 const marks=Array.from({length:N},(_,v)=>v).filter(v=>(v&a)===v);
 const masks=Array.from({length:N},(_,u)=>{
  let m=0; for(let v=0;v<=u;v++)if(((u-v)&a)===0)m|=1<<v;
  return m;
 });
 const opt=marks.reduce((m,v)=>m|(1<<v),0);
 if(masks.some(x=>!(x&opt)))throw Error("coverage");
 for(const u of marks)for(const w of marks)if(u<w&&(masks[u]&masks[w]))throw Error("disjoint witnesses");
 let best=N;
 for(let q=0;q<(1<<N);q++)if(masks.every(x=>x&q)){
  const k=q.toString(2).replace(/0/g,"").length;
  best=Math.min(best,k);
 }
 if(best!==marks.length)throw Error("optimality");
 checks++;
}
console.log(checks);
```

There are 275 assorted width/length pairs, including exhaustive minimization over all subsets of at most eleven wall positions.
