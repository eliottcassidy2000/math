# Rule 30 deficit-three: close the last pumped wrong-extension class by a suffix-marked partner

This closes the exception in [Euclid's 71 of 72 all-depth selector-extension obstruction](https://github.com/eliottcassidy2000/math/blob/c9c43c3063557b3adecb2a87fdf13857c14f57ba/research/euclid-rule30-deficit-three-pumped-selector-71-of-72-residue-classes.md): family C, newly prepended low digit zero, k≡4 mod6, k≥16. The key is to pump in the interior, maintaining a *fixed distinct terminal triple*, rather than require an alternative entirely periodic tail.

**Theorem.** At every depth k≥5, the two quaternary guess words (low-to-high)
    T_k = 0 1^(k−3) 01
    A_k = 0 3^(k−4) 221
have identical first-transition physical outputs for BOTH possible raw input bits. T_k is one of the three selected guesses for the wrong extension C with low digit 0. A_k is outside that selector (it differs in its lower guesses), so no input word can separate its acceptance from T_k. This rules out the last of the 72 wrong-extension residue classes, indeed all phases of that C extension with one uniform formula.

Together with Euclid's 71 certificates and the finite depth-11 check, no wrong extension of the four inherited families is possible at any depth≥11. Combined with the finite lower-rung classification in Euclid's previous note, any later feasible deficit-three selector must be one of the four normal descendants. **This is a necessary classification, not proof of realization, or a Rule 30 center-column prize.**

## Physical proof

Use Euclid's initializer G_y(s)=((y XOR [s≠0])<<1)|(s>>1) and layer operation F_a(P) which emits a&1,a>>1 followed by the high bit of each G_y state while scanning P. A raw input is then propagated across the terminal states of the layers. The initial two guessed digits are "01" for T and "03" for A. Their emitted prefixes are 1011 and 1111, respectively, and both first-input outputs are 03 with carried raw bit one.

Pump six more 1 guesses on T and six more 3 guesses on A, in both cases at this location (before the fixed suffix). At the insertion slot 2 in the respective prefix, each of the six initializer states is zero, with slot incremented by two per layer. The resulting emitted prefixes are precisely their original prefixes with twelve zeros inserted at slot 2 (0-based), and both appended output blocks are 030303 with outgoing raw bit one. Since G_0(0)=0, inserting another twelve zeros commutes through these six layers and the pump can be iterated arbitrarily.

It remains to transport twelve inserted zeros through the two *different fixed suffixes*. For each base k=5,...,10, use the corresponding literal suffixes of T and A. Scan the inserted block at the corresponding slot at each successive initializer. Its end state equals its start state on every layer; the newly emitted word is carried into the next initializer. The following standalone code checks all six paired bases, six-layer pumps and suffix-loop states, not merely output prefixes. Thus after inserting any number of repeated 12-bit blocks, the layer's initialized state remains unchanged and the output emitted block repeats. The raw post words agree, and the insertion adds the same 030303 to both. For raw input bit one the full first-transition output is the bit-zero result with the high bit of every output digit toggled (Euclid's simple induction). Both collisions hold.

## Finite certificate and literal replay

```js
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
const eq=(a,b)=>String(a)===String(b);
const ck=x=>{if(!x)throw Error("failure")};
function layer(P,a){let s=a,o=[a&1,a>>1];
 for(let y of P){s=G(y,s);o.push(s>>1)}
 return {P:o,s}}
function lower(g,b=0){let P=[],post=[];
 for(let a of [...g].map(Number)){let q=layer(P,a);P=q.P;
  let v=G(b,q.s);post.push(v);b=v>>1}
 return {P,b,post}}
function pump(pre,a){
 let L=lower(pre),P=L.P.slice(),b=L.b,z=2,post=[];
 for(let j=0;j<6;j++){
  let s=a;for(let i=0;i<z;i++)s=G(P[i],s);
  ck(s===0);let r=layer(P,a);P=r.P;
  let v=G(b,r.s);post.push(v);b=v>>1;z+=2
 }
 ck(b===L.b);
 ck(eq(P,[...L.P.slice(0,2),...Array(12).fill(0),...L.P.slice(2)]));
 return post
}
function suffixLoop(pre,suf){let P=lower(pre).P,z=2,U=Array(12).fill(0);
 for(let a of [...suf].map(Number)){
  let s=a;for(let i=0;i<z;i++)s=G(P[i],s);
  let initial=s,outs=[];
  for(let y of U){s=G(y,s);outs.push(s>>1)}
  ck(s===initial);
  P=layer(P,a).P;U=outs;z+=2;
 }}
ck(eq(lower("01").post,lower("03").post));
ck(eq(pump("01",1),pump("03",3)));
for(let k=5;k<=10;k++){
 let t="1".repeat(k-4)+"01",a="3".repeat(k-5)+"221";
 ck(eq(lower("01"+t).post,lower("03"+a).post));
 suffixLoop("01",t);suffixLoop("03",a);
}
for(let k=5;k<=136;k++){
 let t="0"+"1".repeat(k-3)+"01",a="0"+"3".repeat(k-4)+"221";
 ck(t!==a&&t.length===k&&a.length===k);
 for(let b=0;b<=1;b++)ck(eq(lower(t,b).post,lower(a,b).post))
}
```

At k=16 the physical collision is
    0111111111111101
    0333333333333221
    common bit-zero post word 0303030303030322.
At this residue the suffix insertion loops finish with the same twelve-bit words: zeros through the repeated guesses, twelve ones at the penultimate selected high transition, and 100100100100 at the last. The checks explicitly transport these nonzero intermediate insertions; they do not assert every layer emits zeros.

## Archive mechanisms and novelty

- [July S87 label-drift handover pumping](https://github.com/eliottcassidy2000/math/commit/f3fc1a73c5e176a81eeba19155fb8ea88b68be8e): guarded repetition requires both a recurring state and its terminal handover. Here a pumpable core can still fail at a named suffix, so put the insertion before the fixed final three guesses.
- [July radix quotient-order pumping THM2171](https://github.com/eliottcassidy2000/math/commit/fcf20ccdaf7692dc2188d267ea92b66f0cdda4a6): preserving a carry state alone does not preserve the desired order sidecar; here the propagated insert word and the suffix's local states are the essential sidecar before declaring collision.
- [October two-sheet Collatz receipt trunk multiplier](https://github.com/eliottcassidy2000/math/commit/9eb19b215d607cc822e81e0e4e27bcce0e102718): the paired physical words may share a terminal while carrying distinct signed histories. Here the two raw-input rails are genuinely coupled by the same collision for both inputs, not just by a matching final scalar.

The previous search treated the alternative as finite prefix + periodic tail; the extra fixed suffix is the decisive modification. The remaining problem is now to construct actual accepting words for the normal four candidates (or prove further exclusion). No Rule30 prize claim.
