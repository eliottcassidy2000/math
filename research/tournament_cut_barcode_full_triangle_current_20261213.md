# The complete two-ended topology barcode can hide the entire triangle current

**Status: PROVED.** This is a loss theorem for marked physical complement lines, not for unmarked nodes or one-arc flips. It combines [the span filtration and its first-shell inverse](https://github.com/eliottcassidy2000/math/blob/2643c765a9a801323cfa57617ff0bea9350826ed/research/metagraph_cut_birth_first_shell_20261213/README.md) with the [sharp core-current range](https://github.com/eliottcassidy2000/math/blob/c6d565290820d3f5ff980261c8928cb528913a72/research/tournament_reachability_topology_triangle_current_20261213.md).

Fix the path 0 → … → n−1. Let m=binom(n−1,2), n≥5, and call a nonpath chord's bit 1 when backward. A complement line reverses every such bit. At scale s retain the path and only backward chords of span at most s; a cut dies when first covered. Record the ordered pair of all cut lifetimes, one for each end of the line. Fix both the whole span-two word and the two outer span-three bits (0,3) and (n−4,n−1), each opposite to its own end's span-two bit. This fixes n bits. Suppose these prescribed bits already kill every cut at both endpoints by span three. For example the alternating span-two word has this property. All unprescribed bits are free and all completions have the same **whole** two-ended barcode. The prescribed bits already orient the line: its partner has the opposite span-two word. The current has sign relative to this choice.

There are two end-incident span-two and two end-incident span-three bits. Each local pair sums to one. The first and last vertices each meet a further n−4 free endpoint chord positions of span at least four, but share the unique outermost chord. Let I be the sum of these endpoint bits with the shared one counted twice. The triangle-current law is therefore

    C₃(partner) − C₃(marked end) = n−4−I.

This calculation does not use the alternating word; it applies to every such closed shell. There are 2(n−5) free singly weighted bits, one free doubly weighted bit, and (n−4)(n−5)/2 other free bits that do not affect the current. In a **single fixed barcode** their exact multiplicity polynomial in x, with coefficient x^I, is

    all colours = 2^((n−4)(n−5)/2) (1+x)^(2(n−5)) (1+x²).

For n≥6 this covers every integer current between −(n−4) and n−4. At n=5 it covers the two currents −1 and +1. Thus fixing the whole finer filtration, not merely the eventual topology, can still leave the maximum possible current ambiguity at the core.

Blue completions exist exactly if the prescribed shell is reflection-invariant. The span-two word must be palindromic and, when it is, the prescribed outer bits are exchanged. For a general closed shell use this invariant condition rather than the parity test for the alternating word. Here is the uniform orbit formula. Put h=ceil((n−2)/2), Ω=floor((n−1)^2/4); the fixed shell consumes h+1 reflection orbits and the free endpoint chords consume n−4. Each endpoint orbit contributes weight two, so

    blue, invariant shell = 2^(Ω−h−1−(n−4)) (1+x²)^(n−4).

Otherwise blue is zero; black is the difference. For the alternating shell, precisely the odd sizes are invariant. For instance at n=7 its fixed barcode contains 256 lines, with counts (8,32,56,64,56,32,8) for currents 3 down to −3; the blue counts are (4,0,12,0,12,0,4). Both color types really contain both extremes at this order. The two signed endpoint currents and the reflection orbits are exactly the extra data to retain if the topology is being used as a compression.

## Typical profiles leave essentially all current variance too

For a uniformly random marked end, let H be the complete ordered pair of cut lifetimes and D the signed current. For any particular realizable H in which all cuts die by span s, conditioning on H puts no constraint on the longer bits: agreement up to span s already fixes the entire history, including its last scale. The free longer endpoint bits (two runs of n−s−2 unit weights plus the shared weight-two apex, for 2≤s≤n−2) alone give conditional variance (n−s)/2. The remaining random short part has absolute deviation from the unconditioned center bounded by s−1, since only s−1 bits of each endpoint leg have been seen, and the short and long parts are independent even after conditioning on H. In particular, for any s=o(√n), uniformly over all such profiles, D/√(n/2) tends to the standard normal. This follows from the binomial central limit theorem and the bounded shift, not from an unjustified independence assumption about neighboring cuts. The reflected ensemble has n−1−s free long endpoint orbits of weight two, giving the corresponding standard normal with scale √n.

There is an even sharper statement *on average*: E Var(D | H) ≥ (n−1)/2 − O(1), an absolute additive loss. Inspect chords in order of span, querying one only if it crosses a cut not yet covered by both bit colours. The transcript Q determines H exactly. Given Q, unqueried bits remain independent fair bits: the deterministic adaptive choices impose no restrictions beyond the observed bits. Before span j a cut not settled has all its shorter crossing bits equal on the marked end; it has at least j−2 shorter crossing chords, one per span. The probability a given length-j chord is queried is therefore at most min(1,j·2^(3−j)). There are never more than two endpoint chords at each span. Their expected queried count is bounded by an absolute constant because this bound is summable. Each queried endpoint bit removes at most 1 from the conditional variance, including the shared apex of weight two. Thus E Var(D | Q) ≥ Var(D)−O(1), and replacing Q with coarser H can only *increase* average residual variance. The unconditional variance is (n−1)/2. This shows that even the complete topology history predicts at most O(1) of the order-n variance, not just that unusual profiles can hide large jumps.

## Independent replay

Node.js, exact enumeration of all 8,466 completions of the alternating shell at orders 5–8. It tests the paired cut lifetimes at all scales, evaluates the triangle counts independently from vertex outdegrees, and verifies both generating polynomials coefficient by coefficient.

```js
for(let n=5;n<=8;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 const F=[],t=E.map(([i,j],e)=>j-i===2?i%2:i===0&&j===3?1:i===n-4&&j===n-1?1-(n-3)%2:(F.push(e),0));
 const rev=E.map(([i,j])=>E.findIndex(([a,b])=>a===n-1-j&&b===n-1-i));
 const cut=(a,c,s)=>!E.some(([i,j],e)=>i<c&&c<=j&&j-i<=s&&a[e]);
 const base=t.map(x=>1-x),signature=[t,base].map(a=>Array.from({length:n},(_,s)=>Array.from({length:n-1},(_,k)=>cut(a,k+1,s)))).flat(2).join(",");
 const H=[Array(2*n-7).fill(0),Array(2*n-7).fill(0)];
 for(let m=0;m<2**F.length;m++){
  const a=t.slice();F.forEach((e,i)=>a[e]=(m>>i)&1);
  const b=a.map(x=>1-x);const hue=+a.every((x,e)=>x===a[rev[e]]);
  const sig=[a,b].map(u=>Array.from({length:n},(_,s)=>Array.from({length:n-1},(_,k)=>cut(u,k+1,s)))).flat(2).join(",");
  if(sig!==signature)throw Error("filtration");
  const ntri=u=>{const d=Array.from({length:n},(_,i)=>+(i<n-1));E.forEach(([i,j],e)=>d[u[e]?j:i]++);return n*(n-1)*(n-2)/6-d.reduce((p,x)=>p+x*(x-1)/2,0)};
  const j=n-4-(ntri(b)-ntri(a));H[0][j]++;if(hue)H[1][j]++;
 }
 const P=(r)=>{let a=[1];for(let i=0;i<r;i++){let b=[...a,0];a.forEach((x,j)=>b[j+1]+=x);a=b;}return a};
 const A=P(2*(n-5)),B=P(n-4), pow=(n-4)*(n-5)/2, powBlue=Math.floor((n-1)**2/4)-(3*n-7)/2;
 for(let j=0;j<H[0].length;j++){
  if(H[0][j]!==2**pow*((A[j]??0)+(A[j-2]??0)))throw Error("all");
  if(H[1][j]!==((n%2&&j%2===0)?2**powBlue*B[j/2]:0))throw Error("blue");
 }
 console.log({n,completions:2**F.length,all:H[0],blue:H[1]});
}
```
