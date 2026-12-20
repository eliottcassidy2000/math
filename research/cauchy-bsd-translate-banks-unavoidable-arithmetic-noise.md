# A fixed number of translated bands cannot give uniform real conditioning

[Hadamard's hypercube lift](https://github.com/eliottcassidy2000/math/blob/c076136f26f194afcdd5f718d66ea23a55de20a1/research/hadamard-bsd-prism-hypercube-spectral-conditioning.md) gives bounded amplification in a different comparison geometry. Can one obtain a bound by spreading the bands in the *direct cyclic* geometry, rather than using consecutive bands? No: for every choice of d distinct offsets H⊂Z/n, d≥3, the full raw real bank has
```
    κ_raw ≥ c n^(2/(d−1))/sqrt(d)
```
for n≥80 and an absolute c>0. Here κ_raw is the inverse norm in [the vertex-gradient quotient model](https://github.com/eliottcassidy2000/math/blob/ebc3627186fd3484b38c8bb50ca43d53f87268b7/research/cauchy-bsd-raw-cyclic-triangle-quadratic-real-noise.md), interpreted as infinite when there is an additional kernel. Both shores use the same H: a pair {i,j} is read at opposite positions i+j+h for h∈H. No assumption of binary distance is used. The result does not cover arbitrary palettes that vary by pair or the hypercube lift.

If the read norm is divided by sqrt(d), to compare per-band energy, the inverse amplification has lower bound c n^(2/(d−1)). In particular a uniform bound in that normalization requires d=Ω(log n) in this family. This is a necessary read-count condition, not a sufficient construction for stable recovery.

## Simultaneous return, including composite n

Translate all vertex labels on both shores by h₀ for a fixed h₀∈H. The rule then has offset set H−h₀, so assume h₀=0. Write q=floor((n/80)^(1/(d−1))). For each a=0,...,n−1 record the d−1 coordinates (a h mod n)/n, h≠0. Partition the unit cube into q^(d−1) half-open boxes. One box has at least 80 records. Relative to any fixed record in it at most Σ_(j=1)^12 j=78 differences can have additive order at most 12 (includes zero). Choose two records in that box whose difference t has order greater than 12. Then every centered residue t h/n on the unit circle is less than 1/q from zero. The order exclusion keeps the whole six-mode witness, even for composite n. For prime n>12 the ordinary pigeonhole using only two records suffices.

## Carry the six-mode cancellation along the return

Use the real six-mode trigonometric polynomial F from the previous raw-bank note, with F_y(x,y)=F_y(y−x,y), F_x(x,y)=F_x(x,x−y). Put X(i,j)=F(ti/n,tj/n). Set the two within-shore edge arrays to cancel the h=0 readings. At h=0 the translated coordinates still satisfy t(i+j)/n=ti/n+tj/n mod 1. Adding any h perturbs that equality by the short displacement t h/n mod 1. The directional linear terms cancel on both shores by the two reflected-derivative identities; the Taylor remainder in every read is bounded by C/q² for one absolute C. Distinct Fourier modes up to sign remain distinct since the order exceeds 12, and X has zero row and column means. Therefore its Euclidean norm is c₀ n, unaffected by the vertex-gradient quotient, while the observation norm is at most C n sqrt(d)/q². This proves the bound, using q≥(n/80)^(1/(d−1))/2. Consecutive bands are a more singular case for d>2: the ordinary first frequency already places their entire offset menu within O_d(1/n) of zero and yields the earlier n² law.

For fixed d and prime n the order n^(−1/(d−1)) of the *best simultaneous alignment radius* is itself sharp. Choose d−1 independent uniform nonzero offsets plus zero. Each nonzero multiplier permutes the nonzero offsets, so the chance that one multiplier puts them all within a centered radius δ is at most ((2δ n+1)/(n−1))^(d−1). Union bound over multipliers, and add the O_d(1/n) chance of repeated offsets. For δ a sufficiently small constant times n^(−1/(d−1)), some distinct menu avoids every such alignment. This only shows that the recurrence-radius argument cannot force a larger universal exponent; it is not a conditioning upper bound.

## Archive transfer and replay

- [Marked matrix-halves seam](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/cauchy_64_tilings_27_paley_four_vertex_catalan_dictionary_20261212.md): retain the marked offset choice. Simultaneous return is a claim about the whole list of choices, not its histogram.
- [Cross-fold Rule 30 seam](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7): separate one-wing information from the jointly constrained seam. Here both first derivatives must cancel or the return only gives first-order loss.
- [Dyadic marked clock and its cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc): raw return and marked spectrum are separate. Excluding short additive order explicitly prevents coalescing Fourier labels; no integral cokernel or arithmetic height estimate is asserted.

The replay checks the simultaneous return as exact residue inequalities on 1,400 mixed prime/composite menus. The proof supplies the constants and applies to all menus.
```js
const mod=(a,n)=>(a%n+n)%n;
const dist=(a,n)=>Math.min(mod(a,n),mod(-a,n));
const gcd=(a,b)=>b?gcd(b,a%b):a;
function find(n,H){
 const q=Math.floor((n/80)**(1/(H.length-1)));
 if(!q)throw Error("n");
 const bins=new Map;
 for(let a=0;a<n;a++){
  const key=H.slice(1).map(h=>Math.floor(q*mod(a*(h-H[0]),n)/n)).join();
  let v=bins.get(key);if(!v)bins.set(key,v=[]);
  for(const b of v){const t=a-b;if(n/gcd(n,t)>12){
   if(!H.every(h=>q*dist(t*(h-H[0]),n)<n))throw Error("radius");
   return [q,t];
  }}
  v.push(a);
 }
 throw Error("pigeonhole");
}
let checks=0;
for(const n of [324,401,503,900,1103,1224,2017])for(let d=3;d<=7;d++){
 let seed=n*d;
 for(let k=0;k<40;k++){
  let H=new Set;
  while(H.size<d) {seed=(Math.imul(seed,1664525)+1013904223)>>>0;H.add(seed%n);}
  find(n,[...H]);checks++;
 }
}
console.log(checks);
```
