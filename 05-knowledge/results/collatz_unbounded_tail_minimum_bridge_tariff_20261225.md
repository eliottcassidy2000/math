# Unbounded tail-minimum bridge tariffs with a reciprocal-error budget

Combine the [short-bridge first-crossing theorem](https://github.com/eliottcassidy2000/each-problem/commit/ba3443f07807b694ee0b354e8eb2f8f012b91e26) with Plasma's [reciprocal bound for distinct sites](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/front_matter/conventions_and_engines.tex), whose octave injection and binomial estimate supply absolute β=log₂(2/1.97)>0. The important improvement is that no length ceiling is needed for the **weighted language** of actual consecutive tail-minimum bridges.

Let x<z be consecutive tail minima of a nonrepeating positive integer orbit, with x≥X. Let the reversed bridge word have length h and k odd departures, slope S=3^k/2^h. Every proper nonempty reversed prefix has slope <1 exactly, since the corresponding intermediate site is >z and the forward intercept is nonnegative. The full slope satisfies
  log₂ S = log₂(z/x) − E_bridge > −C X^(−β)
by the reciprocal correction estimate, irrespective of h. Moreover, for any collection of disjoint consecutive bridges above X, the sum of all their correction terms is at most C X^(−β), since the outgoing sites are distinct. Thus the sum of the negative log slopes of weakly crossing bridges is also at most C X^(−β). This is a global additive budget, not a repeated expense per long bridge.

Define F as the strict first-crossing language (proper nonempty prefixes have slope <1, terminal slope >1). Let B_δ consist of words obeying the same proper-prefix condition and terminal 2^(−δ)<S<1. Integer powers never give S=1 at positive length. Every actual reversed bridge above X lies in F ∪ B_(CX^-β).

## Exact infinite strict tariffs
Write p=Σ_F 2^(-h), q=Σ_F 3^(-k). The fair-coin event counted by p is first strict positive crossing of a negative-drift log walk; q is its overshoot-discounted mass since 3^(-k)=2^(-h)/S. Exact dynamic programming through h=1024 gives
  p_1024 = 0.713684603469998624...,
  q_1024 = 0.517160543198404997....
Both are exact rational lower bounds (display rounded down at 18 digits); the missing tail in each is less than 4×10^(-14).

Proof of certified tail: putting θ=log₂3, any crossing at h needs k>h/θ. For K~Bin(h,1/2), exponential Markov at t=ln(5/3) gives
  P(K≥h/θ) ≤ R^h, R=(4/3)(3/5)^(1/θ) < 967/1000.
The strict rational bound follows from 1/θ>63/100 (3^63<2^100) and ((4/3)^100 (3/5)^63)<(967/1000)^100 by integer multiplication. Sum the geometric series after 1024. For q the crossing factor S^(-1)<1 makes the same bound valid. The source's earlier uniform bounds 3/4 and 7/12 are thereby sharpened without any approximation to actual orbit frequencies.

## Weak bridge pollution is power small
Assume 0<δ≤1. At length h every word in B_δ has
  k ≥ (h−δ)/θ, and 1−S ≥ 2^(-h).
The second inequality holds because 2^h−3^k is a positive integer. On the other hand 1−S<1−2^(−δ)≤δ ln2. Therefore h>log₂(1/(δ ln2)). Summing binomial counts at each such h, even ignoring the proper-prefix restriction, gives
  Σ_(B_δ)2^(-h) ≤ e^(tδ/θ) Σ_(h>log₂(1/(δ ln2))) R^h
                   ≪ δ^λ, λ=−log₂ R>0.
And Σ_(B_δ)3^(-k)≤2^δ times the same upper bound. Consequently for any X sufficiently large, the weighted bank of every possible bridge above X has dyadic and ternary masses at most
  p+O(X^(−βλ)), q+O(X^(−βλ)),
respectively. In particular these stay strictly below one, even with arbitrarily long bridges and even when the full coefficient does not cross. One may use the slight rational weakening λ=−log₂(.967)>0 for an explicit power.

For r ordered bridges, the total weighted mass of their literal concatenations is at most the corresponding r-th power, by expanding nonnegative sums. Reverse order is still essential to the first-crossing definition. No independence of a physical orbit is assumed. For example restrict **total** future word length to H; the union of literal starting parity cylinders has Haar mass at most (p+O(X^(-βλ)))^r and the number of positive lifts in a height interval of width W is at most (W+2^H) times that mass *bound*, using the sum of individual cylinder masses. Past words give the analogous ternary precision factor using total odd count. This removes the old per-bridge length constraint from the weighted arithmetic tariff, not from finite integer counting: the additive one-per-literal-class term still requires controlling total precision, and an infinite countable union of parity cylinders cannot be passed to natural density without a high-precision tail estimate.

The global correction budget suggests refining weak bridge products with a single Laplace variable conjugate to the negative log slope. It is important that true positive log slope, rather than full affine height ratio, is being charged. The [first-visit clock cut tariff](https://github.com/eliottcassidy2000/math/commit/ec3fcd8b9102104c60b45d8c66dc571c3fdbb822) has a related unresolved precision-versus-time issue, and the old [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) likewise distinguish a weighted carrier from physical occupancy. Ordinary Collatz remains open.

## Exact replay
```js
const N=1024,p3=[1n];for(let i=1;i<=N;i++)p3.push(p3[i-1]*3n);
let row=[1n],hits=[];
for(let h=1;h<=N;h++){
 let next=Array(h+1).fill(0n),bound=1n<<BigInt(h);
 for(let k=0;k<row.length;k++){
  const v=row[k]; if(!v)continue;
  next[k]+=v;
  if(p3[k+1]>bound)hits.push([h,k+1,v]);else next[k+1]+=v;
 }row=next;
}
let K=hits.at(-1)[1],P=0n,Q=0n;
for(let [h,k,v] of hits){P+=v<<BigInt(N-h);Q+=v*p3[K-k]}
const print=(n,d)=>String(n*10n**18n/d).padStart(19,'0').replace(/(.{18})$/,'.$1');
console.log(print(P,1n<<BigInt(N)),print(Q,p3[K]));
// rational certificate for R<.967 and geometric tail <4e-14:
if(!(3n**63n<2n**100n))throw Error('theta');
if(!(4n**100n*3n**63n*1000n**100n<967n**100n*3n**100n*5n**63n))throw Error('R');
if(!(967n**1025n*1000n*10n**14n<4n*33n*1000n**1025n))throw Error('tail');
```
