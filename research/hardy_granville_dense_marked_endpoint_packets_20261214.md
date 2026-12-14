# Denser grids carry growing marked endpoint words in the growing-wheel model

**Independent retention only.** Fix 0<δ<1 and 0<c<min(δ/2,(1+δ)/6). In each dyadic rank band (n,2n] of the [Granville–Banks model](https://arxiv.org/html/2612.17568v1#S1), keep a deterministic dyadic grid of spacing n^(δ+o(1)), deleting a vanishing fraction. At its n^(1−δ+o(1)) retained ranks, the lowest floor(c log₂ n) bits of the endpoint couple to independent uniform **odd** words, with only finitely many unequal bands almost surely. The fixed odd bit is of course not random. The error comparison can keep the *current* wheel unit marked at each step, in the causal sense detailed below. Replacing the mod-four read by the capped apex parity gives the same joint independent words with that read re-encoded. The other endpoint bits are not bits of the apex. In particular n^(3/4+o(1)) ranks at spacing n^(1/4+o(1)) can carry any c<1/8.

This combines the [short interior geometric-walk comparison](https://github.com/eliottcassidy2000/math/commit/7f4daa59b6c0c827e98af61269a6d11844c2258b) with the [marked-CRT period](https://github.com/eliottcassidy2000/abstract-structures/commit/92032279e163e1e7f0000a160219b50c62266e47) and improves the range of the [previous grid packet comparison](https://github.com/eliottcassidy2000/math/commit/de029fc3e6a1e01890cebe597a4ed5ffd73e398c) at δ<4/5. The change is to mix only over the last n^γ successes of each grid gap, then sum relative entropies, not TV errors, over the grid. No optimality of this tradeoff is asserted.

## Short windows and the wheel label

Put P=2^floor(δ log₂ n), k=floor(c log₂ n), and choose
```
2c < γ < min(δ,(1+δ)/3),     H=ceil(n^γ).
```
For each grid rank r, expose the true tape through rank r−H. It is later than the previous grid rank and later than every proper binary submask of r (the latter is at most r−P). Set Qbar to the maximum wheel modulus up to 2n², which is n^o(1) in this model. The next L=ceil(H log² n) candidate sites in a single block lie within B=(L+1)Qbar=n^(γ+o(1)) integer positions.

Discard grid ranks r whose r−H is within n^(3/4) of the expected number of retained sites up to a block boundary below 2n². This costs O(log n (n^(3/4)/P+1)) ranks, negligible compared with n/P. For a remaining r, the event that the revealed start g_(r−H) exceeds n² or lies within B of the next boundary has probability exp(−n^κ) for some κ>0, by the same Bernoulli tail argument as for the [subpolynomial grid](https://github.com/eliottcassidy2000/math/commit/7f4daa59b6c0c827e98af61269a6d11844c2258b): mean count up to n² is ≫n²/log n, and being within B of a guarded boundary would force a count discrepancy ≥n^(3/4)−B at that boundary. Means far from [n/2,4n] only help. Here γ<(1+δ)/3<2/3, so B is smaller than the guard. Also the start is at least n.

Inside its current block Q, freeze the independent retention probability to p=Q/[φ(Q) log g_(r−H)]. Relative variation on the L candidates is at most B/n, hence the list relative entropy against the frozen list is O(L B²/n²)=n^(3γ−2+o(1)). This bound is conditional on the entire exposed past. Both lists fail to produce H successes within L with superpolynomially small probability, by the lower bound ≫1/log n on each success probability.

For the homogeneous geometric jump, register its eligible-site index modulo
```
T = 2^(k−1) φ(Q) = n^(c+o(1)).
```
Because v₂(Q)=1, a full cycle is in exact bijection with the Cartesian product of wheel units and odd residues modulo 2^k. The modulus of each nontrivial single-step Fourier coefficient is at most exp(−C/T²) uniformly for p≤1/2, using the geometric transform. After H steps the density relative to uniform differs pointwise from 1 by at most T exp(−C H/T²), superpolynomially small. To compare the finite lists, use the same map with a dummy uniform phase on failure; clipping the infinite homogeneous endpoint changes this pointwise relative density by at most T times the failure probability. The same tail events can be discarded from the final coupled sequence.

## Entropy and the re-encoded word

By data processing the real clipped phase has relative entropy at most n^(3γ−2+o(1)) against the clipped frozen law. Adding the uniform log-density comparison just proved gives the same bound against joint uniform wheel unit and odd residue. This is valid for the growing alphabet; it does not rely on squaring a TV error against a tiny individual mass. Replacing the uniform wheel-unit marginal with the real current marginal can only decrease this divergence, by the chain rule. This is a causal averaged statement for the next packet with its current unit marked, not a claim of independence from future wheel labels.

On bad starts substitute fresh independent fair words, an event that occurs only finitely often across bands almost surely. Each new packet, after either the ordinary projection or replacement of its mod-four bit by that bit XOR the known proper-submask parity, thus costs at most n^(3γ−2+o(1)) conditional divergence from the uniform word. The XOR substitution is invertible given the past. With O(n/P) packets, convexity and the entropy chain rule bound the whole-band divergence conditionally on the earlier bands by n^(3γ−1−δ+o(1)). This exponent is negative. Pinsker and conditional maximal coupling yield independent uniform comparison bands with summably small unequal-band probabilities along dyadic n. The model's eventual cap makes the substituted parity bit the true normalized apex from some random rank onward.

## Finite check

The companion code verifies all 2,294 concrete CRT positions across small marked wheels, and 225 geometric-walk Fourier envelopes. This is a finite check of those ingredients, not a simulation of the asymptotic coupling.
```js
// Node.js: check CRT register and Fourier envelope on finite wheels.
function gcd(a,b){return b?gcd(b,a%b):a}
let phases=0,cases=0;
for(const Q of [6,10,30,42,210])for(let k=1;k<=5;k++){
 const units=Array.from({length:Q},(_,i)=>i).filter(i=>gcd(i,Q)===1),M=2**k,T=units.length*(M/2);
 const set=new Set();
 for(let x=0;x<T;x++){
  const u=units[x%units.length],v=(u+Q*Math.floor(x/units.length))%M;
  set.add(u+','+v);phases++;
 }
 if(set.size!==T)throw Error("marked CRT not a bijection");
 for(const p of [.0625,.125,.25])for(const P of [4,16,64]){
   let norm=0;
   for(let j=1;j<T;j++)norm+=(1+2*(1-p)*(1-Math.cos(2*Math.PI*j/T))/p**2)**(-P/2);
   const cap=T*(1+2*(1-p)*(1-Math.cos(2*Math.PI/T))/p**2)**(-P/2);
   if(norm>cap*(1+1e-9))throw Error("Fourier envelope");
   cases++;
 }
}
console.log({phases,cases});

```
