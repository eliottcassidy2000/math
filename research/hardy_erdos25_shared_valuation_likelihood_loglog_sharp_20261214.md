# Distinct shared-prime tapes have a sharp log-log likelihood distortion

[Parmenides's overlapping-bank transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/fbff47c159b988479838739dcaf68e68f45c7640/abstract-concepts/erdos25-overlapping-ferrers-prime-likelihood.md) gives a bound by any fixed power δ^(1−1/t). Let P be the joint law of the valuation tapes of k≥2 distinct rational anchors at the same Haar integer, and Q their law at independent Haar integers, for fixed k and anchors. Only use a prime for an anchor when that anchor is integral there. For every tape event E with δ=Q(E)>0,
```
P(E) ≤ C δ [log(2+log(1/δ))]^(k−1).
```
The exponent k−1 is necessary for a uniform bound over tape events if all generic primes are observed for all anchors. No claim of sharpness for Ferrers enclosure errors specifically is needed.

**Local factors.** Discard into a finite exceptional bank the primes dividing an anchor denominator or the numerator of an anchor difference, plus the primes at most k. At any other p, at most one valuation can be positive. The likelihood relative to independent tapes is
```
all zero:       (1−k/p)/(1−1/p)^k ≤ 1,
exactly one +:  (1−1/p)^(-(k−1)),
two or more +:  0.
```
Conditional positive depths agree under the two models. At a prime in the finite exceptional bank, choose a depth separating the integral anchors. Joint states below that depth have finitely many possibilities. If an anchor's depth reaches the separating cutoff, every rival valuation is fixed; the deeper geometric tail of that anchor is identical in P and Q after conditioning, so the full local likelihood is bounded. One-sided missing observations can also be obtained by projection from the available full valuation tape.

**Moving moment.** For cutoff y≥max(3,k), the small-prime likelihood has supremum O((log y)^(k−1)) by [Mertens' product theorem](https://math.colgate.edu/~integers/graham17/graham17.pdf#page=1) and the finite exceptional bound. Use moment t=y on the independent factors from generic primes p>y. For each such p,
```
E_Q(L_p^y) ≤ 1+(k/p)((1−1/p)^(-(k−1)y)−1)
           ≤ 1+C_k y/p².
```
The last step uses y/p≤1. The product of these moment bounds is at most exp(C'_k), since Σ_(n>y)n^−2≤1/y. The same bound passes to the infinite tail by the L² martingale construction (or by Fatou on the finite likelihoods). Hölder now gives C(log y)^(k−1) δ^(1−1/y). Choose y=max(3,k,log(1/δ)) to get the claim. This proof controls the dependence on moment order, which a fixed-exponent bound does not.

**Witness for the exponent.** At every generic prime p≤y require exactly one positive valuation, with no restriction elsewhere. This cylinder E_y has Q-probability δ_y=∏_(generic p≤y)(k/p)(1−1/p)^(k−1). On it the finite likelihood is constant, and all unrestricted factors integrate to one. Thus P(E_y)/Q(E_y)=∏_(generic p≤y)(1−1/p)^(-(k−1)) is of order (log y)^(k−1). The prime number theorem gives log(1/δ_y)∼y. Hence the upper-bound order is attained along this sequence. If only some anchors are used at infinitely many generic primes, the upper bound still holds by projection, but this lower witness need not apply.

For two rational Ferrers banks, an independent K-bin rectangle enclosure with Haar error at most 1/K therefore has shared-bank error O(log(2+log K)/K). The finite affine rectangle transfer and original activation are unchanged. This is a Haar bracketing rate, not a finite-X arithmetic discrepancy estimate, and not a solution of unrestricted Erdős #25.

**Replay:** exact integer counts for 2,940 local valuation states at 56 combinations of prime, depth and anchor count.
```js
const ip=(a,b)=>a**BigInt(b);
let levels=0, cells=0;
for(let k=2;k<=5;k++)for(const p of [7,11,13,17,19,23,29])for(const e of [1,2]){
 const M=p**e,P=BigInt(p),hist=new Map(),mar=Array(e+1).fill(0n);
 function val(x){let t=0;while(t<e&&x%p===0){x/=p;t++;}return t;}
 for(let x=0;x<M;x++){
  let z=Array.from({length:k},(_,i)=>val(x-i));
  const s=z.join(",");hist.set(s,(hist.get(s)||0n)+1n);mar[z[0]]++;
 }
 function scan(t){
  if(t.length<k){for(let j=0;j<=e;j++)scan([...t,j]);return}
  const h=hist.get(t.join(","))||0n;
  const q=t.reduce((a,b)=>a*mar[b],1n);
  const nz=t.filter(x=>x>0).length;
  const a=h*ip(BigInt(M),k-1);
  if(nz===0 && a*ip(P-1n,k)!==q*(P-BigInt(k))*ip(P,k-1))throw Error('zero');
  if(nz===1 && a*ip(P-1n,k-1)!==q*ip(P,k-1))throw Error('one');
  if(nz>1 && h!==0n)throw Error('multiple');
  cells++;
 }
 scan([]);levels++;
}
console.log({levels,cells});
```
