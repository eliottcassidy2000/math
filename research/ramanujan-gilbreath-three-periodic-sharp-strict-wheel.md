# Three-periodic strict gap tapes: exact wheel cutoff

The [sharp integer strictness construction](https://github.com/eliottcassidy2000/math/blob/76ff6e22fcdb2b350202acf4d210b32252afe660/research/ramanujan-gilbreath-bounded-gap-quadratic-excess-sign-packing.md) repeats half-gaps (1,m−1,m), where m≥P for a strict P-gap prefix (at m=P take a suitable phase). Its largest gap is 2m. A growing *small* prime wheel can still be passed with largest gap (2+o(1))P. In contrast, full endpoint admissibility in this same three-periodic family forces the smallest possible m to be
```
exp((2/3+o(1))P).
```
This is about this family only. Neither a prime occurrence nor a general lower bound on admissible strict tapes follows.

## Exact residue rule, including the boundary prime

In unshifted coordinates the endpoint offsets are
```
F(3j)=4mj, F(3j+1)=4mj+2, F(3j+2)=4mj+2m.
```
A phase simply chooses a consecutive interval of P+1 endpoint indices. Among them let L be the number not congruent to 1 mod 3, and q=P+1−L the number that are. The L main offsets are a single consecutive arithmetic progression of step 2m, because the long gap and the two short gaps have the same total. For an odd prime p dividing m the whole set uses at most two residues, so passes. For an odd p not dividing m and p≤L, the main progression alone covers every residue, so fails.

For p>L, normalize the main progression to 0,...,L−1 by an affine coordinate change modulo p. The q extra offsets have step 2. If p≥L+2, their possible index differences are at most q−1 < (p−1)/2 (use 2q−1≤L+1). Two extras therefore cannot occupy consecutive cyclic residues: step 2 takes at least (p−1)/2 steps to give ±1 modulo p. The complement of the main progression contains at least two consecutive residues, so the extras cannot cover it. The only exceptional prime above L is **L+1**, if prime: it fails precisely when an extra meets the sole missing main residue. In the unshifted phase, m≡1 mod that prime guarantees success. Indeed the extra offsets normalize to 2j+1, and hitting −1 would require j=−1 mod p, outside the measured interval.

The strictness argument uses the repeated triple {1,t−1,t} at depth m−t. For m>P strictness holds at every phase. At m=P choose a phase that does not truncate the penultimate row to its two equal entries.

## Quantitative wheel consequences

For a wheel of odd primes up to y≤floor(2(P+1)/3), all phases have L≥y, so the wheel passes if and only if its primorial Q divides m. The sharp wheel-compatible largest gap *within this family* is therefore 2Q ceil(P/Q), choosing a strict phase if m=P. With y=(1−ε)log P and 0<ε<1 this is 2P+o(P), by the [prime number theorem in Chebyshev theta form](https://www.math.lmu.de/~forster/v/ann/annth_11.pdf). This produces strict, wheel-compatible integer tapes right at the scale of the bare strictness bound, not consecutive primes.

For full admissibility the product of all odd primes ≤L divides m; L=2P/3+O(1). Conversely take the unshifted phase, impose that divisibility and, when needed, m≡1 modulo the single extra prime L+1. CRT gives an m>P at most P+Q(L+1), where Q here is the product of odd primes ≤L. This matches the first-order lower bound on log m. The exact screen shows why a near-bare-peak periodic tape can pass many small primes yet cannot pass the full wheel without changing its scale.

```js
function primes(P){return Array.from({length:P-2},(_,i)=>i+3).filter(p=>Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d));}
let checks=0;
for(let P=3;P<=70;P++)for(let m=P;m<=P+55;m++)for(let f=0;f<3;f++){
 const F=j=>4*m*Math.floor(j/3)+[0,2,2*m][j%3];
 const X=Array.from({length:P+1},(_,j)=>j+f);
 const R=X.filter(j=>j%3!==1),V=X.filter(j=>j%3===1),L=R.length,q=V.length;
 for(const p of primes(P+1)){
  const fail=new Set(X.map(j=>F(j)%p)).size===p;
  const predict=m%p!==0&&(p<=L||(p===L+1&&new Set(V.map(j=>F(j)%p)).has((F(R[0])+2*m*L)%p)));
  if(fail!==predict)throw [P,m,f,p,fail,predict];
  checks++;
 }
}
if(checks!==122640)throw Error("case count");
```

**Archive transfer.** The [right-ramp wheel calculation](https://github.com/eliottcassidy2000/math/blob/9dd71d07faa1cd570da8a41b937176e3acd48c0e/research/gilbreath-right-ramp-complete-residue-wheel-density.md) uses a quadratic image plus a few marked residues; here the two geometric rails become one interval plus a step-two progression after normalization. The [positive-box width constraint](https://github.com/eliottcassidy2000/math/blob/3b6aaebdc0aabae8da61bafa994152a0cdd29227/research/gilbreath-short-gap-one-sinc-kernel-linear-degree-width-fence.md) supplies a separate frozen-model distinction: satisfying a divisibility condition need not pay for physical capacity. Here it is the set of primes included in the screen that determines whether the same elementary strict pattern has small or exponentially large gap cost.
