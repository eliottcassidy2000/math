# Erdős #49: full sparse multiplier families have only bounded startup surplus

**PROVED (restricted family).** This extends the *scope of the matching* in the [small-cofactor local Hall argument](riemann_erdos49_small_cofactor_local_hall_capacity_20261211.md) in a different direction: no upper cutoff on the ratio of the cofactor to the prime, no ordering assumption on the chosen composites, and no requirement that the multipliers be a finite set. The price is a global reciprocal-density gap. This is not a solution of [the exact Conjectures.io problem](https://conjectures.io/problems/erdos49-erdos-49-variants-primes-maximal).

Let \(D\subseteq\{2,3,\ldots\}\) satisfy
\[
 S=\sum_{d\in D}1/d<1,\qquad
 \sum_{d\in D}(\log d)/d<\infty,\qquad
 \sup_{d\in D}\varphi(d)/d\le 1-\delta\quad(\delta>0).
\]
Allow the primes and every \(dq\) with \(d\in D\) and \(q\) prime, including \(q\le d\) and \(q\mid d\). Let \(T_D(N)\) be the longest strictly increasing totient chain in this restricted family up to \(N\). Then \(T_D(N)-\pi(N)\) is eventually constant. In fact, there is a single injection from all sufficiently large allowed composites to their blocking primes, independent of any choice of chain. Finite \(D\) only needs the first displayed inequality. An infinite example missing from the small-cofactor cutoff is \(D=\{2^a3^b:a\ge2,\ b\ge0\}\): its reciprocal mass is \(3/4\), it has a finite reciprocal log moment, and all its elements are even. The example includes uncapped powers-of-two multipliers from \(4\) onward, not the whole critical dyadic family.

## Proof

Fix \(0<\eta<\delta\), and for a composite \(x\) use the bank \([(1-\eta)x,x)\). Because every prime divisor of its multiplier also divides \(x\), \(\varphi(x)/x\le1-\delta\), even if \(q\mid d\). Thus every prime \(p\) in the bank has \(p<x\) and \(\varphi(p)=p-1\ge\varphi(x)\) for all sufficiently large \(x\), since \((\delta-\eta)x\ge1\). So no prime in the bank can coexist with \(x\) in a strict chain.

The prime number theorem gives \((\eta+o(1))x/\log x\) primes in the bank. Meanwhile, the number of permitted composites in the same bank is at most \((\eta S+o(1))x/\log x\). To see the latter bound, count representations \(dq\), rather than distinct integers. For each fixed \(d\) the normalized count tends to \(\eta/d\). For \(A<d\le\sqrt x\), use \(\pi(x/d)\ll x/(d\log x)\) uniformly, so the normalized tail is bounded by an absolute constant times \(\sum_{d>A}1/d\). For \(d>\sqrt x\), count all positive integer \(q\le x/d\); this contributes at most
\[
 x\sum_{d>\sqrt x}1/d
 \le \frac{2x}{\log x}\sum_{d>\sqrt x}(\log d)/d=o(x/\log x).
\]
Take \(A\to\infty\). Endpoint conventions contribute nothing to the limit: the fixed-\(d\) PNT counts admit either convention and both tail estimates already count inclusively.

Process the allowed composites in increasing order above a fixed cutoff. If an earlier assignment used a prime in the current bank, its associated composite must also lie in that bank: it is larger than its prime and smaller than \(x\). There are therefore fewer prior assignments in the bank than available primes, once \(x\) is large enough. Assign any free prime. The injection charges each selected large composite to a distinct prime absent from the same chain, so the surplus is uniformly bounded by the finite cutoff. It is nondecreasing in \(N\): at a composite cutoff the baseline stays fixed, and at a prime cutoff both the optimum and the baseline rise by exactly one. For the latter, append the new prime, whose totient strictly exceeds that of every smaller allowed integer. Hence the integer surplus stabilizes. One may also include \(1\) without changing the maximum for \(N\ge2\), by replacing it with \(2\) when used.

The strict gap \(S<1\) is a sufficient condition, not a sharp classification. At \(S=1\), this leading-order bank count has no margin. In particular the argument says nothing about the critical family of all dyadic cofactors, nor does it assign a blocker to a prime square in an empty square-scale bank. The use of linear-length banks is what lets the proof use only the ordinary prime number theorem, rather than a theorem about shrinking windows.

## FINITE-EXACT: independent unrestricted control

This direct sieve and patience-sorting replay checks every \(2\le N\le20{,}000{,}000\), *without* restricting the composites. It is a bounded control, not a proof of the catalog conjecture. The lower-bound binary search maintains the minimum possible ending totient for each strict chain length. In particular equal totients replace a tail rather than extending one. The output is 19,999,999 checked cutoffs and length 1,270,607 at the endpoint. [Tao's theorem](https://arxiv.org/abs/2309.02325) proves the asymptotic, not this catalog problem's exact equality.

Run the following in Node.js (or another JS engine with typed arrays).

```js
const max=20_000_000;
const phi=Uint32Array.from({length:max+1},(_,n)=>n);
for(let p=2;p<=max;p++)if(phi[p]===p){
 for(let n=p;n<=max;n+=p)phi[n]-=phi[n]/p;
}
const tails=new Uint32Array(max+1);
let length=0, pi=0, checks=0;
for(let n=1;n<=max;n++){
  if(n>1 && phi[n]===n-1)++pi;
  let l=0,h=length;
  while(l<h){const m=(l+h)>>>1;if(tails[m]<phi[n])l=m+1;else h=m;}
  tails[l]=phi[n]; if(l===length)++length;
  if(n>=2){++checks;if(length!==pi)throw Error(JSON.stringify({n,length,pi}));}
}
console.log({max,checks,length,pi});
```
