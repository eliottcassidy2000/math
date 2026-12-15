# The Roth carry height bound extends through repeated primes

The [squarefree common ghost frame](https://github.com/eliottcassidy2000/absolute-shtuka/blob/19f3fe3b34b5175f3012079f7d8d292c237d3fbd/notes/roth-carry-squarefree-ghost-frame-with-normalized-height.md) leaves prime powers out of the comparison. The same ghosts define integral b_n at **every** n; no extra height constant beyond 3 is needed. Thus repeated-prime and distinct-prime directions share the same normalized norm estimate for this numerator datum.

Let R=Z[X,Y], φ_j substitute X^j,Y^j without changing integer coefficients, and F∈R. Set b_1=F and n b_n=φ_n F−Σ_(d|n,d<n) d b_d^(n/d). For n>1 and L=||F||_1≥2,

    ||b_n||_1 ≤ 3 L^n/n,
    ||n b_n + F^n||_1 = O(L^n/n).

The latter is an absolute uniform estimate as n grows. For a homogeneous form of degree h all b_n have degree nh. On the p-typical projection, b_(p^i) are exactly the coordinates with ghosts F(X^(p^j),Y^(p^j)); these coordinates are not the varying terminal witness.

## Integral at repeated primes

For p^e exactly dividing n, write n=mp^e and apply φ_p to the ghost identity for n/p. The terms with v_p(d)=e already have factor p^e. In the others compare b_d^(n/d) with φ_p(b_d)^((n/p)/d). By reduction modulo p, b_d^p≡φ_p(b_d). If U≡V mod p, then U^(p^s)≡V^(p^s) mod p^(s+1), by iterating the binomial theorem in this ring; this also holds at p=2. Raising to the remaining prime-to-p power preserves the congruence. Thus the difference multiplied by d is divisible by p^e. This proves divisibility prime power by prime power, without inverting coordinates or treating a repeated prime as two distinct marked faces.

## Uniform norm bound and compact exact base check

Write a_n=||b_n||_1/L^n. For odd primes, grouping pure monomial terms with the ghost gives a_n≤1/n. At 2 use a_2≤3/4. For composite n use the majorant
```
n a_n ≤ 1 + 2^(1−n) + Σ_(1<d<n,d|n) d a_d^(n/d).
```
The finite base below covers n<1024, with upper-rounded arithmetic and checks a_n≤min(3/n,3/4). For the infinite induction take n≥1024. Write q=n/d. At 2≤q≤sqrt n, d a_d^q≤3(3/sqrt n)^(q−1), so all these terms sum to <1/3. Above sqrt n, use a_d≤3/4 and at most n terms, each with d<sqrt n. The tail is at most n^(3/2)(3/4)^sqrt n; to avoid the poor initial threshold in this coarse inequality, use the stronger elementary bound
```
Σ_(q>sqrt n, q|n, d>1) d(3/4)^q ≤ 4 sqrt n ·(3/4)^sqrt n.
```
This is <1/50 at n≥1024 by monotonicity in sqrt n. Together with 2^(1−n) the two parts easily fit 3. The bound a_n≤3/4 then follows as well for n≥1024. For the sharper error, take q=2, if present, separately at cost ≤18/n; for q≥3 the same small-quotient geometric sum starts at the second power and is O(1/n). The other tail is exponentially small in sqrt n.

Exact finite base certificate (BigInt, upward rounding):
```js
const N=1024, C=10n**14n, A=Array(N).fill(0n);
const D=Array.from({length:N},()=>[]);
const ceil=(x,y)=>(x+y-1n)/y;
for(let d=2;d<N;d++)for(let n=2*d;n<N;n+=d)D[n].push(d);
function power(x,n){
  let y=C;
  while(n){if(n&1)y=ceil(x*y,C);n>>=1;if(n)x=ceil(x*x,C);}
  return y;
}
for(let n=2;n<N;n++){
  if(!D[n].length) A[n]=n===2?3n*C/4n:ceil(C,BigInt(n));
  else A[n]=ceil(C+ceil(C,1n<<BigInt(n-1))
      +D[n].reduce((s,d)=>s+BigInt(d)*power(A[d],n/d),0n),BigInt(n));
  if(A[n]*BigInt(n)>3n*C || 4n*A[n]>3n*C)throw Error(String(n));
}
```

This uses the [common lift original axes](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0c53c501269b1408e2149d95a278db5663f1d221/notes/roth-prime-blind-repaired-carry-common-mark-height.md) for the distinction between a ghost coordinate and a marked Euler read. The proof only tracks the unrepaired graph datum. It gives no cross-prime bounded witness or arithmetic-surface positivity.
