# Sharp failure tail for unselected Kummer banks with faults

[Shannon's unselected law](https://github.com/eliottcassidy2000/abstract-structures/blob/1d25076c45192d159af5613faf496d8be6d6c3e8/abstract-concepts/kummer-unselected-bank-all-orders-joint-rank-law.md) gives the recoverable group by intersecting the read span with the nuisance annihilator. [Selected fault banks](https://github.com/eliottcassidy2000/math/blob/dfba0ea53b24510eb7e707e7a890b5b16b09e78d/research/kummer-full-recovery-fault-banks-local-code-law.md) ask for the shortest designed bank. Here is the sharp probability for an **unselected** bank at every common character order, including the even quadratic relations.

Let A be a finite abelian group of allowed character rows, C≤A the subgroup of rows necessary for loss-free marked recovery, n the number of independent uniform rows, and t=2e+f for e wrong whole reports and f erasures. Assume C≠0. Call a kernel K relevant if A/K is cyclic and C is not contained in K. Let b be the smallest index of a relevant kernel and M the number of relevant kernels of that index. Then for fixed A,C,t,
```
Pr(failure) = M b^(−n) ∑_(j=0)^t binom(n,j)(b−1)^j
              + O_(A,C,t)(n^(2t)(b+1)^(−n)).
```
In particular the asymptotic leading factor is M(b−1)^t n^t/t!, multiplying b^(−n). In the Kummer application first take the limiting auxiliary-prime density for each n as in Shannon, then let n grow. This is not a finite prime-range uniformity claim.

## Dual witnesses and counting

Two exponent vectors differ by a character of A (equivalently use A's Pontryagin dual). Their marked values differ exactly when the character is nontrivial on C. The difference of their report words is nonzero at exactly the selected rows outside its kernel. Thus faults can hide a marked distinction iff some relevant K misses at most t rows. Necessity and sufficiency of 2e+f follow by erasing up to f differing positions and distributing the remaining disagreements between two possible words, or by the triangle inequality.

For one kernel of index r, the event is exactly r^(−n) ∑_{j≤t} binom(n,j)(r−1)^j. For distinct kernels of minimum index b, simultaneous failure forces all but at most 2t rows into their intersection. That intersection has index at least b+1, since it is a proper subgroup of each. All larger cyclic indices are also at least b+1. The union bound and first Bonferroni correction give the stated remainder. This preserves composite-order aliases rather than assuming independent primary-digit faults.

The minimum index is a prime power: project any relevant character to a primary component on which it remains relevant. If b=p^a, all relevant characters of order dividing b have exact order b by minimality. Kernels of index b have φ(b) generators, hence
```
M = ( |A[b]| − |(A/C)[b]| )/φ(b).
```
Here A[b] is the b-torsion. One can find b by testing the finite divisors of the exponent in increasing order for a positive numerator. For example, A=Z/9 and C=3A give b=9, not 3: order-three witnesses vanish on the marked subgroup. Purely reducing the target modulo three would give the wrong exponent.

For exact finite computation, for each nonempty set S of relevant kernels put
```
P_S(z) = |A|^(-1) ∑_(a∈A) ∏_(K∈S, a∉K) z_K.
```
The sum of coefficients of P_S(z)^n with all exponents at most t is the simultaneous-failure probability for S. Inclusion-exclusion gives the exact bank failure probability, accounting for every overlap, and needs no random-independence claim across witnesses.

## Finite cubic replay

A=F₃³ with the first two coordinates marked has b=3 and M=(27−3)/2=12. Of all 27⁴=531441 ordered four-read banks, **455520** are clean-recovering, **107712** survive one erasure, and **384** survive one wrong report. This replay tests the projective kernel criterion directly:
```js
const A=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
const w=A.filter(x=>(x[0]||x[1])===1);
const v=A.map(x=>w.map(y=>+(x.reduce((a,b,j)=>a+b*y[j],0)%3!==0)));
const counts=[0,0,0];
for(const a of v) for(const b of v) for(const c of v) for(const d of v) {
  const D=Math.min(...w.map((_,j)=>a[j]+b[j]+c[j]+d[j]));
  for(let t=0;t<3;t++) counts[t]+=+(D>t);
}
if(String(counts)!=="455520,107712,384")throw Error(counts);
```
