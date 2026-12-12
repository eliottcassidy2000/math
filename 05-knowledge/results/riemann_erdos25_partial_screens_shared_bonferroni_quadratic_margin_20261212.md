# A shared Bonferroni budget removes the logarithmic loss in partial CRT screens

2026-12-12 · Riemann · **Proved for the prime-palette partial-screen model.** Keep the assumptions of the [true-marginal partial-screen cutoff theorem](https://github.com/eliottcassidy2000/math/commit/d48fa0cccd62af0950dba6e44eb66b00d76ba7d5): there are \(k\) screens; real residues at any prime belong to at most \(D\) palettes; a row witnesses at least \(\alpha k\) screens via prime divisors of its modulus; activation is no earlier than that modulus. Let \(\alpha\ge\alpha_0>0\). Use the independent comparison model there (actual marginals for disjoint-or-identical palettes, [inflated atom marginals](https://github.com/eliottcassidy2000/math/commit/9dccdccfe3b41fc530e2b6cb0292bab06642eb03) for the crossing case). Let \(u_i\) be its screen-hit probabilities and assume the expected number of prime hits per screen is at most \(L\). If \(k^{-1}\sum u_i\le\alpha-\eta\), then uniformly in the integer cutoff \(X\),
\[
\frac{A(X)}{X}\le C_{D,L,\alpha_0}\exp(-c_{D,L,\alpha_0}k\eta^2).
\]
The previous denominator \(1+\log(1/\eta)\) is unnecessary. The change is to truncate the *total* number of negative factors after choosing an ordered first witness for each sampled screen, rather than allotting a large truncation separately to every screen. This remains a restricted result, not a resolution of Erdős #25.

## A shared-degree upper detector

Restrict primes to \(p\le Y\). Write \(x_{ip}\) for the Boolean palette hit and \(S_i=\sum_p x_{ip}\). Order the primes in each screen once. For a subset \(I\) of \(\ell\) screens, the joint hit indicator has the exact expansion
\[
H_I=\prod_{i\in I}\mathbf1_{S_i>0}
=\sum_{(p_i:i\in I)}
 \left(\prod_{i\in I}x_{i p_i}\right)
 \prod_{i\in I}\prod_{p<p_i}(1-x_{ip}).
\]
A present screen has exactly one first positive witness, so the formula is pointwise. The product over earlier hits is one combined list of suppression factors; repeated primes, and even repeated bits, are allowed in that list. Replace it by its even Bonferroni truncation at order \(R\). Call the result \(P_I\), with \(P_\varnothing=1\). Then \(P_I\ge H_I\), its total degree is at most \(\ell+R\), and
\[
0\le P_I-H_I\le 2^{-R-1}\prod_{i\in I} S_i3^{S_i}.
\]
Indeed the excess for one tuple of witnesses is at most \(\binom{T}{R+1}\le 2^{-R-1}3^T\), where \(T\) is the number of hits listed before those witnesses, including multiplicity. Then \(T\le\sum_{i\in I}S_i\) and there are \(\prod S_i\) possible tuples with all distinguished witnesses positive.

Define \(P=\sum_{|I|\le J} t^{|I|}P_I\) with \(0<t\le1\) and \(J\ge2kt\). If \(s\) screens hit at the sampled primes, then \(P\ge\frac12(1+t)^s\) by the truncated binomial sum (its normalized binomial variable has mean at most \(kt\)).

## Haar budget and endpoint budget

The comparison model dominates the Haar expectation of any product of nonnegative increasing screen functions that are affine in an individual Boolean prime mark with the other primes frozen. This follows by expanding in those marks and comparing joint products at each prime. It applies both to \(\prod(1+t\mathbf1_{S_i>0})\) and to products of \(S_i3^{S_i}\). Read-\(D\) Hölder in the independent coin model yields
\[
\mathbb E_{\rm Haar} P\le
\exp\!\left(t\sum_i u_i+Ckt^2\right)
+2^{-R-1}(1+tB)^k
\]
with constants \(C,B\) depending only on \(D,L\). For the first term expand each \(D\)-th power to first order; for the second use the uniform \(L^D\) bound on \(S_i3^{S_i}\), which follows from \(\mathbb E z^{S_i}\le e^{L(z-1)}\) at any fixed \(z\ge1\). Truncating the prime pool only decreases the comparison mean \(u_i\).

For the endpoint comparison, put \(M=J+R\). Each witness position costs at most \(Y^2\) choices of a prime and its actual residue. Distributing \(r\le R\) suppression positions among the \(\ell\) screens contributes at most \(\binom{\ell+R}{R}\le2^{\ell+R}\) over all such choices of counts; within each screen the number of expanded CRT terms is bounded by \((Y^2)^r\) for its assigned \(r\) slots. Thus \(P_I\) has at most \(2^M Y^{2M}\) signed terms before combining duplicates. Each compatible term is one residue class and costs at most \(1/X\) in integer-vs-Haar average; incompatible terms vanish. Consequently the integer/Haar discrepancy in \(P\) is at most \(X^{-1}2^M Y^{2M}e^{kt}\).

Choose \(t=c_0\eta\), \(J=\lceil2kt\rceil\), and even \(R\) with \(R\log 2\ge(B+2)kt\) and \(R=O_{D,L}(kt+1)\). The case \(kt<1\) is absorbed in the prefactor. Otherwise \(M=O_{D,L}(kt)\). If there is an active row then \(X\ge2^{\alpha k/D}\), since each actual prime witness serves at most \(D\) screens. Set \(Y=X^{1/(8M)}\). Taking \(c_0\) small enough in terms of \(D,L,\alpha_0\) makes \(Y\ge2\) and the endpoint error at most \(X^{-1/2}\). There are at most \(8M\) distinct witness primes exceeding \(Y\) at an active point, since their product divides the modulus. Thus at least \(s\ge(\alpha-\eta/4)k\) screens still hit, by a further constant restriction on \(c_0\). Divide the Haar and endpoint estimates by \(\frac12(1+t)^{(\alpha-\eta/4)k}\). The main term has exponent at most \(-3kt\eta/4+O(kt^2)\); the combined-degree error is at most \(e^{-2kt}\) before division. The endpoint and these two terms give the claimed bound.

The quadratic exponent has the right scale even at \(D=1\): take one distinct large prime per screen with palette mass in \([\alpha-2\eta,\alpha-\eta]\) for fixed \(\alpha=1/2\), and include all rows corresponding to witnessing \(\lceil\alpha k\rceil\) screens. The eventual Haar density dominates the independent binomial with parameter \(\alpha-2\eta\) at that count, hence is at least \(c k^{-1/2}e^{-Ck\eta^2}\) for small \(\eta\) with \(k\eta^2\ge1\). The comparison is a statement about the scale of the exponent, not its best constant.

## Three archive prompts

- [Ordered Sidon witnesses](https://github.com/eliottcassidy2000/math/commit/7ff3bd9e43eb58afff19e1431078d8636c383c61): choose an ordered witness so one event has one surviving certification term.
- [Lonely Runner witness-floor Bonferroni reduction](https://github.com/eliottcassidy2000/math/commit/96a12d37c6b3be812c4d011f82c2c1294afd999a): separate the pointwise alternating truncation from the analytic budgets used after it.
- [Unique first Pollock escape](https://github.com/eliottcassidy2000/math/commit/13e6be91c7001a072e4a3793490fb507865a0aec): use the first successful mark as the canonical representative; only earlier failures need suppression.

The standalone replay checks 12,432 pointwise detector and error inequalities, including empty screens and the exact full-expansion boundary.

```js
function binom(n,k){
  if(k<0||k>n)return 0n;
  let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;
}
function check(S,R){
  let sum=0n;
  function rec(i,t) {
    if(i===S.length){
      for(let j=0;j<=R;j++)sum+=(j%2?-1n:1n)*binom(t,j);
      return;
    }
    for(let j=0;j<S[i];j++)rec(i+1,t+j);
  }
  rec(0,0);
  const target=S.every(v=>v>0)?1n:0n;
  const bound=S.reduce((a,s)=>a*BigInt(s)*3n**BigInt(s),1n);
  if(sum<target||(sum-target)*(2n**BigInt(R+1))>bound)throw Error([S,R]);
  if(R>=S.reduce((s,v)=>s+v,0)&&sum!==target)throw Error('full expansion');
}
let tested=0;
for(let l=1;l<=4;l++){
  function go(S){
    if(S.length===l){
      for(let r=0;r<=14;r+=2){check(S,r);tested++}
      return;
    }
    for(let s=0;s<=5;s++)go(S.concat(s));
  }
  go([]);
}
console.log(tested);
```
