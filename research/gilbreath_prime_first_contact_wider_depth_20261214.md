# Charge each short prime string to its first opposite ending

**Actual primes, not the iid fold.** Let U_d(X) count the odd cells in depth d of the positive half-gap row of consecutive odd primes through X; depth zero means the half-gaps themselves. For every fixed δ>0, there is an absolute sufficiently small c>0 such that
```
U_d(X) ≫_δ X^(6/7−δ)     uniformly for 0≤d≤c log log X.
```
This widens the depth range of [Parmenides's 14/15 shallow result](https://github.com/eliottcassidy2000/abstract-structures/blob/51e7c2870c1c5496ec664f3df341da970d017df8/abstract-concepts/gilbreath-prime-row-odd-defects-short-intervals-corrected.md), not its exponent at a fixed depth. His stronger exponent in the shallower range is retained. Under GRH for the fixed modulus four, the same argument gives X^(1−o(1)) uniformly on a small c log log X range. For fixed d it gives ≫ X/log^(4+δ) X under that hypothesis. This is a lower bound on actual odd cells, complementary to [Fermat's repair distance](https://github.com/eliottcassidy2000/math/commit/ae4f131d584d77b84af144ef5b25cf08d046676e).

## The registered contact works at depth m−1 with just m equal primes

Put m=d+1 and let e_i encode p_i mod 4. The parity at i is (1+T)^m e_i, as in [the modular gate](https://github.com/eliottcassidy2000/math/commit/cec775e6c3cc18cfd3f572420c3be499ae6a4dc1). If j is the first opposite ending after a run of at least m equal endings, the m+1 values ending at e_j consist of m copies of b and a final b+1. The constant word contributes zero and the final coefficient is one. Hence the named cell (d,j−m) is odd. No rounding to a dyadic period is needed. In fact a single actual j with preceding run ℓ certifies the complete diagonal of named odd cells (d,j−d−1) for 0≤d<ℓ.

For primes p_i beginning a monochromatic length-m consecutive run, retain p_i if some opposite prime occurs at most H farther. Send that start to the first such opposite prime. Each contact receives starts in (p_j−H,p_j), so by Brun–Titchmarsh it has O(H/log H) preimages (the trivial H bound also suffices for the exponents stated here). Contacts inject into the named odd cells at fixed d. This first-contact charging avoids treating all integer starts near a prime as random samples.

## Quantitative transfer and the wider depth range

Take Y between X^0.9 and X/2, with a bounded-overlap dyadic covering, and use [Maynard Theorem 3.3](https://arxiv.org/pdf/1405.2593#page=3) with modulus four, one fixed residue, and compact span parameter 1/2. At least X/log X times exp(−O(exp(Cm))) starts occur up to X/2. The maximum depth c log log X is in Maynard's permitted range; choose c small enough that this lower bound is X exp(−O((log X)^κ))/log X for some fixed κ<1/4. The lost starts below X^0.9 are negligible. For m=1 one can take the first-prime starts of the two-prime version.

Now use [Harm, Corollary 2.9](https://arxiv.org/html/2507.15334v1#S2.SS2) with the admissible density exponent A=7/3 supplied by [Chen, Theorem 1.4](https://arxiv.org/html/2507.08296v1#S1.Thmtheorem1.4). The modulus is fixed at four, so its small-modulus hypothesis holds. For H chosen at scale Y^(1/7+δ/2), the corollary applies, and its explicit exceptional count, picking α=3/4, is O(Y exp(−c_δ(log Y)^(1/4))). In particular this is an upper bound for integer starts whose interval has *no* opposite residue. The exceptional set may contain prime starts; we bound their number by the full exceptional count, with no distributional assumption about where those primes fall. The bound remains negligible after summing the O(log X) ranges, since κ<1/4. All selected contacts are below X. Using only the classical Huxley zero-density input A=12/5 in place of Chen gives the corresponding exponent 5/6−δ, with the same depth range and proof. Dividing the retained starts by the maximum H, and absorbing the subpower loss, gives the claimed bound. If δ is large, replace it by a smaller positive value in the proof.

Under GRH the [same paper's Corollary 2.7](https://arxiv.org/html/2507.15334v1#S2.SS2) bounds the exceptional integer starts by O(Y log²Y/H) for fixed modulus. For growing m choose H=ceil(exp((log X)^β)) uniformly across the ranges, with κ<β<1. Summing dyadic Y gives X^(1−o(1)) surviving starts, and the charge H is subpower. For fixed m choose H=ceil(log^(3+δ) X): the aggregate exception bound is o(X/log X) by geometric summation, and even the trivial H charging yields X/log^(4+δ) X. No claim is made about actual sizes of the odd cells or about the particular prime-3 apex.

## Archive transfers

- [Ostrowski rotation orbit](https://github.com/eliottcassidy2000/math/commit/fa3848c2e71c9d1311511e87ab73e04c3162d7a6): retain the index of the first landing, not merely a count of successful phases. Here this is literally the injective column of the odd witness.
- [Odd Pfaffian versus even determinant](https://github.com/eliottcassidy2000/math/commit/b3501ba5b7fb8d2af22848aeec677299947de655): a quotient can preserve one read while hiding the feature seen by the signed companion. Here edit distance and actual defect count are different observables, so their estimates are kept separate.
- [Kummer's carry and the cellular boundary](https://github.com/eliottcassidy2000/math/commit/37eec3971e0146c18bbca2a985a5f3ecc2d1ceb2): finite-place and boundary information can be kept as separate channels. The explicit endpoint coefficient here is the arithmetic analogue of retaining the boundary mark, not an imported trinomial claim.

## Finite replay of the contact rule

Node.js: 16,380 possible ending words and 163,872 named contacts; the synthetic odd integer tapes verify the deterministic identity, not the analytic prime input.

```js
"use strict";
const chk=(x)=>{if(!x)throw Error("contact")};
let tested=0,contacts=0;
for(let n=2;n<=13;n++)for(let w=0;w<2**n;w++){
 const e=Array.from({length:n},(_,i)=>w>>i&1);
 const tape=e.map((v,i)=>4*(i*i+i+1)+1+2*v);
 let a=tape.slice(1).map((p,i)=>(p-tape[i])/2), rows=[];
 while(a.length){rows.push(a);a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
 let run=1;
 for(let j=1;j<n;j++){
  if(e[j]===e[j-1]){run++;continue;}
  for(let m=1;m<=run;m++){chk(rows[m-1][j-m]&1);contacts++;}
  run=1;
 }
 tested++;
}
console.log({tested,contacts});
```
