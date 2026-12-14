# Counting Pell collision fibers by divisor sums and by residue density

**Scope.** This refines the complete [inverse Pell ladder](https://github.com/eliottcassidy2000/math/blob/d64eb07d9dcb6d354709cd06caca73935f34e5ee/research/erdos_straus_complete_pell_rays_for_double_type_ii_rows_20261214.md) and its [extension to numerators 2 and 3](https://github.com/eliottcassidy2000/math/blob/38e47b80bf9fd91f55c528358c7a241341f5f6b9/research/erdos_straus_pell_ladder_low_numerators_and_second_term_20261214.md). We count nonbase doubled **(row, residue)** pairs. A probability statement below concerns uniform residues in the inverse limit, not the distribution of ordinary primes as the window grows. Neither proves existence of a first witness in Erdős–Straus.

## One integer parameter gives exact counts

Fix numerator m≥2. Write h=H²b (b squarefree), B=m²h, and t=Mv where M=mH in the Pell ladder. Its recursion and row become
```
(s_0,v_0)=(1,1);
s_(j+1)=s_j+Bv_j;  v_(j+1)=v_j+s_(j+1);
Y_j(h)=mh s_j v_j.
```
For every (j,h) there are exactly τ(h) doubled residue classes, from the divisors g|h in the classification. These remain distinct even if two parameter choices reach the same row: a repeated class would have at least three divisors or give the same uniquely reduced pair. Keeping j and g thus counts classes, not just rows.

Let N_j(K) be the largest h with Y_j(h)≤K, or zero. Both s_j and v_j are monic degree-j polynomials in B with nonnegative coefficients, so the admissible h form an initial interval. With D(x)=Σ_(h≤x) τ(h), the **exact** total including the base is Σ_(j≥0) D(N_j(K)). The first three cutoffs are the inverse positive cutoffs of
```
mY_0=B;
mY_1=B(B+1)(B+2);
mY_2=B(B²+3B+1)(B²+4B+3).
```
For example, at m=2, K=40000 the three cutoffs are 20000, 10, 2. The nonbase subtotal is D(10)+D(2)=30. The quintic tier is already observable at this cutoff.

## A separate quintic correction

Put X_j=(K/m^(4j+1))^(1/(2j+1)). For each fixed j, N_j=X_j+O_(m,j)(1): the monic polynomial mY_j is B^(2j+1) times 1+O_j(1/B). Also N_j≤X_j for all j. Since B≥m²≥4, only O_m(log(2K)) tiers are nonzero. The total of tiers j≥3 is O_m(K^(1/7) log(2K)): bound j=3 separately with D(N_3)=O_m(K^(1/7) log(2K)); j≥4 each contributes O_m(K^(1/9) log(2K)), and the additional log is absorbed by the power difference.

If E_m(K) counts all nonbase doubled classes, then
```
E_m(K) - D(N_1(K))
 = X_2 log X_2 + (2γ-1) X_2 + O_m(K^(1/7) log(2K)).
```
Indeed the hyperbola formula D(x)=2Σ_(d≤√x) floor(x/d)−floor(√x)² gives x log x+(2γ−1)x+O(√x), and rounding the quintic cutoff moves this expansion by O_m(log(2K)). We subtract the **exact** cubic divisor sum: using only its elementary asymptotic would leave a K^(1/6) error, which hides the stated seventh-degree remainder.

## Haar tail: rare classes also rarely hit

For one compatible uniform profinite integer P, let Z_{>K} count nonbase doubled rows Y>K selected by the residue of P mod mY−1. If e_m(Y) is the number of nonbase classes in the row, linearity and monotone convergence give
```
E Z_{>K} = Σ_(Y>K) e_m(Y)/(mY−1).
```
Within any one row the different classes are disjoint; across rows no independence is presumed. The first inverse cutoff and the hyperbola estimate imply
```
E_m(x)=a x^(1/3)((log x)/3+log a+2γ−1)+O_m(x^(1/5)log(2x)),
a=m^(−5/3).
```
Here tier 2 has O_m(x^(1/5)log(2x)) classes and later tiers are smaller. By partial summation, replacing 1/(mY−1) by 1/(mY) changes the tail by O_m(K^(−5/3)log(2K)). The main integral is
```
(1/m) [−E_m(K)/K + integral_K^∞ E_m(x)/x² dx].
```
Substitution gives
```
E Z_{>K} =
 (a/m) K^(−2/3) ((log K)/6 + (log a+2γ−1)/2 + 3/4)
 + O_m(K^(−4/5) log(2K)).
```
In particular almost every such compatible residue has only finitely many nonbase doubles, and its probability of having any beyond K is O_m(K^(−2/3)log(2K)) by the first moment. This is not a statement about every prime, and the calculation does not bound sites where no divisor hits.

## Replay

The direct divisor scan compares 320,000 rows against the one-parameter summatory formula, including the quintic tiers at m=2,3.

```js
function tau(n){let k=0;for(let d=1;d*d<=n;d++)if(n%d===0)k+=d*d===n?1:2;return k;}
function D(n){let a=0,r=Math.floor(Math.sqrt(n));for(let d=1;d<=r;d++)a+=Math.floor(n/d);return 2*a-r*r;}
function div2(y){
 let A=[1],n=y; for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++;}const B=A.slice();for(let j=1,v=p;j<=2*e;j++,v*=p)for(const a of B)A.push(a*v);}
 if(n>1)for(const a of A.slice())A.push(a*n,a*n*n);return A;
}
// t/M = v. The recurrence has only the single integer parameter m²h.
function strata(m,K){
 const N=[];
 for(let h=1;m*h<=K;h++){
  const B=m*m*h; let s=1,v=1,j=0;
  while(m*h*s*v<=K){N[j]=(N[j]||0)+1;s+=B*v;v+=s;j++;}
 }
 return N;
}
let rows=0;
for(const m of [2,3,4,5,6,7,8,9]){
 const K=40000,N=strata(m,K);
 let extra=0;
 for(let Y=1;Y<=K;Y++){
  const R=new Map(),q=m*Y-1;
  for(const d of div2(Y)){const a=d%q;R.set(a,(R.get(a)||0)+1);}
  for(const c of R.values()){
   if(c>2)throw Error("triple");if(c===2)extra++;
  }
  if(Y%m===0)extra-=tau(Y/m);
  rows++;
 }
 const n1=N[1]||0,B=m*m*n1;
 if(n1&&B*(B+1)*(B+2)>m*K)throw Error("floor");
 const b=B+m*m;
 if(b*(b+1)*(b+2)<=m*K)throw Error("next");
 if(extra!==N.slice(1).reduce((a,n)=>a+D(n),0))throw Error("strata");
 console.log({m,N,extra});
}
console.log({rows});
```

Atlas crossings: [divisor symmetry and unit quotients](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md) retains the multiplicative mark; [fixed short ledgers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) retains the fiber before counting. The [glued-chessboard scaffold](https://github.com/eliottcassidy2000/math/blob/ef1c5e80bf29692cd8ee1f30eb75762380ac13d9/05-knowledge/results/glued_chessboard_rings_scaffolds_20261006.md) is another instance where counting sheets without the mark forgets legal continuation. These are mechanism comparisons, not transfers to first-witness coverage.
