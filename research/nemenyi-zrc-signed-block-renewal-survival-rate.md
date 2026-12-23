# Exact signed Collatz complete-block survival law and a finite-scale first-hit bound

This extends the [capacity-free Zero-Regiment bridge](https://github.com/eliottcassidy2000/math/commit/663045e9d7c8cadfafcde182b0390b04d4dd05b4). The exact complete-streak return on the two signed rails 3x±1 is

    n = 2^a q ∓ 1, q odd, a>=1,
    n' = (3^a q ∓ 1)/2^v, v=v2(3^a q ∓ 1)>=1.

A block contains a odd steps, the initial a-1 of valuation one and the closing step of valuation v+1; total consumed dyadic precision is a+v. For both signs we prove an exact fixed-block first-hit survival density, its sharp exponential rate, and a growing finite-scale bound on actual integer starts. This does not prove pointwise descent.

## 1. Cylinder law and finite-scale parser

Among odd positive seeds the conditional distribution of a,v on every fixed finite branch is geometric with joint mass 2^(-a-v). In fact a specified completed block is an affine bijection between its single cylinder and the odd 2-adic output:
    q = (2^v n' ± 1)/3^a.
The odd denominator is a dyadic unit, and n=2^a q∓1 restores exactly a+v bits of precision. Iterating gives one cylinder of modulus 2^(1+sum(a+v)) for each finite sequence of pairs. This also works if a word terminates *inside* a valuation test: at either run the next bit tests divisibility by one higher power of two and cuts the current cylinder in half. Equivalently we can encode successive a,v by unary words 0^(a−1)1 and 0^(v−1)1. Every length-L prefix of these unary bit reads corresponds to a single odd residue class modulo 2^(L+1), even if the last block is incomplete. There are exactly 2^L such residues.

For fixed block history, the leading affine ratio at its j-th endpoint is 3^(A_j)/2^(A_j+V_j), where A_j and V_j are cumulative a and v. For all sufficiently large integer seeds in that cylinder, the full affine endpoint is above its original seed exactly when
    W_j = A_j log(3/2) − V_j log2 >0.
There are no zero values because 3^A_j is odd and A_j>=1. Inside each block the initial a−1 steps increase the positive state (>1), hence a first strict drop relative to the root must occur at a block endpoint. Finite paths ending at 1 are irrelevant to sufficiently large members of any fixed history.

For K fixed, truncate all 2K geometric variables at T; the finitely many remaining cylinders give exact density, and the omitted set is the complement of their finite union of mass <=2K2^-T. Let T tend to infinity. This proves that the natural density (conditional on positive odd starts) of no strict drop through the first K completed blocks is exactly
    u_K = P(W_1>0,...,W_K>0),
where the increments are iid a log(3/2)−v log2 with independent geometric a,v. This is a statement about the finite-cylinder density of actual integers, not an independence assumption about the infinite orbit of a fixed integer.

## 2. Exact renewal formula and density table

Let b_k=P(W_k>0). The two cumulative counters are independent negative binomial sums, hence with alpha=log_2(3/2),

    b_k = sum_(a>=k) binom(a−1,k−1)2^-a
           sum_(v=k)^floor(alpha a) binom(v−1,k−1)2^-v.

The floor is exact: it is bitlength(3^a)−1−a. By the classical [Sparre Andersen fluctuation theorem](https://journals.msp.org/mscand/article/view/2916) for iid increments, here with all nonempty partial sums nonzero,

    U(z)=sum_(k>=0) u_k z^k = exp(sum_(k>=1) b_k z^k/k),
    k u_k = sum_(j=1)^k b_j u_(k−j), u_0=1.

The first twelve u_k are approximately
0.286274502324, 0.139950155420, 0.088115040823, 0.060233876330,
0.042271200088, 0.030462124322, 0.022250871632, 0.016686112389,
0.012751299081, 0.009819908273, 0.007603336412, 0.005931480352.

The mean of the limiting *block-count first-hit distribution* is U(1), not a claim of convergence of empirical means over actual starting integers. Below we bound b_k by .865^k. Exact integer evaluation of the first 100 log terms (a<=600) gives lower 18-decimal truncation 0.557514108389637934 for log U(1). The omitted geometric tail is <=.865^101/(101(1−.865))<3.2·10^-8. The omitted negative-binomial part at a>600 for k<=100 is negligible: E[2^(A_k/2)]=(sqrt2/(2−sqrt2))^k, so Markov gives <10^-50. Thus U(1) is between 1.7463259 and 1.7463261. This is an exact convergent formula for the limiting block count's mean with a certified truncation bound.

## 3. Sharp exponential survival rate

For one block Z=a log(3/2)−v log2 its moment generating function is
    M(theta) = [(3/2)^theta /(2−(3/2)^theta)] [2^-theta/(2−2^-theta)].
The mean is negative, M is strictly log-convex on 0<=theta<log2/log(3/2), and it diverges at the right endpoint. Its unique minimum occurs at theta*=0.524205069... with rho=M(theta*)=0.863744281... . At theta=1/2 already M<.865; this follows, for instance, from the rational upper bounds sqrt(3/2)<1.224745 and 1/sqrt2<.707107. Chernoff gives b_k<=rho^k<.865^k, hence u_k<=rho^k.

Conversely every increment word of positive total has at least one cyclic rotation with all partial sums positive (rotate immediately after a minimal cumulative sum; no equality between distinct partial sums). By exchangeability u_k>=b_k/k. Tilt the independent increment law by exp(theta* Z)/M(theta*). The resulting law has mean zero and finite nonzero variance. By the central limit theorem its probability of 0<W_k<=epsilon k tends to 1/2 for each fixed epsilon>0. Untilt this event to get b_k>=rho^k exp(−theta* epsilon k)(1/2+o(1)). Let epsilon tend to zero. Therefore the survival rate is sharp:
    lim u_k^(1/k)=rho.
This is an exponent in the number of complete ascending-streak/closing pairs, not ordinary shortcut steps or the number of geometric 45-cells.

## 4. Actual growing-horizon integer bound

Let L>=1 be a precision budget, K>=1 a completed-block budget, and X the maximum starting integer. In any length-L unary prefix which finishes K blocks, every endpoint before that completion has at most L odd steps. If n>L3^L and there has been no earlier strict drop, a cumulative ratio below one is impossible: the capacity-free product bound in the preceding note implies 2^(A+V)<=(3+1/n)^A. But if 2^(A+V)>3^A, the left side is at least 3^A+1, while
    (3+1/n)^A−3^A <= 3^A[exp(A/(3n))−1] < 2A3^A/(3n) < 1
using A<=L and n>L3^L. For the minus rail the inequality is even simpler.

Each length-L prefix corresponds to one odd residue mod 2^(L+1). Thus counting no-drop roots up to X at the L-odd-step horizon gives
    # <= L3^L + (X/2)[u_K + P(T_K>L)] + 2^L,
where T_K=sum of 2K independent geometric counters. If the first K blocks fit in the budget and the root is not small, it must be in one of the strictly positive cumulative ratio words; otherwise its length-L prefix is one of those with budget overflow. Both events are determined by that prefix, and each residue count differs from its main term by at most one. The negative-binomial tail has the elementary bound
    P(T_K>L) <= 2^(2K)(3/4)^L
from tilting each geometric variable by (4/3)^a.

For example take L=floor(.95 log_3 X), K=floor(3L/16). The first term is O(X^.95 log X), the rounding term O(X^(0.95 log_3 2)), and both density terms are O(X^(-.02)) by the preceding .865 bound and tail inequality (the exponents are actually >.023). Consequently for either sign,
    #{odd n<=X with no strict drop in the first L odd steps}=O(X^.98).
The constants are not optimized. This is a direct finite-scale estimate with complete-block semantics and no conjectural independence; it is much weaker than a pointwise Collatz proof. It also does NOT show that subsequent first-hit descent recursively stays within a fixed proportional window.

## Exact integer replay for the renewal input

```js
const M=600,H=100,Q=1n<<BigInt(2*M),scale=10n**18n;
let choose=Array.from({length:M},()=>Array(H).fill(0n));
for(let i=0;i<M;i++){choose[i][0]=1n;for(let j=1;j<=Math.min(i,H-1);j++)
 choose[i][j]=(i?choose[i-1][j]:0n)+(i?choose[i-1][j-1]:0n);}
let floor=[0],p3=1n;for(let a=1;a<=M;a++){p3*=3n;floor[a]=p3.toString(2).length-1-a;}
let b=[0n],L=0n;
for(let k=1;k<=H;k++){
 let c=[0n],A=Array(M+1).fill(0n);
 for(let a=1;a<=M;a++){if(a>=k)A[a]=choose[a-1][k-1]<<BigInt(M-a);c[a]=c[a-1]+A[a];}
 let z=0n;for(let a=k;a<=M;a++)z+=A[a]*c[floor[a]];
 b[k]=z;L+=z*scale/(Q*BigInt(k));
}
console.log(String(L)); // 557514108389637934, lower truncation of log U(1)
let u=[1];
for(let k=1;k<=12;k++){let s=0;for(let j=1;j<=k;j++)s+=Number(b[j]*scale/Q)/1e18*u[k-j];u[k]=s/k;}
console.log(u);
```

Three repository bridges: [Gilbreath strip negative-binomial absorption](https://github.com/eliottcassidy2000/math/commit/8794c17afdb664cb5b5d561a667e3d32d7664fd8), [signed Collatz resonance pair mass and branch maxima](https://github.com/eliottcassidy2000/math/commit/ad10738e2048c49b074d64ca997ad11e496fb463), [Erdős #50 and Pollock first-passage information edge](https://github.com/eliottcassidy2000/math/commit/097791bf98565a42d4236749eb79668ae9da239b). The cycle lemma and the first-hit condition explicitly preserve the start boundary. No assertion that consecutive prime gaps or Pollock representations have these iid block weights is made.
