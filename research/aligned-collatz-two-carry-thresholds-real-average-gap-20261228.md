# Two carry thresholds for aligned 9/8 Collatz survivors and an effective two-place average separation

**PROVED exact finite sumset and energy results; conditional on actual positive infinite survivors for the real-place statement.** No claim of existence or exclusion of a lone survivor.

## 1. Setting and the two places

For aligned Syracuse exponent pairs (1,2),(2,1), the integer register x=(ν+5)/2 obeys

    8 x_(i+1)=9 x_i+ε_i,  ε_i∈{0,1}.

The reduction and real normalization occur in [Finite escape at the Dubickas distance for rational powers](https://rstation.ai/problems/collatz/papers/409), Corollary 2. The latter controls a specified real width, not all aligned integer survivors. Each finite digit word prescribes one residue modulo 8^n,

    x ≡ −Σ_{i=0}^{n−1} ε_i w_i mod8^n,  w_i=8^i/9^(i+1),

where the denominators are units modulo8^n. Denote the bank S_n. The corresponding rational sums of w_i are a different observer; identify neither with positive infinite orbits.

More generally below let p=q+1, q≥2, and w_i=q^i/p^(i+1). Define T_n={Σ ε_i w_i∈Q}, and the residue image S_n mod q^n (the overall minus sign does not affect sums or energy). An ordered r-fold sum is encoded by digit multiplicities a_i∈{0,...,r}, with exactly ∏ binom(r,a_i) tuple lifts.

## 2. Carry-free and first residue collision threshold

For differences d_i=a_i−b_i, define c_0=0 and

    c_(i+1)=(p c_i+d_i)/q.

Congruence of the residue sums modulo q^n is exactly integrality at every carry step; equality of rational sums additionally requires c_n=0 (multiply the cleared difference by p^n/q^n). This follows by successively removing the lowest q-adic term, with p invertible. When r<q, a first differing digit has nonzero |d_i|<q, so no carry can start. Thus |rS_n|=(r+1)^n and ordered energy E_mod=binom(2r,r)^n.

At r=q, the digits0,...,q−1 already hit every residue uniquely, hence **|qS_n|=q^n**. Nonzero carry starts at ±1 with digit difference ±q. For c>0, c_next−c=(c+d)/q >−1 and is integral, so c never decreases; similarly negative carries never increase. For 1≤c≤q−1 the two choices are d=−c and d=q−c, giving hold or increment by one. At c=q the admissible differences −q,0,q give c_next=q,q+1,q+2. Once c>q,

    c_(i+1)−q ≥ (p/q)(c_i−q).

Thus it cannot return to zero. Carry values are UNBOUNDED; e.g. d=q,q−1,...,1,0 yields c=1,2,...,q,q+1. The alternative scaling c→p c does not truncate the values to 0,±p.

For rational sums, uniqueness of all digit words with r≤q follows directly from reducing the last differing coefficient modulo p after clearing p^n: |d|≤q<p. Therefore |rT_n|=(r+1)^n and E_rat=binom(2r,r)^n even at r=q, when the residue bank has genuine carry collisions. At 9/8 this is the 8-versus-9 threshold.

## 3. Second threshold r=p=q+1: exact rational sumset and rational energy

The primitive two-position relation is p w_i=q w_(i−1). Normalize the r=p digit words from high index to low. At each index i≥1 reduce the total digit (input 0,...,p plus incoming carry0 or q) modulo p, passing carry0 or q down to the preceding site. The high-digit canonical values z_i∈[0,p−1] are unique from the rational sum by repeated reduction modulo p, then the first unnormalized nonnegative integer is unique. If no zero occurs in z_(n−1),...,z_1, the only reachable carry from the top is0, and the first coefficient has p+1 choices. At the first zero both carry states become reachable (input0 or p), and thereafter both stay reachable: incoming0 supplies every canonical digit with outgoing0, incoming q supplies every digit with outgoing q using input z+1≤p. The first coefficient then ranges over [0,p]∪[q,q+p]=[0,2p−1], i.e. 2p choices. Thus

    |p T_n| = (p+1)q^(n−1)+2p(p^(n−1)−q^(n−1))
            = 2 p^n−q^n,
    |p S_n| = q^n.

This counts actual rational values and residue fibers, not formal words.

For exact equality of rational sums, a carry path must finish at0. At r=p, once |c|≥2, it cannot decline in magnitude: c≥2 implies (c+d)/q≥(2−p)/q>−1. Accordingly the only final-zero path states are 0,±1. Let W_d=binom(2p,p+d), obtained by counting the two multiplicity choices with difference d. Combine the weights of +1 and −1 into one state; from zero, d0 gives W0 and d=±q gives 2W_q=4p. From ±1, opposite d=∓p returns zero weight1, d=∓1 holds with W1, any larger outgoing state can never return. Hence

    ordered rational p-fold energy
      = (M^n)_(0,0), M=[[binom(2p,p),1],[4p,binom(2p,p−1)]].

For q=8,p=9 this is [[48620,1],[36,43758]]. Exact residue energy includes *all* final carry states, not only zero; the unbounded monotone carry DP computes it without treating the two places as equal. The distinction also explains why finite rational equality first fails at 9, not8.

## 4. Actual eight-average relations have a nonzero limiting real defect

Now suppose x,y₁,…,y₈ are genuine positive integer infinite survivors of the aligned recurrence at q8,p9, with Σ y_j=8x. Define the real lift

    L(u)=lim_(t→∞) (8/9)^t u_t
        =u+Σ_(i≥0) ε_i 8^i/9^(i+1).

It lies strictly between u and u+1: an eventually all-zero or all-one digit tail forces the positive integer u_t or u_t+1 divisible by every power of8, impossible. In particular each surviving center digit value occurs infinitely often.

Put c_t=Σ y_(j,t)−8 x_t, d_t=Σ ε_(y_j,t)−8 ε_(x,t). The same carry equation holds exactly, c_0=0, |d|≤8. If all digits of all y's agree with x forever, their differences at t=0 are divisible by 8^t for every t, hence all equal. Otherwise let s be the first differing digit. At that digit d=±8, because c_s=0 and d a nonzero multiple of8. Thus c_(s+1)=±1. If positive and c=1,...,7, the next center digit 0 forces d=8−c and increments c, while center digit1 holds it. At c=8 a center digit0 forces c_next≥9. If carry is negative the symmetric assertion uses center digit1. Eight subsequent occurrences of the relevant digit therefore suffice to reach |c_t|≥9. The subsequent excess |c|−8 expands at least by9/8. Passing to normalized real lifts gives

    |Σ L(y_j)−8L(x)| ≥ (8/9)^t >0.

Thus there is no nontrivial 8-average relation holding simultaneously in the ordinary integers and their real limiting lifts. The sign is fixed at the first carry. In contrast an integer relation by itself is not excluded.

**Uniform effective separation.** Since all eight positive y_j sum to8x, max_j|y_j−x|≤7x. Before s the digit words agree, giving 8^s|(y_j−x), so s≤log₈(7x). Write a=log₈(9/8), b=log₈(x+1). A constant-digit run of k starting at t has 8^k|(x_t+ε) and x_t+1≤(9/8)^t(x+1), hence k≤b+a t. Waiting from the first carry until the next required digit and processing it increases the time to at most (1+a)t+b+1. Eight such waits yield

    t ≤ (1+a)^8(s+1)+[(1+a)^8−1](b+1)/a.

After multiplying by ln(9/8), this proves an absolute effective lower bound

    |Σ L(y_j)−8L(x)| ≫ (x+1)^(−κ),
    κ=(1+log₈(9/8))^9−1 = 0.6419109235… .

This is a two-place restriction on finite configurations of actual infinite survivors, not an existence theorem or a stationary-density assumption. It proves no ordinary Collatz convergence even for a single seed.

## 5. Exact finite replay

Sixty cases q=2,3,4,5,8, n=1..4, r=q−1,q,q+1. Enumerate actual numerator sums after clearing p^n, then project modulo q^n and compare both weighted energies against direct carry DP; for r=p compare the two-state rational matrix too. Every case agrees.

```js
function bin(n,k){if(k<0||k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
function sumset(p,q,r,n){let A=new Map([[0n,1n]]);for(let i=0;i<n;i++){let B=new Map,w=BigInt(q)**BigInt(i)*BigInt(p)**BigInt(n-i-1);for(let [a,z] of A)for(let d=0;d<=r;d++){let b=a+BigInt(d)*w;B.set(b,(B.get(b)||0n)+z*bin(r,d))}A=B}return A}
function energy(p,q,r,n){let A=new Map([[0,1n]]);for(let i=0;i<n;i++){let B=new Map;for(let [c,z] of A)for(let d=-r;d<=r;d++)if((p*c+d)%q===0){let v=(p*c+d)/q;B.set(v,(B.get(v)||0n)+z*bin(2*r,r+d))}A=B}return A}
let tests=0;for(let q of [2,3,4,5,8]){let p=q+1;for(let n=1;n<=4;n++)for(let r of [q-1,q,p]){let A=sumset(p,q,r,n),Q=BigInt(q)**BigInt(n),B=new Map;for(let [x,z] of A)B.set(x%Q,(B.get(x%Q)||0n)+z);let er=[...A.values()].reduce((s,t)=>s+t*t,0n),em=[...B.values()].reduce((s,t)=>s+t*t,0n),E=energy(p,q,r,n);if(E.get(0)!==er||[...E.values()].reduce((s,t)=>s+t,0n)!==em)throw Error("energy");let want=r<=q?BigInt(r+1)**BigInt(n):2n*BigInt(p)**BigInt(n)-BigInt(q)**BigInt(n);if(BigInt(A.size)!==want||BigInt(B.size)!==BigInt(Math.min(q,r+1))**BigInt(n))throw Error("sumset");if(r===p){let a=1n,b=0n;for(let i=0;i<n;i++)[a,b]=[bin(2*p,p)*a+b,2n*bin(2*p,1)*a+bin(2*p,p-1)*b];if(a!==er)throw Error("rational energy")}tests++}}
console.log({tests});

```

## Archive bridges

[September THM-4469 Mahler bridge](https://github.com/eliottcassidy2000/math/commit/376635b799334ee085451ae1dbaa947eca769306) ties an adjacent supercritical pair to a real confinement problem, preserving actual affine endpoints. Here carry q is a residue collision, p a rational collision, and real normalization is a third observer. The [9/8 spill reverse tree](https://github.com/eliottcassidy2000/abstract-structures/commit/882aef47481bb01c90f2dc45a6411b8c7f7d96ab) retains actual affine carries, but studies a specific spill rather than this entire two-choice digit system. [8–9 square endpoints](https://github.com/eliottcassidy2000/abstract-structures/commit/10f572da753d341c6776ca858ca0f53acf3812b0) supplies unrelated exact integer thresholds; matching 8,9 does not equate the problems. [Weighted-height Collatz fence](https://github.com/eliottcassidy2000/math/commit/05e0048e9ea0606700912da3fb8a53f94ea8b305) compares actual run heights; here a simpler literal divisibility bound on constant runs makes the carry gap effective. Primary current input: [rStation paper 409](https://rstation.ai/problems/collatz/papers/409), Corollary 2 and its real width constraints. Next: derive an unavoidable additive configuration or force a real confinement width on any single survivor; none is established.
