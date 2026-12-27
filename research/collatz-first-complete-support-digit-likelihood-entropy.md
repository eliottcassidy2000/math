# First complete support is far from mixing: exact digit likelihood and lattice-prefactor overlap

Status: proved for the fair 10/01 modular bank at q=4^p−3^p. This is a finite affine carry observer, not a law for physical consecutive parities or a proof of Collatz.

The [bounded physical connector](https://github.com/eliottcassidy2000/math/commit/f74a75ff3ab88f7db832cf80e26a898a8b2c5d88) uses an equal-slope 10/01 bank. Its shorter [sparse-carry mixing](https://github.com/eliottcassidy2000/math/commit/49e9d10b983502034ed8ccb363c326c73e29cf8a) and [cutoff profiles](https://github.com/eliottcassidy2000/math/commit/1312d2db2ea0c6b8c1971cb5380c787fcf910576) distinguish support from mixing. Here the first complete-support digit quotient gives exact likelihood moments, entropy and a sharp exponentially small overlap, including the oscillating lattice prefactor.

## 1. Exact physical residue quotient

Let p≥2, q=4^p−3^p and r=4/3 mod q. Its p-period weights can be normalized to w_j=4^j 3^(p−1−j), 0≤j<p. Three fair bit periods yield independent digits D_j∼Bin(3,1/2) in {0,1,2,3}. A residue class is Y=Σw_j D_j modulo q, up to overall unit scaling and translation (which do not alter likelihood statistics).

Any two such digit vectors have the same residue iff they differ by a constant vector. Proof: the lattice image of K=4I−3S, with S the cyclic shift sending e_j to e_(j+1), is in the kernel of the weighted sum mod q because 4w_j−3w_(j+1)=0 except at the seam, where it equals q. The determinant of K is q, and the sum map is onto since w_0 is a unit, so the lattice image IS the kernel. Write a digit difference d=Kc with integral c. Its coordinates lie in [-3,3]. If the maximum M of c is positive, then at a maximizing index the predecessor is either also M or the coordinate 4M−3c_prev≥M+3≥4, impossible. Iterate around the cycle; c is constant. If the minimum is negative, the identical sign-reversed argument works. Otherwise c=0. Conversely any constant digit difference belongs to the kernel (Σw_j=q). This is an integer carry receipt, not merely a count.

Each residue therefore has exactly one representative with minimum zero. There are 4^p−3^p=q representatives. The first complete support is exactly 3p bits: after 3p−1 bits one phase cannot reach digit 3, and a min-zero vector with 3 at that phase and 0 at another is unrepresented. Earlier banks are subsets, so cannot cover. At p=1 q=1 is degenerate.

For representative d with min d=0, its multiplicity among 8^p equiprobable binary words is
    M(d)=Σ_(s=0)^(3−max d) ∏_j binom(3,d_j+s).
For example min-zero vectors achieving max3 have singleton digit fibers, not necessarily singleton binary fibers.

## 2. Exact collision probability and all integer moments

Write b(s)=binom(3,s), zero outside {0,1,2,3}. For integer h≥2,
    Σ_y P(Y=y)^h = 8^(−hp) Σ_(t_2,...,t_h∈[-3,3]) [Σ_s b(s) ∏_(j=2)^h b(s+t_j)]^p.
Indeed h digit vectors in the same residue class differ from the first by constant shifts t_2,...,t_h; after these shifts are fixed each of p digit positions is independent. In particular Vandermonde gives Σ_s b(s)b(s+t)=binom(6,3+t). The exact collision probability is
    (20^p + 2·15^p + 2·6^p + 2)/64^p.
This gives chi-square distance from uniform as q times that expression minus one, growing asymptotically as (5/4)^p. For fixed h, Hölder shows the zero-shift term Σ_s b(s)^h is strictly largest (a nonzero shift changes the support, so cannot give equality). Thus Rényi entropy of fixed integer order h≥2 has the product-digit rate
    H_h(Y)=p/(1−h) log_2(Σ_s (b(s)/8)^h)+O_h(ρ_h^p)
for some ρ_h<1.

Shannon entropy likewise has an exponentially small quotient correction:
    H(Y)=p(3−(3/4)log_2 3)+O((7/8)^p).
Because the independent digit vector determines Y, the deficit from the product entropy is the conditional digit entropy. A vector containing both 0 and 3 has singleton fiber. Otherwise the fiber size is at most 4; the probability of missing 0 or missing 3 is at most 2(7/8)^p. Multiplying by log_2 4 bounds the error. Uniform entropy is log_2 q=2p+o(1); the quotient retains a linear entropy deficit even when every residue is possible.

## 3. Sharp overlap with uniform, including the lattice prefactor

Let
    α=log 2/log 3, θ={αp},
    I=D(α||1/2)=D(α||3/4),
    R=α/[3(1−α)]<1, S=(1−α)/α<1,
where D is binary relative entropy in nats and braces denote fractional part. Then
    1−TV(P_Y,U_q) =
    (1+o(1)) exp(−p I)/sqrt(2π p α(1−α))
      · [ R^θ/(1−R) + S^(1−θ)/(1−S) ].
The o(1) is uniform in θ. Thus TV tends to one exponentially despite exact full support, much earlier than the p log p cutoff. The exponential rate I≈0.0346881852.

Proof: first compare product digit law P on {0,1,2,3}^p with its uniform law Q. For a vector with j digits in {1,2}, P/Q=3^j/2^p. Therefore their overlap Σ min(P,Q) equals
    Pr(Bin(p,3/4)≤m) + Pr(Bin(p,1/2)≥m+1),
m=floor(αp). The two rate functions agree at α because D(α||3/4)−D(α||1/2)=log 2−α log 3. Stirling at m or m+1 gives common amplitude exp(−pI)/sqrt(2πpα(1−α)), respectively multiplied by R^θ and S^(1−θ). The backward ratio of successive masses in the first tail tends to R, and the forward ratio for the second tends to S. Both tails are dominated uniformly by a geometric series with ratio bounded away from one; summing yields 1/(1−R) and 1/(1−S). These are the literal lattice corrections, not a continuous Gaussian approximation.

To transfer to Y, quotienting may only increase overlap. Its increase is bounded by P(B)+Q(B) for B the set of non-singleton digit fibers, at most 2(7/8)^p+2(3/4)^p: on singleton fibers it is unchanged. Furthermore the pushforward of Q differs from U_q in TV by at most (3/4)^p, because one uniform canonical representative per fiber has mass q/4^p and its conditional pushforward is exactly U_q. These error rates are exponentially smaller than exp(−pI)/sqrt p (I<−log(7/8), directly from α), so the same lattice prefactor holds for Y. This is a statement about the finite carry law, not ordinary orbit stopping.

## 4. Exact replay

Through p=8, enumerate every 4-ary digit vector and compute its exact multiplicity with BigInt; verify complete support and the collision formula. p=8 gives 58,975 residues and squared multiplicity sum 30,729,140,484. The additional numeric Shannon/overlap values are illustrations only.

```js
const replay=()=>{let res=[];for(let p=1;p<=8;p++){let q=4**p-3**p,w=Array.from({length:p},(_,j)=>4**j*3**(p-1-j)),m=Array(q).fill(0n);let N=4**p;const b=[1n,3n,3n,1n];for(let i=0;i<N;i++){let x=i,y=0,v=1n;for(let j=0;j<p;j++){let a=x%4;x>>=2;y+=a*w[j];v*=b[a]}m[y%q]+=v}let sum=m.reduce((a,v)=>a+v*v,0n),exp=20n**BigInt(p)+2n*15n**BigInt(p)+2n*6n**BigInt(p)+2n;if(sum!==exp||m.some(v=>v===0n))throw Error(p);let H=0,over=0;for(let v of m){let x=Number(v)/8**p;H-=x*Math.log2(x);over+=Math.min(x,1/q)}res.push([p,q,sum.toString(),H,over])}return res};
console.log(replay());
```
