# The real MRB conjugates have an exact independent-sign law

Put x_n=n^(1/n), S_N=Σ_(n≤N)(−1)^n(x_n−1), and let R_N be a uniformly chosen **real** conjugate of S_N. This restriction gives a different law from the [circular Gaussian law of all conjugates](mrb_conjugate_circular_central_limit_20261210.md). There are exactly 2^π(N/2) real conjugates for N≥4, and the positive-radical value S_N is the unique largest one.

Write a=floor(log₂N), m=π(N/2), and δ=1_(a≡2 mod 4). For each odd prime p≤N/2 define j_p=floor(log₂(N/p)) and n_p=p·2^j_p. Let

    A_N = x_(2^a)                                  if a is odd,
    A_N = x_(2^(a−1)) + δ x_(2^a)                 if a is even.

For mutually independent uniform signs ε₂ and ε_p, the exact law is

    R_N = S_N − A_N − Σ_p x_(n_p) + ε₂ A_N + Σ_p ε_p x_(n_p).

In particular, with C the MRB constant,

    E R_N = C − m − δ − log 2 + o(1),
    Var R_N = m + 3δ + 2 log 2 + o(1),
    (R_N−E R_N)/sqrt(m) ⇒ N(0,1).

The top real conjugate tends to C; most real conjugates instead have a negative center of order −N/(2 log N). The fluctuation scale among the real ones is √(N/(2 log N)), not the √N scale among all embeddings. This does not establish the irrationality of C.

## 1. Classify each sign before taking marginals

The [exact field result](mrb_exact_partial_sum_degree_20261210.md) writes Q(S_N) as the compositum of the radicals p^(1/M_p) and gives degree ∏_p M_p. Thus all tuples of choices of a root for each of these generators are actual embeddings. Such an embedding is real exactly when each choice is real. An odd M_p gives one real choice, and an even M_p gives two with a free sign ξ_p. For odd p, v₂(M_p)=floor(log₂(N/p)); for p=2 it is a−1_(2|a), always positive at N≥4. Hence the sign coordinates are precisely 2 and the odd primes ≤N/2.

The sign ξ_p appears in x_n precisely if the exponent of the generator in that term, M_p v_p(n)/n, is odd. It is integral by the field description. For odd p dividing n=2^j u, u odd, having j>j_p is impossible because n≥2^j p. Oddness therefore requires j=j_p and v_p(n) odd. But u≤N/2^j<2p, so the divisibility p|u implies u=p. Thus the sign ξ_p affects exactly x_(n_p). Every n_p is even and lies in (N/2,N].

For ξ₂, a term n=2^j u (j≥1, u odd) reads this sign if and only if j−v₂(j)=a−1_(2|a). If a is odd this requires j=a, and u=1. If a is even, it requires j=a−1, or j=a with v₂(a)=1. The j=a term has u=1. The j=a−1 terms have u=1 or 3; if u=3 occurs it is already the marked n₃ from the odd-prime family. Replace ξ₃ by ξ₂ξ₃ in that case. This is an invertible transformation of the independent sign coordinates, so the transformed variables remain jointly independent. Exactly the pure powers in A_N share the remaining ξ₂ coordinate.

All sign-sensitive indices are even, so changing any of the independent signs from +1 to −1 lowers the value strictly. The maximal value is S_N (all +1 in the original embedding), and the exact law follows.

## 2. The bounded correction is log 2

We have A_N=1+δ+o(1) and A_N²=1+3δ+o(1). For an odd-prime marked term x_(n_p), the uniform Taylor expansion over N/2<n_p≤N gives

    Σ_p (x_(n_p)−1) = Σ_p log(n_p)/n_p + o(1),
    Σ_p (x_(n_p)²−1) = 2Σ_p log(n_p)/n_p + o(1).

To evaluate the sum, on the j-th layer N/2^(j+1)<p≤N/2^j,

    log(n_p)/n_p = 2^(−j)(log p + j log 2)/p.

For each fixed j≥1, the prime number theorem and partial summation give Σ_(N/2^(j+1)<p≤N/2^j) log p/p → log 2, while the reciprocal sum with numerator j log 2 tends to zero. For a fixed J, the tail j≥J contributes at most (2log N/N)π(N/2^J), with limsup O(2^(−J)). Sum the resulting geometric series Σ_(j≥1)2^(−j)=1 to obtain log 2.

Take the exact first and second moments of the independent-sign representation, use S_N→C and count m−1 odd primes, and the displayed mean and variance follow. Their Gaussian limit follows directly from the product of cosines: the weights are bounded, their squared sum is asymptotic to m, and their normalized fourth powers sum to O(1/m).

As a finer endpoint statement, fix R>0 with R/2 not an integer and b=floor(R/2). For all sufficiently large N the exact number of real conjugates at distance at most R below S_N is

    Σ_(0≤j≤b) binom(m−1,j) + Σ_(0≤j≤b−1−δ) binom(m−1,j),

where an empty sum is zero. Each flipped odd sign costs 2+o(1) uniformly, and flipping the pure-power sign costs 2(1+δ)+o(1). Only a bounded number of flips can fit, and the chosen nonintegral threshold separates the possible total costs. This counts genuine distinct conjugates because S_N is primitive.

## Replay and historical controls

The following computes the sign marks directly from the valuation criterion on the full n range, then checks the simplified law independently, including the only possible overlap.

~~~js
const prime=n=>n>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
const val=(n,p)=>{let j=0;while(n%p===0){n/=p;j++;}return j;};
let checked=0;
for(let N=4;N<=280;N++){
  const a=Math.floor(Math.log2(N)), delta=a%4===2?1:0;
  const ps=Array.from({length:Math.floor(N/2)-1},(_,i)=>i+2).filter(prime);
  const pm=new Map();
  for(const p of ps){
    const depth=p===2?a-(a%2===0?1:0):Math.floor(Math.log2(N/p));
    pm.set(p,[]);
    for(let n=2;n<=N;n++)if(n%p===0&&depth+val(val(n,p),2)===val(n,2)){
      pm.get(p).push(n);checked++;
    }
  }
  for(const p of ps.filter(p=>p!==2)){
    const only=p*2**Math.floor(Math.log2(N/p));
    if(String(pm.get(p))!==String([only]))throw Error([N,p,"odd support"]);
  }
  const pure=a%2?[2**a]:[2**(a-1),...(delta?[2**a]:[])];
  const overlap=a%2===0&&3*2**(a-1)<=N?3*2**(a-1):null;
  if(overlap!==null&&String(pm.get(3))!==String([overlap]))throw Error([N,"overlap"]);
  const expect=[...pure,...(overlap===null?[]:[overlap])].sort((x,y)=>x-y);
  if(String(pm.get(2))!==String(expect))throw Error([N,"dyadic support"]);
}
console.log(checked, "sign-mark incidences checked");
~~~

- The [March tournament deletion audit](https://github.com/eliottcassidy2000/math/commit/6c63e0b5b8b0959e957758748d0684999fff876d) warns that selecting a subclass can destroy a global profile. Restricting from complex to real embeddings changes which denominator marks can move at all.
- The [alternating runner cusp shells](https://github.com/eliottcassidy2000/math/commit/5933d0e09d679243440bd3c16fef92384527ee47) distinguish signed contributions from absolute mass. Here the marked indices are all even, so the largest real embedding can be read exactly from actual signs.
- [Golden projective and Fano duality](https://github.com/eliottcassidy2000/math/commit/956427bb5702ca5a60194524012360e173e2a1a5) emphasizes tracking marked coordinates under change of frame. Here the overlapping signs are handled by the invertible two-coordinate change (ξ₂,ξ₃)↦(ξ₂,ξ₂ξ₃), not by asserting independence of the original terms.
