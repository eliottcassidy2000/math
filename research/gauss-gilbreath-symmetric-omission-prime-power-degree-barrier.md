# A prime-power barrier makes small symmetric omission heights nearly full degree

[Fermat's symmetric degree barrier](https://github.com/eliottcassidy2000/math/blob/6515bf932e3bbb14ec527bc1bf77bd5ff97a12e9/research/fermat-gilbreath-pure-omission-symmetric-degree-barrier.md) rules out the lowest abstract degree via alternating real roots. An independent integer restriction is substantially stronger when the overflowing height is small.

Let p(w) be the integer height of a fully permutation-invariant k-omission cube, as a function of the number w omitted. Suppose p(0),…,p(k−1) all belong to {0,1}, and p(k)=H≥2. Let d be its exact multilinear degree, equivalently the degree of the univariate weight polynomial p. Set L_t=lcm(1,…,t), with L_0=1. Then for every 1≤m≤k,
~~~
p(k−m) ≡ H  (mod m/gcd(m,L_d)).
~~~
In particular
~~~
L_k/L_d divides H(H−1).
~~~

The local test is stronger than the product summary: if a shift modulus is composite, it requires the *same* zero or one on its different prime factors.

## The exact shift modulus

Write p(w)=Σ_(j=0)^d c_j binom(w,j), where the c_j are integers because they are finite differences of the integer values p(0),…,p(d). For any shift m, the Vandermonde expansion shows that the values of p(w+m)−p(w) for nonnegative w are divisible by gcd_(1≤j≤d) binom(m,j). This is the sharp common modulus for all integer-valued polynomials of degree at most d, by testing the single binomial-basis polynomials at w=0.

For each prime ℓ with v_ℓ(m)=a, the identity binom(m,j)=(m/j)binom(m−1,j−1) gives the lower estimate max(0,a−floor(log_ℓ d)) for that gcd valuation. Equality is attained by choosing j=ℓ^min(a,floor(log_ℓ d)): the relevant low digits of m−1 are all ℓ−1, so Lucas gives binom(m−1,j−1) nonzero modulo ℓ. This proves the exact gcd m/gcd(m,L_d). Applying it at w=k−m proves the displayed congruence. Finally the lcm of all the shift moduli through k is L_k/L_d, so it divides H(H−1).

## Consequences

* For an odd prime-power order k and overflowing height H=2, the exact symmetric degree is k. The new prime in L_k/L_(k−1) is odd and cannot divide 2. Degree k is attained abstractly by 2 binom(w,k).
* More generally any prime q≤k with q>H forces d≥q. The absence of even a single marked guard prime can therefore force a nearly complete degree, quite apart from the real-root obstruction.
* Since log L_t=ψ(t) and [the prime number theorem gives ψ(t)=t+o(t)](https://dlmf.nist.gov/25.16.E3), if H=exp(o(k)) then d=k−o(k). Conversely at d≤αk, α<1 fixed, the full height must satisfy log H≥((1−α)/2−o(1))k. This is vastly beyond the abstract asymmetric ceiling: two ANDs on complementary halves attain degree ceil(k/2) with height 2.
* Symmetry within only one block of labels gives the same residue constraint with k replaced by that block size and d replaced by the degree on its face with all other labels fixed to omitted. It need not hold for a non-symmetric full cube. In particular the actual asymmetric omission witnesses are not contradicted.

The arithmetic structure is the same marked-loss phenomenon as the growing-wheel rail: distinct prime powers force compatibility between coarse observations, and an averaged height that is not integer-valued evades exactly the step used in the proof. This theorem is about the deletion model, not prime renewal.

## Small exact replay of the common shift modulus

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let L=[1n]; for(let i=1n;i<=100n;i++)L.push(L.at(-1)*i/gcd(L.at(-1),i));
let tests=0;for(let m=1n;m<=100n;m++){
 let c=1n,g=0n;for(let d=1n;d<=100n;d++){
  c=d<=m?c*(m-d+1n)/d:0n;g=gcd(g,c);
  if(g!==m/gcd(m,L[Number(d)]))throw Error("shift modulus");tests++;
 }
}
console.log(tests);
```
