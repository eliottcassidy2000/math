# Full Hankel rank of a single dyadic Gilbreath forecast

The [cap-two dyadic read](https://github.com/eliottcassidy2000/math/blob/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8/research/gilbreath_zero_run_dyadic_phase_no_finite_hidden_model_20261214.md) has unbounded periods as the forecast lag increases. Least period does not in general equal linear realization dimension: for instance, one sinusoid can have arbitrarily large least integral period. Here the distinction is exact: for rational nonzero endpoint bias, **one test at lag s=2^r needs 2s linear states**. The same test works at any integer height cap H≥2.

## Read and statement

Let X be iid on {0,…,H}, a=P(X=0)>0, u=P(X∈{0,H}), q=P(X=H)/u, and ρ=1−2q. Let Y_t be the left edge after t absolute differences. Conditioning on n initial zero reads is equivalent to conditioning on n initial zero inputs: the first nonzero input reaches the edge unchanged. At time n+s, a maximal height H requires every input in this cone to be 0 or H, by the [maximum-symbol certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/90ad63ed54a83c21fe30e900de4178decedf39a8/abstract-concepts/gilbreath-cap-two-last-front-pascal-certificate.md). On that gate the divided rule is Pascal mod 2. Thus the forecast probability is

    f(n) = (u^(s+1)/2)(1 − ρ^K),   K = 2^popcount(n mod s) + [n mod 2s < s].

Indeed, at lag s the available singleton suffix mask at position s is admitted precisely when bit r of n+s is on; the other available masks are the submasks of the lower r bits of n. This gives the count K above.

If ρ is rational with 0<|ρ|<1, the (2s)-square Hankel matrix (f(i+j))_(0≤i,j<2s) has rank **2s**. Consequently even a time-homogeneous *signed* linear model of dimension d, with d×d symbol-zero matrix Q, for the exact edge probabilities cannot have d<2s: for this test f(n)=α(Q/a)^n v_s, and the block factors through d. The usual factorization is the elementary one behind [Carlyle–Paz finite-rank realizations](https://doi.org/10.1016/S0022-0000(71)80005-3). A cyclic counter with 2s states realizes this single sequence of conditional probabilities, so the lower bound is sharp for this read. It is not an upper bound on a model for the whole output process.

## Every Fourier mode survives at rational bias

Write P=2s. On roots of unity z^P=1 other than 1, the constant term in f contributes nothing to its discrete Fourier sum. For the other term,

    sum_(n=0)^(P−1) ρ^K z^n = (ρ + z^s) H_r(z),
    H_r(z)=sum_(l=0)^(s−1) ρ^(2^popcount(l)) z^l.

The first factor cannot vanish. If z has order 2^(r+1), H_r is a nonzero rational polynomial of degree <s, less than the degree of the minimal polynomial of z. Otherwise z has order 2^k, 1≤k≤r. Group the coefficients of H_r modulo 2^k to obtain a polynomial of degree <2^k. To vanish at this z it must have equal coefficients at l and l+2^(k−1) for every 0≤l<2^(k−1), by divisibility by X^(2^(k−1))+1. For l=0 the difference is

    D_t(ρ)=sum_(j=0)^t binom(t,j) (ρ^(2^j) − ρ^(2^(j+1))),     t=r−k.

D_t(X)/X has constant term 1 and leading coefficient −1, so a rational root can only be ±1. Thus the required equality already fails at l=0. Finally the Fourier mean of f is positive. Permuting columns by j ↦ −j mod P turns the Hankel block into a circulant matrix, whose eigenvalues are these Fourier sums. This proves the exact rank.

## A real spectral hole without loss of least period

The rational-bias hypothesis is not cosmetic. At r=4 and z=−1 we have t=3 and D_3(X)=X+2X²−2X⁸−X¹⁶. It is negative at −1/2 and −1, and positive at −3/5. Thus there are at least two irrational biases in (−1,−1/2) where the parity Fourier mode disappears and rank is less than 32. The least period is still 32 at both: shifting n by s changes K by one in opposite directions on the two halves, and for 0<|ρ|<1 the powers cannot coincide. This is an exact separation of the observed clock period from linear dimension, on the same lift.

The [older path-interaction census](https://github.com/eliottcassidy2000/math/commit/d566871f63150f95e69c4493160bbc76ee2cc73d) provides a useful Fourier workflow, not an identification of Hamiltonian path interactions with this probability kernel. On actual primes, the deterministic gate can be read only on a certified bounded cone; the iid product probabilities and Hankel rank do not transfer.

## Exact arithmetic replay

```js
let cases=0;
for(const [a,b] of [[1n,2n],[-1n,2n],[2n,3n],[-2n,3n],[-4n,5n],[1n,7n]]) {
  for(let r=0;r<=8;r++) {
    const s=2**r,P=2*s;
    function pc(v){let z=0;for(;v;v&=v-1)z++;return z;}
    const vals=Array.from({length:P},(_,n)=>{
      const K=2**pc(n%s)+(n<s?1:0);
      return b**BigInt(s+1)-a**BigInt(K)*b**BigInt(s+1-K);
    });
    for(let k=0;k<=r+1;k++) {
      const m=2**k, c=Array(m).fill(0n);
      vals.forEach((v,i)=>c[i%m]+=v);
      if(k===0?c[0]===0n:c.slice(0,m/2).every((v,i)=>v===c[i+m/2]))
        throw Error("missing frequency");
      cases++;
    }
  }
}
if(cases!==324)throw Error("case count");
function scaledD(a,b){return a*b**15n+2n*a**2n*b**14n-2n*a**8n*b**8n-a**16n;}
if(!(scaledD(-1n,2n)<0n && scaledD(-3n,5n)>0n && scaledD(-1n,1n)<0n))
  throw Error("parity hole sign brackets");
```
