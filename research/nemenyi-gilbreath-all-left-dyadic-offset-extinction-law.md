# The ternary Gilbreath extinction law at every fixed left dyadic offset

In the synthetic ternary model of [the two dyadic extinction laws](https://github.com/eliottcassidy2000/math/blob/4fda0b975736e8242504caa19b55a132e4cf5cf1/research/erdos-gilbreath-ternary-high-bit-dyadic-extinction-law.md), independent initial cells are odd with probability p, and the high bit conditional on even is independently Bernoulli(r). Set z=1−p and alpha=r²+(1−r)². Let t=P−s, P a growing power of two and s≥0 a fixed integer. Conditional on an even run of length t+j, the limiting probability its j hot outputs are all zero is
```
A_s(j) = 2^(-min(j,s)) alpha^max(j-s,0).
```
If N z^(t+1)→lambda in (0,infinity), the first row T_N with no hot value therefore obeys
```
P(T_N<=t) -> exp(-p lambda C_s),
C_s = 1 - p/(2-z)*(1-(z/2)^s) - p*alpha/(1-z*alpha)*(z/2)^s.
```
The known P and P−1 laws are s=0 and s=1. More generally the difference from the fair-bit prefactor decays by the factor z/2 for every additional left step. This is an iid comparison model; no randomness hypothesis about consecutive primes is made.

## Full register law

Within an even run the high bit follows Pascal XOR. Write D=1+x over F₂, and let Y_0,…,Y_(j−1) be the j output bits. In the limit, the first min(s,j) of them are independent fair bits; if j>s, the j−s entries of D^s Y are independently 1 with probability 1−alpha, independent of the initial s fair bits. This is a change of coordinates on the output, not a claim that the original j outputs are independent. The initial s bits and D^s Y determine Y successively because the coefficient of the rightmost bit in D^s is one.

For a Walsh probe A(x), degree at most j−1, its expectation is (1−2r) to the Hamming weight of A D^(P−s). When D^s divides A, put B=A/D^s. The product is B(1+x^P), two disjoint copies for large P. Therefore the expectation is (1−2r)^(2 wt(B)), the Walsh law of iid pair XORs. If D^s fails to divide A, let H be the least power of two at least s. The product equals
`(1+x^P) A D^(H−s)/(1+x^H)`.
The numerator A D^(H−s) has a nonzero remainder modulo 1+x^H, since divisibility by it is exactly D^s|A. In the coefficients below exponent P, beyond the degree of that numerator, the remainder repeats in blocks of H and has at least one nonzero coefficient each block. This makes the Walsh expectation tend to zero exponentially for fixed j,s (and uniformly exponentially for j≤P/2 at fixed s). Since a nonzero probe on the initial s bits adds a nonzero polynomial of degree <s, its combined probe cannot be divisible by D^s. This proves independence in the limiting transformed register.

Summing A_s(j) against p z^(j−1) gives the displayed two geometric sums. For the Poisson limit, independent completed even runs occur with asymptotic frequency p; the probability of a hot output per run is z^(t+1)(C_s+o(1)). Sandwich the number of complete runs between (p±delta)N as in the original renewal argument. The boundary runs are negligible. This uses the same polynomial remainder retained by the [finite parity-defect law](https://github.com/eliottcassidy2000/math/blob/56d51830d00dac0be7a8194e1b639e579890194f/research/lagrange-gilbreath-dyadic-offset-parity-defect-law.md), but the biased input turns Hamming weight into a precise stochastic observable. It does not supply actual-prime adjacency.

## Numerical finite-cone check

```js
const wt=b=>{let w=0;for(;b;b&=b-1n)w++;return w;};
const D=(w,s)=>{for(let i=0;i<s;i++)w^=w<<1n;return w;};
const mul=(a,b)=>{let x=0n;for(;b;b>>=1n,a<<=1n)if(b&1n)x^=a;return x;};
let err=0;
for(const P of [16,32,64,128])for(let s=1;s<=8;s++)for(let j=1;j<=9;j++){
 const H=D(1n,P-s),rho=0.37;let u=0;
 for(let A=0n;A<1n<<BigInt(j);A++)u+=rho**wt(mul(A,H));
 u/=2**j;
 const alpha=(1+rho*rho)/2,Z=2**(-Math.min(s,j))*alpha**Math.max(0,j-s);
 if(u+1e-14<Z)throw Error("limit must approach from above here");
 if(P===128)err=Math.max(err,Math.abs(u-Z));
}
if(err>1e-6)throw Error("finite convergence");
console.log(err);
```
