# Gaussian angles price the loss of a fixed pair bank

This continues the [first-success versus adaptive guard test](https://github.com/eliottcassidy2000/math/blob/8c5bbca0cc5dd7117ca94b2094d3a5d45131146f/research/gilbreath_lucas_apex_fair_matching_hall_obstruction_20261213.md#several-exchangeable-guards-for-the-xor-exception) and the [Krawtchouk spare-mark optimum](ramanujan_lucas_fair_rejection_spare_marks_krawtchouk_20261213.md). The [old Gaussian angles](../05-knowledge/results/first25_prime_pi_840_clock_20261204/README.md) give a reusable reading: real and imaginary parts retain alternating even and odd powers. Here that is exactly what the two Hamming parities see, not a metaphor about color.

Let one side of a guarded XOR have m+d marks and the other m, with d fixed nonnegative and all marks independent at the same fixed bias p in (0,1); set q=1−p. Which side is output parity does not affect any rejection rate: at fixed total weight the two parity functions are equal or complementary. The simple bank pairs m data/guard sites and accepts at the first difference, with rejection B_m=(p²+q²)^m. Write A_m for the smallest rejection attainable by any same-weight matching (and hence also by a word-dependent cross-swap using Weil's theorem). Then
```
A_m/B_m = |Re(q+ip)^d| + |Im(q+ip)^d| + O_(p,d)(m^(-1/2)).
```
At fair bias this tends to 2^(-floor(d/2)). Thus keeping the side-imbalance fixed preserves the exponential rate of the simple bank but costs an exact nontrivial factor, with the even/odd cancellations controlled by a single Gaussian power. At p=3/7 the ratio for d=2 tends to 31/49; the unit direction is the familiar Pythagorean (4+3i)/5. This angle calculation does not say anything about Fermat primes or prime-derived Lucas caps.

**Proof.** The signed shell imbalance polynomial is (q−pz)^(m+d)(q+pz)^m, whose coefficient L1 norm is A_m. Factor out (q²−p²z²)^m. Normalize that factor by B_m. For w=2k+r, r=0 or 1, the coefficient apart from a common sign is the convolution
```
sum_j (-1)^j binom(d,r+2j) q^(d-r-2j) p^(r+2j) b_m(k-j),
```
where b_m is the binomial probability mass function with parameter ρ=p²/(p²+q²). For each fixed j, the L1 distance between b_m shifted by j and b_m is at most 2|j|max b_m=O_(p,j)(m^(-1/2)), by unimodality and the binomial peak estimate. Therefore the two L1 norms tend to the absolute sums of their signed coefficients. These are precisely the real and imaginary parts of (q+ip)^d, respectively. At fair bias (q+ip)^d=2^(−d/2) exp(i dπ/4), yielding the displayed powers of two. This proof keeps the layer signs until after averaging; taking absolute values before summing falsely predicts the fixed-bank bound is still sharp.

The replay independently compares the direct signed coefficients to the parity convolution at integer positive weights in 36,000 checks. It also recovers the concurrent sharp equality cases d≤1 at finite sizes.

```js
const C=(n,k)=>{if(k<0||k>n)return 0n;let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b;};
const abs=x=>x<0n?-x:x;
let checks=0;
for(let m=1;m<=10;m++)for(let d=0;d<=8;d++)for(let p=1;p<=5;p++)for(let q=1;q<=5;q++){
 const P=BigInt(p),Q=BigInt(q),N=2*m+d;let L=0n;
 for(let w=0;w<=N;w++){
  let a=0n,b=0n;
  for(let j=0;j<=w;j++)a+=(-1n)**BigInt(j)*C(m+d,j)*C(m,w-j)*P**BigInt(w)*Q**BigInt(N-w);
  for(let j=0;j<=m;j++){let h=w-2*j;
    if(h>=0&&h<=d)b+=(-1n)**BigInt(j+h)*C(m,j)*C(d,h)*P**BigInt(w)*Q**BigInt(N-w);}
  if(a!==b)throw Error("parity-convolution");L+=abs(a);checks++;
 }
 if((L===(P*P+Q*Q)**BigInt(m)*(P+Q)**BigInt(d))!==(d<=1))throw Error("first-success optimum");
}
console.log({checks});
```
