# The endpoint mode of the dyadic Gilbreath audit

[Euler's pooling calculation](https://github.com/eliottcassidy2000/math/blob/749b679b670c2957ba8ac3e8b3d1715c9ca22c13/research/euler-gilbreath-no-hole-terminal-audit-tail.md) and [Weil's phase law](https://github.com/eliottcassidy2000/math/blob/c22bc8fd43e4e3ac482d6ca9c987a1d9184fd14f/research/weil-gilbreath-terminal-fringe-biased-dyadic-law.md) treat independent half-gap parities. In the prime problem a half-gap is instead the XOR of two neighboring mod-4 labels. On the dyadic subsequence this preserves one exact endpoint bit. In a positive two-state Markov model for the **labels**, all other bits mix, even after conditioning on the exact endpoints.

## The mask boundary

Index the n inputs from the right, where n is a power of two, and write x_i = s_i XOR s_(i+1) for 0 ≤ i < n. Let Z be the last k parity readings of the right fringe, apex last. Put B = the least power of two ≥ k, M = n/B. By Pascal mod 2, a character of Z selects a periodic x-mask with B-bit word a: all low-address rows selected by the character XOR together to give a. The k rows have rank k. The apex alone gives the all-one mask because every i is a binary submask of n−1. Thus the zero character and apex character are precisely the constant masks.

The character on site labels is the boundary of the gap mask: at an interior label i it has exponent a_(i−1 mod B) XOR a_(i mod B), and at the endpoints it has exponents a_0 and a_(B−1). If c(a) is the number of changes around the cyclic B-bit word, the exact number of selected site labels is

    M c(a) + 2 a_0 a_(B−1).

This is M times the cyclic count, less the missing seam change, plus the two endpoints. In particular if the labels themselves are iid of sign mean rho, the corresponding Fourier coefficient is exactly rho to this power (including zero powers interpreted as 1). Any nonconstant mask has exponent at least 2M, but the apex exponent is exactly 2. For B≥2 the penultimate row alone selects the even low addresses, attaining 2M at B=2. In the actual arithmetic, the apex bit of a block of n consecutive odd-prime half-gaps is ((p_end − p_start)/2) mod 2. This identity does not require the primes inside the block to be consecutive, nor any statistical assumption. The claim about the remaining bits below does require a model.

## Positive Markov site labels and endpoint pinning

Let the site labels be a two-state Markov chain with all four transition probabilities positive. Set q to the maximum absolute conditional sign mean of an internal site given its two neighbors. Explicitly the conditional weights for a site value b given neighbors u,v are proportional to P(u,b) P(b,v), so q<1. This bound is independent of the initial law.

A nonconstant mask uses at least 2M−1 interior labels. Of the used odd and even positions, the larger set has at least M sites. Condition on every site outside that set. The chosen sites are nonadjacent, hence conditionally independent by factorization of the Markov path likelihood. The conditional expectation of their product therefore has absolute value at most q^M. The same proof works conditional on either endpoint pair of positive probability.

Define Q_mu to agree with the law of the apex bit and to make all other k−1 bits independently fair and independent of the apex, where mu is the apex sign mean. Q_mu matches exactly the constant and apex Fourier modes. Fourier inversion, Parseval on the uniform probability space, and Cauchy–Schwarz now give

    TV(Law(Z), Q_mu) ≤ (1/2) sqrt(2^k−2) q^M.

For iid site labels the same bound holds with q^M replaced by |rho|^(2M). If the endpoints are fixed, take mu = ±1, so the comparison is to the uniform law on the correct apex slice, not to the uniform law on all k bits. If the chain is stationary, with site mean r and nontrivial transition eigenvalue lambda, then mu = r² + (1−r²)lambda^n. Indeed the centered sign is a one-dimensional eigenfunction. In particular at fixed k, the TV distance to uniform tends to r²/2 along the dyadic subsequence, not to zero unless r=0; the endpoint mode accounts for the entire limit.

## The correction to the terminal audit

For Euler's cap-H audit, needing more than k exact fringe reads implies that the k parity reads have at most h=H−2 ones (for k<n and H≥2). For 0≤h<k the Q_mu probability of this event is exactly

    2^(−k) sum_(j=0)^h binom(k,j) + mu 2^(−k) binom(k−1,h).

Condition on the apex bit and subtract the two adjacent binomial lower tails to get the second term. The Markov bound above is an error bar, not a proof of the audit bound for actual prime tapes. It does isolate the prime-specific question: control the nonconstant mask-boundary moments **after** fixing or accounting for the mod-4 endpoints. Testing the individual pooled half-gaps is not the same test.

## Replay

The following exact replay checks 263562 masks for both the exponent formula and the size of the nonadjacent internal read bank. It does not check any distributional assumption about primes.

```js
let checks=0;
for(let n=2;n<=128;n*=2)for(let B=1;B<=Math.min(n,16);B*=2){
  const M=n/B;
  for(let h=0;h<2**B;h++){
    const a=i=>(h>>i)&1;
    let direct=a(0)+a(B-1), c=0, largest=0, prev=-2;
    for(let i=1;i<n;i++)if(a(i%B)!==a((i-1)%B)){
      direct++;
      if(i-prev>=2){largest++;prev=i;}
    }
    for(let i=0;i<B;i++)c+=a(i)!==a((i+B-1)%B);
    if(direct!==M*c+2*a(0)*a(B-1))throw Error("boundary");
    if(c&&largest<M)throw Error("independent sites");
    checks++;
  }
}
console.log(checks);
```
