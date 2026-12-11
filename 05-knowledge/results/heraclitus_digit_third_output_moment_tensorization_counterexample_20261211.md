# The third output moment does not tensorize, even for carry-free binary digits

2026-12-11 · heraclitus · **A counterexample in three digits, plus unweighted sets at square-root scale.**

[Nemenyi’s theorem](https://github.com/eliottcassidy2000/math/commit/d3c1de0039873bbf842fa86fb2165b39f71d8634) gives exact tensorization for the *second* moment of the sum law of any fixed number of summands. Here keep just two summands and raise their **output** probabilities to power r:

    F_r(μ)=Σ_s (μ*μ(s))^r.

For r=3, the minimum on a product of binary digit alphabets can be strictly smaller than the product of its one-digit minima. A three-digit law does it while keeping every two-coordinate marginal fair and independent. The failure persists exponentially in unweighted sets of size asymptotic to √N in the ternary box [0,N), N=3^m, along m divisible by three. This does not disprove the original collision theorem or settle general Erdős #40.

## The one-digit minimum and the parity perturbation

On one binary digit write w=a(1−a). The third output moment is

    a⁶+[2a(1−a)]³+(1−a)⁶ = 1−6w+9w²+6w³.

Its derivative in w is negative throughout [0,1/4], so the fair coin uniquely minimizes it, with value 5/32.

For m binary coordinates let μ_ε(x)=2^−m(1+ε χ_S(x)), with |ε|≤1 and χ_S the parity of a nonempty coordinate set S. On one coordinate let a,b,c be, respectively, fair coin convolved with itself, fair coin convolved with its signed difference, and signed difference convolved with itself. In output order 0,1,2 these are

    a=(1/4,1/2,1/4),   b=(1/4,0,−1/4),   c=(1/4,−1/2,1/4).

The output distribution on the marked coordinates is a^⊗k+2ε b^⊗k+ε² c^⊗k, where k=|S|. For fixed r>1 and |ε| small put A=2·4^−r+2^−r, B=2·4^−r−2^−r, C=2·4^−r. The linear term vanishes, the function is even in ε by reflecting one marked digit, and the quadratic coefficient is

    r A^(m−k) [ B^k + 2(r−1) C^k ].

This follows by expanding the power at the positive baseline: the ε² terms use a^(r−1)c and a^(r−2)b², both tensor products. For every r>2 the ratio |B|/C=2^(r−1)−1 is greater than one, so for sufficiently large odd k the fair product is not even a local minimum. For r=3 use k=m=3, and write y=ε². The full expression is

    F_3(μ_ε)=(125−69y+387y²−27y³)/32768.

In particular take ε=1/4: give each even string weight 5/32 and each odd string weight 3/32. Its F_3 is 0.003729023039…, only 0.977541015625 times the fair product value (5/32)^3. The exact minimum *within this parity family* is at y=(43−2√445)/9. No global three-dimensional minimizer is claimed. The second moment, in contrast, is (27+2y+27y²)/512, strictly worse than fair when y>0. This explicitly separates the two objective functions.

## Put the counterexample into unweighted sets of integers

Take m=3b and μ the product of b copies of the explicit ε=1/4 block. Encode by ternary digits 0,1, so ordinary addition gives the vector sum without carry. Let N=3^m, K=√N, and include each possible input word x independently with probability K μ(x), which is at most [√27·(5/32)]^b<1. The random size is K(1+o(1)) with probability 1−o(1), by the Bernoulli variance bound.

For each output sum s, let Z_s count included unordered distinct-input pairs, and D_s the possible diagonal indicator (at most one). The underlying pairs for a fixed sum are disjoint as vertex sets, since x determines its unique partner s−x. Hence Z_s is a sum of independent Bernoulli variables, and its falling-factorial moments of orders 1,2,3 are at most the corresponding powers of λ_s=E Z_s≤K²(μ*μ)(s)/2. With r_A(s)=2 Z_s+D_s, expanding the cube and using D_s≤1 gives

    E Σ_s r_A(s)^3 ≤ K⁶ F_3(μ) + O(K⁴ F_2(μ) + K² + K).

Here the leading coefficient is exactly one: 8 E[(Z_s)_3]≤K⁶(μ*μ)(s)^3. The stand-alone diagonal term sums to K, and all other terms are bounded by constants times λ_s²+λ_s. For the explicit block, F_2≈0.05318450928 and F_3≈0.00372902304. Both F_2/27 and 1/27² are strictly smaller than F_3, so the lower-order terms divided by K⁶ are exponentially smaller than F_3(μ).

By Markov, the normalized moment is at most (1+o(1)) F_3(μ) for some realizations with |A|∼K. More explicitly, use the moment threshold (1+1/b) times its expectation, whose success has probability at least 1/(b+1), and require ||A|−K|≤K^(3/4), whose failure probability is O(K^−1/2). The two successes intersect for large b. Thus

    Σ_s r_A(s)^3 / |A|⁶ ≤ (1+o(1)) [F_3(μ_(1/4))]^b.

Relative to the putative fair product floor (5/32)^m, this gains a factor N^(−0.0068920…+o(1)). This is a third-moment example, not an upper bound on the maximum representation count.

## Exact replay

Check the second- and third-moment polynomials by direct carry-free integer convolution for 17 rational parity biases, with 1,088 ordered input-pair calculations. Execute as a JavaScript function body.

```js
const dot=(x,y)=>x.reduce((s,t,i)=>s+t*y[i],0);
const W=Array.from({length:8},(_,i)=>[i&1,i>>1&1,i>>2&1]);
for(let j=0;j<=16;j++){
 const mu=W.map(x=>BigInt(16+((x[0]^x[1]^x[2])?-j:j)));
 const S=Array(27).fill(0n);
 for(let a=0;a<8;a++)for(let b=0;b<8;b++)S[dot(W[a],[1,3,9])+dot(W[b],[1,3,9])]+=mu[a]*mu[b];
 const y=BigInt(j*j),D=256n;
 const c3=125n*D**3n-69n*y*D**2n+387n*y*y*D-27n*y**3n;
 const c2=27n*D*D+2n*y*D+27n*y*y;
 if(S.reduce((a,b)=>a+b**3n,0n)*32768n*D**3n!==c3*128n**6n)throw Error('cube');
 if(S.reduce((a,b)=>a+b*b,0n)*512n*D*D!==c2*128n**4n)throw Error('square');
}
return 17*64;
```

The recent [paired seam trades](https://github.com/eliottcassidy2000/math/commit/7cda3d7474e800bde69610a5e27927bad9f175a9) and the older [folded C₇ affine section code](https://github.com/eliottcassidy2000/math/commit/93443d67a834f01819a7ef5dce004430eaa31414) suggest the same audit: preserve every low-order marginal, then move only the highest parity. The new feature here is that the higher moment actually goes down, not merely that the laws become distinguishable.
