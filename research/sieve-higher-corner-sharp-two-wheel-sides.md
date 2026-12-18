# The sharp higher-moment corner rate survives two wheel sides

The [pointwise corner theorem](https://github.com/eliottcassidy2000/math/blob/f7c9f68b8b373ce30872050ea3b3730d72dd3668/research/littlewood-sieve-lag-box-pointwise-wiener-coboundary.md) and [Ramanujan's charged-prime bound](https://github.com/eliottcassidy2000/math/blob/0bd2ed4a947e319a5b7a7a10f36c81b80f3e9f64/research/ramanujan-sieve-corner-wheel-tail-without-epsilon-loss.md) bound the separately projected unnormalized order-r sieve-moment box by O_r(1/(Y log Y)) when one side is a multiple of the wheel at Y, for r≥3. This order is **sharp even if two sides have that same wheel-multiple length**. For each fixed r≥3 we may use the same fixed prime stride in the two long directions, and unit stride and length one in the others. It holds for the quadratic and parallel-twin sieve weights. This is not a prime count or a sharpness assertion for all unit strides.

## Positive extraction

Use the same CRT frequency group and convention. The local coefficient at k≠0 mod p is

    a_p(k) = (2+2 cos(2π k d_p/p))/(p−2)^2,

where ±d_p is the nonzero overlap displacement. At k=0 it is 1. Coefficients are nonnegative, strictly positive for odd p, and even in k. Global centering removes the global zero coefficient only. Let d=r−1, and fix an allowed prime P>d. For the two long directions use stride P and the same length H. In the other directions use stride 1 and length 1. Separately project away each stride-invariant component before summing, as in the corner theorem.

Let J be the allowed primes in (Y,2Y], with Y>P. Take H by CRT:
- H is divisible by every allowed prime up through Y.
- H≡floor(p/4) mod p for each p∈J.

Extract part of the resulting box function by the following linear functional of its starting phases on the profinite CRT torus.

1. At P take Fourier coefficient (1,…,1) in the d lag starts. Hence the anchoring frequency there is −d, nonzero.
2. At p∈J average the first two lag starts **together** over a common uniform translation. Average any short lag starts independently.
3. At every other prime average every lag start independently.

This is integration against a complex weight of modulus one and a probability measure, so its absolute value is at most the supremum over starting phases. The Fourier projection is justified by absolute convergence of the mixed corner potential; alternatively the finite-length projected box already has absolutely summable coefficients by the same convolution estimate without denominators. In the surviving tuples, the short directions have only the fixed P-components. At primes in J, the two long lag frequencies are opposite and the anchor is zero. At P the stride kills the P-components of the two long frequencies, so after multiplication by the stride their *entire* frequencies are opposite. Both long geometric sums therefore give an absolute square, with the same length H. Terms with no active prime in J are removed by the long-direction projections. All others contribute nonnegative numbers. The P-factor is the fixed positive number a_P(−d) a_P(1)^d.

## One surviving prime at a time

Keep only the surviving terms whose active high-prime set is a singleton {p}. Put k=P^(−1) mod p. Either 2+2 cos(2π k d_p/p)≥1 or 2+2 cos(4π k d_p/p)≥1, since a cosine smaller than −1/2 has its double-angle cosine greater than −1/2. Select k or 2k accordingly. The local pair squared coefficient is then at least (p−2)^−4. After the stride the corresponding frequency is m/p with m=1 or 2. The magnitude of its length-H geometric sum is

    |sin(π Hm/p)| / |sin(π m/p)| ≫ p,

since H≡floor(p/4) and m is 1 or 2. Thus each p in J gives at least c_r/p² to the nonnegative extraction. The allowed primes are either all primes above the finite exclusion or the primes 1 mod 4, so the prime number theorem in fixed progressions and summation over (Y,2Y] give a lower bound ≫_r 1/(Y log Y). The ordinary integer start vectors are dense in the CRT torus, and the box function is continuous, so the same lower bound on the supremum holds over integer starts. This matches the upper bound. No assumption is made that one common starting vector aligns individual frequencies term by term.

For a finite check, the code below verifies the single-prime inequality and the paired geometric identity on both local root patterns. This is a check of the construction, not the source of the asymptotic lower bound.

## Cross-topic trail

The [period/cokernel card](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel) suggests separating a stride-killed component from the mark used to connect the other directions. Three archived mechanisms informed the construction: [shared-witness multiscale probes](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/shared-witness-multiscale-probes) favor a common translation over independent one-direction marginals; the [integral winding family](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/shannon_rule30_order15_integral_winding_entropy_20261211.md) distinguishes a width period from a surviving winding mark; the [rooted four-cycle observation graph](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) motivates freezing an anchor while comparing two free directions. These are structural analogies, not arithmetic inputs about occurrence of primes.

```js
function prime(p){for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>=2;}
let count=0;
for(let p=13;p<1000;p++)if(prime(p))for(const model of ["quadratic","twin"]){
 if(model==="quadratic"&&p%4!==1)continue;
 let d=1;
 if(model==="quadratic"){while((d*d+1)%p)d++;}
 else{while(3*d%p!==1)d++;}
 let k=1;while(5*k%p!==1)k++;
 const c=m=>2+2*Math.cos(2*Math.PI*((m*k*d)%p)/p);
 const m=c(1)>=1-1e-10?1:2, H=Math.floor(p/4);
 const geo=Math.abs(Math.sin(Math.PI*H*m/p)/Math.sin(Math.PI*m/p));
 let re=0,im=0;
 for(let j=0;j<H;j++){re+=Math.cos(2*Math.PI*j*m/p);im+=Math.sin(2*Math.PI*j*m/p);}
 if(c(m)<1-1e-10||geo<p/12||Math.abs(re*re+im*im-geo*geo)>1e-6)
   throw Error([p,model,c(m),geo]);
 count++;
}
console.log(count);
```
