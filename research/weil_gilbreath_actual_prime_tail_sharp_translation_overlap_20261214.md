# A dense actual prime tail has sharp sparse overlap with its translates

**Unconditional for actual primes.** This limits when a shared right driver can come from two repeated actual-prime tapes, rather than an integer-tape construction. Let I=(x,x+H] with x∈[X,2X], X^ε≤H≤X, and let A be the primes of I. Uniformly for every nonzero integer t with |t|≤4X,

    #{p∈A : p+t is prime} ≪_ε H loglog X / log² X.

If |A|≫_ε H/log X, there is also some 1≤t≤H with

    #{p∈A : p+t∈A} ≫_ε H loglog X / log² X.

So the logarithmic loss is sharp up to constants for the maximum over nonidentity translations. The same upper bound applies to reversal p↦t−p for |t|≤8X and t≠0. It does not depend on t being fixed before the window is known.

## Uniform two-form sieve, including primorial translations

At a prime q, the two forbidden classes for p and p+t are 0 and −t; for the reflection they are 0 and t. There are two classes unless q divides t, in which case there is one. Exclude q=2 from the sieve harmlessly. Set R=H^(1/4). In the [Selberg upper-bound formula, Theorem 30](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/), the local weights h_t(q) for odd primes are 2/(q−2) if q does not divide t and 1/(q−1) otherwise. In an interval the number in each residue class is length divided by modulus plus O(1), so the total remainder is bounded by the sum over d≤R² of τ_3(d) 2^ω(d), which is O(H^(3/4)) by the divisor bound. Primes of size at most R in either form account for at most 2R further sites and may be discarded first.

For uniformity compare h_t to the baseline squarefree weight h_*(q)=2/(q−2) at every odd prime. Define squarefree multiplicative f supported on odd divisors of t by f(q)=h_*(q)−h_t(q)=q/((q−2)(q−1)) at q|t. For m squarefree we have h_*=(h_t*f) on that m; for nonsquarefree m the nonnegative convolution dominates the zero baseline. Hence

    Σ_(m≤R) h_*(m) ≤ (Σ_(m≤R) h_t(m)) · ∏_(q|t, q odd)(1+f(q)).

The baseline sum is ≫log²R by the fixed dimension-two weight calculation in [the proof of Theorem 32](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/), or by the same Euler product argument with q=2 omitted. Here and throughout, weights are zero off odd squarefree integers. Since f(q)=1/q+O(1/q²), Mertens bounds the part q≤log(8X) by O(loglog X). Above that cutoff there are at most log(8X)/loglog(8X) distinct prime factors and each contributes O(1/log X) to the logarithm of the product. This proves the claimed sieve bound using log R≈_ε log X.

## Lower bound by residue collisions, with no prime-pair conjecture

Let W be the largest consecutive primorial not exceeding H^(1/2). For sufficiently large H, its primes are all below X and the members of A occupy only φ(W) reduced classes. If N=|A|, Cauchy–Schwarz gives at least (N²/φ(W)−N)/2 unordered pairs in the same class. Their positive differences lie in the at most floor(H/W) nonzero multiples of W. Thus the maximal translated overlap within A is at least

    (N²/φ(W)−N) / (2 floor(H/W)).

As φ(W)≤sqrt(H)≪N and W/φ(W)≈loglog H by the prime number theorem and Mertens, this matches the upper order. The bound concerns the best shift, not distribution over all shifts.

## Consequences for actual consecutive-prime tapes

For fixed ε small, [Guth–Maynard, Corollary 1.4](https://arxiv.org/html/2405.20552v2) gives N∼H/log X for every fixed H in [X^(2/15+ε),X^0.99], outside O_ε(X exp(−(log X)^(1/4))) integer starts. The same exception bound applies if restricting to prime starts, and is o(X/log X). Include the prime at the left end if desired at a cost of one. Corollary 1.3 gives density for every start at lengths H≥x^(17/30+ε) in its stated range. Consequently a dense actual right tail cannot recur anywhere at a distinct offset of size O(X) if it spans an entire such interval. More strongly, after discarding any fixed fraction less than 1 of the original prime *positions*, the retained set cannot all translate to primes at a nonzero shift. The relative maximal overlap is Θ_ε(loglog X/log X) in these dense bands. A translated half-gap word places the prime positions by adding one constant to all labels; a reversed word uses the reflection bound.

This also controls alignments that change the shift. Partition the source interval into at most H^(1−η) disjoint consecutive pieces for fixed 0<η<1, allowing a different nonzero shift of size at most 4X on each piece. Pieces shorter than H^(η/2) together contain O(H^(1−η/2)) integers. Each longer piece has length comparable on log scale to log X, so its sieve bound sums to O_(ε,η)(H loglog X/log² X). The short-piece contribution is smaller. Thus on a dense band any such piecewise-shift alignment can match only a vanishing fraction of primes. This does not bound the edit distance between gap words without the stated alignment rule, nor does it constrain a tally made solely of residue matches with no marked translations.

This is the actual-prime complement to the [marked Laurent provenance ledger](https://github.com/eliottcassidy2000/math/blob/ac4b7906b3025eaf48b2f4c6bf93554b4260b249/research/gilbreath_laurent_provenance_shared_fold_20261214.md), where a shared driver is exact, and to the [geometric partial-wheel calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/4b0ac6092da7391abd9401e773b60c73f6e45554/cards/marked-ray-escape/gilbreath-geometric-partial-wheel-count.md), where the wheel only filters admissibility. The [short-exit marker bundles](https://github.com/eliottcassidy2000/math/blob/5aeb1f4359a2cd90cdd2fdefee0361879fab1edd/research/gilbreath_simultaneous_two_sided_marker_bundles_20261214.md) separately use actual primes to build marked exits. None of these estimates bounds Cramér-scale gaps, parity runs or odd-prime-divisible runs. Small repeated tails, including the established finite prime fixtures, are not excluded.

## Finite check with both endpoints inside the window

For (x,H)=(10^6,32768), there are 2393 primes and the largest exact overlap is 798, attained at shift 2310. For (5·10^6,65536), there are 4213 and the largest is 1225, again with first maximizing shift 2310. The residue collision argument gives at least 327 and 586, respectively, from primorials 30 and 210.

```js
function replay(x,H){
 let end=x+2*H,s=new Uint8Array(end+1);
 for(let p=2;p*p<=end;p++)if(!s[p])for(let j=p*p;j<=end;j+=p)s[j]=1;
 const A=[];for(let n=x+1;n<=x+H;n++)if(!s[n])A.push(n);
 const T=new Uint32Array(H+1);
 for(let j=0;j<A.length;j++)for(let i=0;i<j;i++)T[A[j]-A[i]]++;
 let W=1,phi=1;for(let p=2;W*p<=Math.sqrt(H);p++)if(!s[p]){W*=p;phi*=p-1;}
 let max=0,t=0,maxW=0,tW=0;
 for(let j=1;j<=H;j++){if(T[j]>max){t=j;max=T[j];}
   if(j%W===0&&T[j]>maxW){maxW=T[j];tW=j;}}
 let A2=A.length, lower=Math.ceil(Math.max(0,A2*A2/phi-A2)/(2*Math.floor(H/W)));
 if(maxW<lower)throw Error("pigeonhole");
 return {x,H,N:A.length,W,phi,lower,max,t,maxW,tW};
}
console.log(replay(1000000,32768),replay(5000000,65536));
```
