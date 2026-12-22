# Linear logarithmic height fence for the literal Pascal prime rails

2026-12-22. Strengthens [Euclid's two-rail literal single-pulse theorem](https://github.com/eliottcassidy2000/math/blob/fc7ec9aa64dc4bb5f89fd2c0c28ce465266e365a/research/euclid-gilbreath-literal-isolated-pair-pascal-prime-rails-primorial-height.md) from a square-logarithmic to a **linear-logarithmic** bound, without any prime-gap conjecture or lower cutoff on the starting prime.

## Result

Let N=2^k, positive c, and let a sequence of distinct actual primes contain the baseline rail p_i=p_0+2ci at every index i in [0,N) with one specified binary digit b equal to zero, 0<=b<k. No primality hypothesis on the other index positions is needed. Then, uniformly in b,
```
log c >> N,
```
equivalently N=O(log c). In Euclid's literal isolated-pair Pascal family, choose any set bit b of the nonterminal marker y; its baseline contains precisely such a half-strip (possibly more). The terminal all-baseline case is even simpler. Thus N=O(log p_0) by the ordinary consecutive-prime bound c<p_0/2, and N=O(log B) under a certified baseline cap c<=B. These conclusions apply only to the strong literal common-height shape, not arbitrary moment data or the whole prime-gap array. Under a prime-tuple conjecture the exponential scale of c is attainable by the prior primorial construction, so the logarithmic order is the natural one.

## Two hits rather than one

Put H=2^b and M=2H. For an odd prime q, let delta=min(q mod M,M−(q mod M))>=1. Along a progression of candidate indices with step q, any consecutive stretch of indices whose bit b is 1 has length at most
```
B=floor((H-1)/delta)+1.
```
Indeed the residues sit in the cyclic half-interval [H,M-1]. Reversing the direction if necessary changes the step to delta<=H; while both consecutive residues remain in that half-interval, no modular wrap can occur. Hence each step moves delta positions in one direction. This proves the run bound.

Every residue class modulo q has at least floor(N/q) representatives among 0,...,N-1. If that number is >=2B+2, the class contains at least **two** baseline indices: otherwise at most B one-bits could lie on each side of its single baseline index, giving length <=2B+1. If q does not divide c, there is exactly one residue class of baseline indices for which p_0+2ci vanishes modulo q. But two distinct actual primes in that class cannot both equal q. Therefore q|c. This removes the need to assume q<p_0, and is why a sieve count of duplicated coverage is the right resource.

Independently, the first H consecutive indices are on the baseline. Every odd prime q<=H/2 therefore divides c by the same two-hit argument.

## Uniform large set of forced primes

Let X=N/128 (small N can be absorbed in the constants). For all odd primes q<=X with delta>=M/64=H/32, the run bound gives B<=32, and floor(N/q)>=128>=2B+2. All these q are forced divisors of c.

We show that they or the first-block divisors have total log weight Omega(N), uniformly in the dyadic period M. Use [Montgomery–Vaughan's Brun–Titchmarsh theorem, Theorem 2 and (1.12)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) in both of its forms: an arithmetic progression of modulus M in an interval of length X has prime count at most 2X/(phi(M)log(X/M)); an unrestricted interval of length Y>1 has at most 2Y/log Y primes. Also use the ordinary prime number theorem.

* If M>=X/2, the initial interval gives every odd q<=H/2=M/4>=X/8. Hence log c >= theta(X/8)-log 2 = (1+o(1)) X/8.
* If M<=sqrt X, bad residue classes have delta<M/64. For M<=64 no odd residue is bad. For larger powers of two exactly M/64 odd residue classes are bad, a fraction 1/32 of phi(M). Brun–Titchmarsh (apply with a positive starting point approaching 0) bounds their total prime count by X/(8 log X). PNT leaves a positive fraction of the primes up to X good.
* If sqrt X<M<X/2, the bad primes lie in intervals of radius M/64 about multiples of M. Cover by at most X/M+2 intervals of length M/32+2, with total length at most X/16+o(X). Every such interval has logarithmic size at least (1/2-o(1))log X; the unrestricted interval bound gives total bad prime count at most (1/4+o(1))X/log X. For the first interval intersecting zero, the same estimate follows directly from PNT on its length. Once again a positive fraction of primes up to X is good.

In the last two cases discard primes at most sqrt X, losing o(X/log X) primes. Each remaining forced divisor contributes at least (1/2)log X, so the log of the product is at least (3/8-o(1))X in the worst of these cases. In the first case the bound is (1/8-o(1))X. In particular the explicit asymptotic lower liminf log c / N >= 1/1024 holds. The constant is not optimized.

Note the division of methods: small periods use the progression form of the sieve; large periods use the short-interval form on bad arcs. Neither a global uniform discrepancy conjecture nor any assumption about the actual prime start is required.

## Exact finite residue replay

Enumerate for each bit b the set of odd primes q for which every residue class has at least two bit-zero indices. We may stop at N/4 since more residues cannot all have two representatives among N/2 baseline sites. Verify the sufficient modular test directly. The minimum over b of the computed log primorial divided by N, through N=4096, is displayed below. Floating point is used only to report log sums, not for the residue double-hit test.

```js
function run(K){let out=[];for(let k=4;k<=K;k++){let N=2**k,A=new Uint8Array(N/2+1);let P=[];for(let p=2;p<A.length;p++)if(!A[p]){if(p>2)P.push(p);for(let j=p*p;j<A.length;j+=p)A[j]=1}let min=Infinity,minb=-1,ds=[];for(let b=0;b<k;b++){let H=1<<b,M=2*H,s=0,num=0;for(let q of P){if(q> N/4)break;let C=new Uint8Array(q);let done=0;for(let v=0;v<N;v+=M)for(let i=v;i<v+H;i++){let j=i%q;if(C[j]<2&&++C[j]===2)done++}if(done===q){s+=Math.log(q);num++}if(q<=N/128&&(M<=64||Math.min(q%M,M-q%M)>=M/64)&&done!==q)throw Error("theorem")}
ds.push({b,num,s});if(s<min){min=s;minb=b}}
out.push({N,minb,min:min/N,forcedCount:ds[minb].num})}return out}
console.log(run(12));
```

Examples at N=1024,2048,4096 the minimum ratios are 0.13909,0.14713,0.15245 respectively (36,65,117 distinct forced odd primes in the minimizing half-strip). These finite values suggest much sharper constants but the all-N proof above does not depend on them.

## Three older routes

* [October odd multiplication-table central stitched sheets](https://github.com/eliottcassidy2000/math/commit/28a8e9691c478b94510f88d8433c4e6e65bc0637) distinguishes actual sheets and their odd modular seam, including the +-1/4 pair. Here a bit-zero half-strip is retained as a true set of prime sites, while circular step distance controls which sheet a progression can occupy.
* [June Lonely Runner descent to the two-residue doublet](https://github.com/eliottcassidy2000/math/commit/32066f11096544d0cf2a424c312fd253b03eb9e0) emphasizes that the two-element core is distinct from a scalar aggregate. In the prime rail, two baseline hits in every residue class remove the otherwise exceptional prime q=p_i.
* [December robust periodic prime template deletion sieve](https://github.com/eliottcassidy2000/math/commit/9b94f0d30407991e519891bbac66882ff21f90bd) uses short-interval Brun–Titchmarsh to price retained fixed candidates. The present two-scale use of the same theorem bounds the density of bad step residues; no periodic gap pattern or repeated complete lane is required.

Next: look for an analogous positive-density collection of named half-strips in the literal two-pulse and signed cluster families. A residue syndrome alone does not supply such actual rails, so the general Gilbreath conjecture remains open.
