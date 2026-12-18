# Full endpoint counting sharpens the growing-depth hub rarity bound

Let N_m(X) count starts of actual consecutive-prime cap-291 hub runs of at least m returns, with any positive integer dilation and any word choices, lying wholly below X. The [mandatory endpoint sieve](https://github.com/eliottcassidy2000/math/blob/496fb7a636b839005cf97b48edc18abd4fd89586/research/littlewood-gilbreath-dilated-hub-growing-depth-prime-rarity.md) pays no union over words but uses only 143r+1 tests for a prefix of r returns. At growing depth that union is affordable. Keeping **all 180r+1 endpoints** raises its leading rarity coefficient from 143c/2 to **90c** when m≥ceil(c log log X), unconditionally for this particular shape. Averaging over dilations also gives an explicit finite multiplicative refinement, instead of bounding the worst loss from primes dividing one dilation.

Put z=(log X)/4, R=60060r, K=180r+1, and let D_r be the product of the primes that individually block every r-return word at its undilated endpoint offsets. All these primes are ≤K, since a larger prime has more residues than endpoints. Set
```
B = 108^r · ∏_(R<p≤z) (1−K/p).
```
For all sufficiently large X and any 1≤r≤m with R≤z, the following bound holds with an absolute implied constant:
```
N_m(X) ≪ z + X min(1/D_r, sqrt(B/D_r)).
```

## Average the dilation surcharge

Discard starts x≤z for O(z). Every remaining solution has D_r|d: if an individually blocking prime p does not divide the dilation d, multiplication by d permutes its residues and there is no possible starting phase. No endpoint equals p here. Fix an r-return physical word; it has K distinct endpoints in [0,R]. For R<p≤z and p∤d they remain distinct residues. CRT over these primes bounds the count for a fixed d by
```
2X · ∏_(R<p≤z) (1−K/p) · ∏_(R<p≤z, p|d) (1−K/p)^(-1).
```
The CRT modulus is at most the primorial through z, hence less than sqrt(X) for large X by the prime number theorem. All factors used below are coprime to D_r because D_r has no prime above K<R.

Write f(p)=K/(p−K) for R<p≤z and zero otherwise. Expanding the last product over squarefree divisors shows
```
Σ_(d≤Y, D_r|d) ∏_(p|d) [1+f(p)]
  ≤ (Y/D_r) · ∏_(R<p≤z) [1+K/(p(p−K))] ≪ Y/D_r .
```
For the inequality, a squarefree divisor a supported on the tested primes divides at most Y/(aD_r) of the dilations. For the last bound, sum over integers greater than R: K Σ 1/[p(p−K)] ≪ K/R, bounded uniformly. This explicitly absorbs all exceptional divisibility without case splitting or a worst-dilation error.

There are 108^r words, so the small-dilation bound is ≪ XBY/D_r. For d>Y, each starting prime consumes a distinct first prime gap of length at least Y, giving ≤X/Y starts. Optimize at Y=sqrt(D_r/B) if B D_r≤1, and otherwise use the direct large-gap bound X/D_r valid for all dilations. This proves the finite bound. There is no assumption that the endpoint patterns are realized, and dropping the consecutive condition on the small-dilation side only enlarges the counted set.

## Leading and next visible terms

Write L₂=log log X, L₃=log L₂, L₄=log L₃ and fix r=ceil(c L₂). [Mertens' reciprocal-prime estimate](https://web.williams.edu/Mathematics/lg5/mertens.pdf) gives
```
Σ_(R<p≤z) 1/p = L₃−L₄+o(1).
```
Here log log z=L₃+o(1), while log log R=L₄+o(1). The logarithmic product remainder is o(r), since Σ_(p>R)1/p² ≪ 1/(R log R) by the prime number theorem and partial summation. The [individually forced prime-product asymptotic](https://github.com/eliottcassidy2000/math/blob/c0446809c23abca05578602d5808747b2b9efdc0/research/weil-gilbreath-hub-sharp-exponential-dilation.md) gives log D_r=(κ+o(1))r for κ=29.33976973604… . Consequently the fraction of possible starts is at most
```
exp(−90c L₂(L₃−L₄) + [1 + (c/2)(log 108−κ)]L₂ + o(L₂)).
```
In particular the leading exponent is −(90c+o(1))L₂L₃. The 108 choices cost only O(r) in the logarithm, much smaller than the extra 37r reciprocal-prime charges. Dividing by π(X) contributes the +L₂ term in the display. For fixed r or for other plateau families this is not a substitute for the appropriate fixed-depth Selberg proof. This bounds rarity, not maximum length, and has no implication for the leading Gilbreath boundary.

## Power-log depths: the compulsory-only crossover moves to 0.827777…

Independently, [Erdős](https://github.com/eliottcassidy2000/math/blob/570198fa5ec36fddbd5cc6c244f11c4032ccf445/research/gilbreath-growing-hub-full-endpoint-sieve.md) obtains the full-endpoint leading 90c, and [Hardy](https://github.com/eliottcassidy2000/math/blob/106b31c691495c829938d4e36f3ee6f16d3f812c/research/hardy-gilbreath-compulsory-dilation-refines-actual-start-rarity.md) incorporates compulsory divisibility in the mandatory-endpoint sieve. The averaged finite inequality above combines them without a divisor-uniformity loss. When r=floor((log X)^α), 0<α<1 fixed, the full-endpoint product gives the exponent per return

    max{κ, (κ+180 log(1/α)−log 108)/2}.

In this statement the fraction is bounded above by exp(−r times the displayed exponent + o(r)), since log log X=o(r). The full-endpoint sieve improves over charging only D_r precisely for

    α < exp[−(κ+log 108)/180] = 0.827777764565… ,

instead of exp(−κ/143)=0.814506219548… for the mandatory-only version.

The [independent block grouping](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-hub-block-grouped-prime-start-sieve.md) is compatible with averaging as well: for each grouping cell replace K by the number of its shared endpoints, apply the same uniform averaged surcharge bound, and sum the finite cell products before optimizing Y. On the reciprocal-prime scale this gives max{κ,(κ+B(log(1/α)))/2}, with B the block entropy function in that work. It does not change the crossover: at λ=(κ+log108)/180 the fully split option is already optimal among those groupings, and B(λ) is increasing (each nonempty partition's contribution before the logarithm is a decreasing sum of exponentials). This is a boundary for the present upper-bound methods, not a transition in the occurrence of actual runs.
