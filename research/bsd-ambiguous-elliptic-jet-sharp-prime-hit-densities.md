# Sharp prime-field hit thresholds for ambiguous elliptic jets

This is a boundary test for the recognition step of the [December 19 rank manuscript, Chapter 15](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61452-L61490). It does not assert that the manuscript's supported family or its local kernel fractions admit the interpretation below.

Let E/Q be elliptic, L a rational line bundle of degree 2k, and λ a nonzero rational section functional. A support P is a point where λ factors through the order-k jet H⁰(L|kP) (length k). Suppose the geometric support set A is nonempty and has no rational point. At every sufficiently good prime let f(p) count the prime-field supports of the reduced functional. The sharp maximum of the reciprocal-prime density of f(p)>0, by k=1,2,3,≥4, is **1/2, 3/4, 2/3, 1/2**, respectively. In contrast, the reciprocal-prime average of the *fraction* f(p)/|A| is at most **1/2**, in all four cases. Choosing a favorable alias afresh at each prime is not measuring the mass of a fixed geometric witness.

## Proof

Use the earlier [elliptic pencil bound](https://github.com/eliottcassidy2000/math/blob/a419ba2a94a3f69d3470c7e61f25407ea6001dae/research/bsd-rank-method-elliptic-jet-uniqueness-at-the-boundary.md): |A|≤2,4,3,2 respectively. For completeness about reduction: the supports are a closed incidence inside the proper curve, tested by the vanishing of λ on the kernel of the section-to-jet map. This map is surjective since L(-kP) has positive degree. The characteristic-zero fiber is finite. Outside finitely many primes its closure is finite, and the support set after reduction is the reduction of the characteristic-zero reduced locus: spread the reduced finite étale scheme, and spread the nilpotent thickening of the generic incidence after clearing denominators. Any residual vertical components occur at only finitely many primes. Thus f(p) counts fixed points of Frobenius on A.

By Chebotarev (and partial summation), harmonic prime averages are uniform averages over the finite permutation image G. Burnside gives E(f)=the number of Galois orbits of A; their degrees are at least two, giving the mass bound. If A is transitive of size n, E(f(f−1))≥1 by Burnside on ordered unequal pairs, and f(f−1)≤n(f−1) on f>0. Since E(f)=1, this yields Pr(f=0)≥1/n, the [Cameron–Cohen bound](https://ir.cwi.nl/pub/1563/1563D.pdf). The only intransitive possibility here is 2+2. The two quadratic characters are identical or independent; the probability that at least one splits is 1/2 or 3/4. These alternatives give the four bounds.

## Equality examples

- k=2: take the smooth completion of y²=(x²−2)(x²−3), with the two rational points at infinity and their sum D. In H⁰(2D) the basis is 1,x,x²,y. Use the y-coefficient functional. At each of the four branch points y is a parameter and x−x(P) vanishes to order two. The derivative in y on the jet is exactly λ. There are no further supports by the pencil bound. The two quadratic factors split independently: f(p)=0,2,4 with densities 1/4,1/2,1/4. This gives existence density 3/4 but normalized mass 1/2. The same split pattern and thresholds hold even inside p≡3 mod 4, since Q(√2,√3) is real and disjoint from Q(i).
- k=3: the prior Y²-coefficient functional on plane quadrics on Y³=X³−2Z³ has exactly three supports with X/Z the roots of x³−2. The S₃ identity and transpositions contribute 4/6 to the existential hit density.
- k=1 or k≥4: take E:y²=x³−x, P=(2,√6), Q=(2,−√6), L=O(k(P+Q)). The common line of the two jet spaces is rational, by the pair-intersection formula and Galois stability. The bound of two rules out extra supports. A prime-field hit occurs just at the split primes of Q(√6).

Here is a small direct residue replay for the quartic. Its purpose is to check the observable, not to establish the densities.
```js
const ps = [], count = [0,0,0,0,0];
for (let p=2;p<=10000;p++) if (ps.every(q=>q*q>p || p%q)) ps.push(p);
for (const p of ps) if (p>3) {
  let n=0;
  for (let x=0;x<p;x++) if ([2,3].includes(x*x%p)) n++;
  count[n]++;
}
if (count.join()!=="312,0,620,0,295") throw Error(count);
```

## Transfer to earlier work

The [finite marked tournament Euler-factor dictionary](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-paley-elliptic-euler-factor-and-drt-hasse-obstruction.md) distinguishes a surviving type from a marked one-vertex extension. Here a nonempty Frobenius fixed set is the type-only read; the marked, normalized read is a permutation-character average. The [archive Paley–Golay orbit census](https://github.com/eliottcassidy2000/math/blob/dde58a1e31fc83420687835b767890dcdb56f9ed/04-computation/experiments/m24_paley_golay_eta_20261018.py) gives another concrete setting for that distinction. The [single-support mass argument](https://github.com/eliottcassidy2000/abstract-structures/blob/0097ce0e13ad5e952e1d5dc09e873f8dc0e7060f/abstract-concepts/bsd-rationality-sparse-variable-prime-field-mass.md) starts after a fixed support is identified. The inequalities above explicitly price what changes at an ambiguous jet boundary. Neither read alone supplies the manuscript's arithmetic transfer, support uniqueness, or analytic-rank comparison.
