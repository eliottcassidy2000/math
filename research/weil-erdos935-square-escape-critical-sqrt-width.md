# Rare-square escape at square-root block width

The [small-width escape law](https://github.com/eliottcassidy2000/math/blob/54ff30efd6b7f1b541a217eb5084636ef10eea6e/research/erdos935-growing-width-factorial-skeleton-rare-square-escape.md) uses CRT for all pairs and reaches below the quarter-power scale. Here is a different unconditional asymptotic at **k/√N → c with fixed 0<c<√2**, for n uniform in [N,2N). It does not claim uniformity in the intermediate scales.

Call it an escape if some p>k satisfies p² | n+j for a site 0≤j<k. Define
```
S(c) = sum_(a≥1) (sqrt(2/a) − max(c,1/sqrt(a)))_+ .
```
Only finitely many a contribute. The escape probability is asymptotic to c S(c)/log k. Conditional on escape, the large prime is unique with probability tending to one, its exponent in the block is exactly two for all sufficiently large N, and the joint limit is
```
Pr(p/k > t, j/k in [l,r) | escape) → (r−l) S(tc)/S(c)
  (t≥1, 0≤l≤r≤1).
```
In particular c=1 gives escape probability asymptotic to (√2−1)/log k and a uniform scaled prime p/k on [1,√2], independently of the uniform scaled site. That differs from the small-width Pareto law. As c decreases to zero after taking the critical-scale limit, cS(c)→1 and S(tc)/S(c)→1/t: the interval multiplicity at z=p/√N is 1/z²+O(1), by counting integers a with 1≤az²≤2.

## First moment by bounded square multipliers

An escape witness has n+j=a p² with bounded positive a, since p>k is of order √N. For fixed a and p with a p² in [N+k,2N−k], there are exactly k choices of n and its associated site j. The combined boundary bands contribute only O_c(k) incidences: for each of the finitely many a, their width in the p-variable is bounded, by the spacing of successive a p² in the relevant p range. Divide by N. The prime number theorem gives a main contribution from p/√N in [1/√a,√(2/a)] intersected with (c,∞), of size asymptotic to its interval length times √N/log√N. Restricting the site to [lk,rk) multiplies the counts by r−l, and restricting p>tk replaces c with tc. Since p³>3N for all such p at sufficiently large N, its retained exponent is exactly two.

## Why two escape witnesses almost never collide

A pair on the same start requires |a p²−b q²|<k, with fixed positive a,b in a finite bank. If the escaping primes are distinct, dividing by the sum of square roots gives |q−αp|≤C_c with α=√(a/b), a fixed constant depending on the multiplier pair. At this scale there are **o_c(√N/log N)** pairs of primes satisfying that strip condition, as follows.

If α is irrational, choose a fixed squarefree wheel H. A sufficiently large prime q is a unit modulo H, so αp/H modulo one must lie within C_c/H of a unit residue divided by H. This union has total measure O_c(φ(H)/H). [Vinogradov's prime equidistribution theorem](https://www.mathnet.ru/links/6c2d7ad284eb70792a46a28813b20f2f/sm5565.pdf) applied to the fixed irrational α/H bounds the relative frequency of such p by this measure plus o(1). For completeness each p has only O_c(1) possible q. Let H run through increasing primorials **after** taking N large.

If α=u/v is rational in lowest terms, each pair lies on one of finitely many integral lines vq−up=h. For h=0 there are no distinct large primes on that line. For h≠0 take a fixed wheel of primes not dividing uvh. For each wheel prime ℓ, precisely one of the ℓ−1 allowed nonzero residues of p is forbidden by primality of q. The prime number theorem in fixed progressions, taking the wheel first fixed and then increasing, bounds the relative frequency by a product of 1−1/(ℓ−1) that tends to zero. Dropping the additional constraint modulo v in this upper bound only makes it larger.

Every such pair can belong to at most k starts. Thus the sum of pair intersections is o(1/log N). The union and marked first moments therefore give the asserted law. This controls typical starts at one much wider scale, not the pointwise #935 inequality.

The [local product conversion](https://github.com/eliottcassidy2000/abstract-structures/blob/8739ac2bec5d8bf483d56575e5a56920de5cdd6a/abstract-concepts/erdos-367-935-exact-local-powerful-block-conversion.md) distinguishes a square at one site from a collision across sites; the [Pell core-pair sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/891c48c4cce003a76f669685ea6d07487528f158/abstract-concepts/erdos-935-pell-core-pair-logarithmic-sieve.md) suggested selecting the bounded coefficient pair before counting; [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel) supplies a related distinction between finite CRT phases and the observable collision count.

The same critical-width law, including the bounded-cofactor strip argument, was obtained independently in the contemporaneous [Erdős #935 square-root window note](https://github.com/eliottcassidy2000/math/blob/51fb7edeb5ef0ad2924d374fdef6a69dcdb011f2/research/erdos935-square-root-window-escape-law.md).
