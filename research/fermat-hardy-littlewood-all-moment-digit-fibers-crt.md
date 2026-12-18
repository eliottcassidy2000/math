# All finite positional-moment marks, with a nearly exponential CRT window

The fixed-histogram theorem [fbf44494](https://github.com/eliottcassidy2000/math/commit/fbf4449433855ead2fcb53d17de1c1c1c9e1bd66) and its sparse-carry improvement [473d0710](https://github.com/eliottcassidy2000/math/commit/473d07102eaf52975099ed841c25b0b61bd23653) preserve counts of each digit. Here we also preserve the positional moments of *every* digit class, through an arbitrary fixed order. The exact unavoidable CRT obstruction becomes a power of b−1, not merely b−1. This is an integer-carrier theorem, not a prime-weighted asymptotic.

## The theorem (proved)

Fix b≥2 and r≥1. Take k independent uniform base-b digits d_i, i=0,...,k−1, with any fixed external leading digits and suffix. Leading zero in this variable block is permitted. Let N be the resulting integer and record the entire array F consisting of

    M_{a,j} = sum_{i:d_i=a} binom(i,j),  0≤a<b, 0≤j<r.

In particular r=1 is the histogram. Higher r also records the equal-sum Prouhet/Tarry–Escott positional constraints for each digit. For m coprime to b, put g=gcd(m,(b−1)^r) and n=m/g. The residue c(F) of N modulo g is fixed by F: expand b^i=(1+(b−1))^i through order r−1. Define the relative discrepancy of a nonempty fiber by

    E(F,m) = max_{a≡c(F) mod g} |n Pr(N=a mod m | F)−1|.

With constants depending on b,r, for log n ≤ c k/log(k+2),

    E_F E(F,m) = O(exp(−c1 k/(1+log n))).

The expectation is over a uniformly random digit word (size-biased fibers). The same bound applies with the deterministic phase contributed by all fixed external digits, and n=1 is exact. More quantitatively, for any fixed D,A>0, by reducing c depending on b,r,D,A we obtain E(F,m)≤O(k^−A) for **every** fiber having probability at least k^−D, simultaneously as a deterministic statement for each allowed modulus. There are only (k+1)^{O(br²)} possible moment arrays: each M_{a,j} is between 0 and k^{j+1}. Thus almost every word (outside O(k^−B) for any fixed B, choosing D large enough) lies in a fiber having the stated uniformity for all such moduli. Unlike the histogram-only theorem, this does not claim uniformity in every arbitrarily rare fiber.

## Two switch templates, one exact gcd

For s=2,3 form P_s(z)=prod_{j=0}^{r−1}(1−z^{s^j}). Each exponent is a distinct subset sum; each of the 2^r coefficients is ±1. On the indicated positions, swap 0/1 according to this sign stencil (positive positions all 1/negative all 0, or the opposite). Leave all other digits unchanged. Since (z−1)^r divides P_s(z), this involution preserves every recorded M_{a,j} including the position moments of the zero class. Each switch changes N by ±b^{u+i}P_s(b), where u is the fixed suffix length and i the translate. The sign orientation is immaterial.

Let C_s=P_s(b)/(b−1)^r. Then gcd(|C_2|,|C_3|)=1. Indeed for every j,l, gcd(b^{2^j}−1,b^{3^l}−1)=b−1, since gcd(2^j,3^l)=1. Dividing both factors by b−1 gives pairwise coprimality between the two products. Thus the gcd of actual switch responses is exactly (b−1)^r, with no hidden additional prime. For r=2 the 2-template is 1001 ↔ 0110 and the 3-template marks positions 0,1,3,4. The gcd identity was independently checked for all b=2..16,r=1..8 (120 checks). This exact gcd is the analogue of a saturation calculation; it is not a claim that a single finite word can execute every integer linear combination.

## Proof of the averaged Fourier contraction

For a character h mod m, the phases of the two switch types at translate i are h b^{u+i}(b−1)^r C_s/m mod 1. After quotienting by the g deterministic characters, absorb the fixed invertible multiplier b^u (b−1)^r/g into the frequency and write them as eta_{s,i}=h b^i C_s/n mod 1 with h mod n. A pair of initial phases determines h mod n because the C_s are coprime.

Use centered representatives and call i active if either phase is at distance at least epsilon=1/(2(b+1)) from an integer. Of G active translates for which both templates fit, greedily keep ≥G/K disjoint whole blocks, with K depending only on r, selecting at each block a type with an active phase. This selection is deterministic given h, not the digits. Random independent uniform digits give either compatible binary switch pattern with probability 2 b^{−2^r}; the unspecified positions in the block need not be zero. Condition on the orbit of this bank of commuting involutions. It fixes F exactly, and a switchable block has a fair independent orientation under the uniform law. The absolute character expectation on the orbit is a product of contraction factors, at most cos(pi epsilon) per compatible block. Averaging over independent blocks and using conditional Jensen yields

    E_F |E(e_m(h_original N)|F)| ≤ exp(−c0 G).

Nothing here assumes independence *conditional on the moment array*. Independence is used before conditioning, on the full uniformly distributed digit word, to bound the size-biased average.

## Sparse simultaneous carry code

Let L=ceil(log_b(n+1)). At each of the L transitions, both centered phase orbits have bounded integer carries t_{s,i}=b eta_{s,i}−eta_{s,i+1}. If neither endpoint is active, both carries are zero, since their absolute value is strictly less than one. If v positions in a block of L+1 are active then at most 4v carry entries can be nonzero across both orbits. A pair of carry strings identifies each initial phase in an interval of length b^(−L)<1/n, hence identifies h uniquely. Zero active positions imply h=0. For v≥1 the number of such frequencies is at most (C_b(L+1)^4)^v (choose nonzero entries and values, or first choose active positions and bound the two adjacent carries). Split all fitting translates into J disjoint index blocks of L+1 positions; J is of order k/(L+1) in the asserted range. Each block's phase count is a cyclic multiplication-by-b permutation of the same frequency grid. Hölder across blocks gives

    sum_{h≠0 mod n} exp(−c0 G(h))
       ≤ sum_{v≥1} [(C_b(L+1)^4) exp(−c0 J)]^v.

For J≥C log(L+2) this is O(exp(−c0 J/2)). Fourier inversion on each deterministic coset bounds the relative discrepancy by the sum of absolute nondeterministic coefficients. Average, apply the displayed estimate, and divide by Pr(F) for individual fibers. Choosing log n≤c k/log(k+2) with sufficiently small c yields any prescribed polynomial accuracy after this division. Since the polynomial-size list of fibers is independent of m, the exceptional *words* discarded for the uniform individual-fiber conclusion need not be union-bounded over moduli.

## Concrete twin separation and the boundary of transfer

Base 7: 7547=(31001)_7 and 7259=(30110)_7 share the histogram and the first positional moment of every digit. 7547 and 7549 are prime (trial division through 86); 7259=7·17·61 and 7261=53·137. They agree modulo (7−1)^2=36, and the differing four-bit switch changes the integer by 288. A second switch type changes it by 2052, making their gcd 36. A fixed suffix can absorb the +2 carry independently of the switch bank. Thus even these stronger marked digit arrays cannot force the twin verdict; they do permit exact local wheel counting on typical fibers in the stated range. A prescribed CRT root in an allowed class has relative density 1/n up to the error; unions of roots inherit it.

Gilbreath/Pascal analogy: Prouhet translates are signed products of finite-difference stencils. The same algebra creates overlapping Rule-90/Pascal masks in the binary projection, but integer radix evaluation retains the signs and exposes the exact torsion (b−1)^r. No bound on prime-gap apex heights follows from this modular identity.

The [small-product mass bound c9873eae](https://github.com/eliottcassidy2000/math/commit/c9873eae392b0a9529e54487fe33eda1bf4661a1) applies to actual twins: all two-mark products in this improved exp(c k/log k) integer range still contribute at most O(1/(log log X)^2) of the target scale, since k is order log X. So moment-preserving switching is a structural decoder, not a completion of the positive triangle test. It would need a power-scale distribution theorem or a genuinely different pooling argument.

## Historical cross-reads

- [Adelic trinomial constant-term synthesis](https://github.com/eliottcassidy2000/math/commit/5ad1080f424397999ee5a4dec6b935abec4cf968): Kummer carry counts feed finite-place Newton polygons, while a different archimedean root-modulus test can separate cases not split at the tested finite places. The present carry code uses finite-place arithmetic for counting modes; it does not establish that archive's conjectural uniform separation.
- [Pollock paired Pell-Ferrers edit](https://github.com/eliottcassidy2000/math/commit/0119cde603ec76580d1de3ffb7afa162e6963df9): offsets with S1=−3,S2=3a,S3=3 make a unit change to both five-row tetrahedral and octahedral totals. The reusable idea is to cancel a fixed list of moment constraints before changing the object. Here Prouhet cancels *all* digit-class moments up to a chosen order exactly.
- [Lonely Runner multi-fold correction](https://github.com/eliottcassidy2000/math/commit/811daf82e1712eb402047f757afea2d6850bb920): the binding pair grid moves to 154+1 at internal rungs 4,5, giving 17/155 and 19/155 even though the common 2/25 floor survives. This is a separate warning not to extrapolate from easy cycle clocks to all scales, and an unrelated occurrence of the base-7 permutation 155.
