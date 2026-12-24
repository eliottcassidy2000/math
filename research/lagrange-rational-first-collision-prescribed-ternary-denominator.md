# First positive free-word collision with a prescribed ternary denominator

Let a≥1 and L≥1. Require the reduced positive rational input denominator to be 3^a C, with gcd(C,3)=1, ord_C(3)=L (order 1 at C=1). Set A_j=3^j−2^j, r=a+L and

    n0 = a + bitlength(floor(A_r/A_a)).

Then the earliest collision is always n0 or n0+1. It is n0 except possibly for finitely many pairs (a,L), and both possibilities really occur. In particular (a,L)=(4,3) first collides at length 10, one later than the free-weight cutoff. This continues [Heraclitus's numerator extremum](https://github.com/eliottcassidy2000/each-problem/commit/1ea38f6dd0101c8b37ddb5636d2af88db42a85b5) and the [all-order result without a prescribed 3-part](https://github.com/eliottcassidy2000/math/commit/3c56c6f0ec1bf87788d5e1261d3be6bd91c1c51e).

## Keep both denominator labels

A collision between unequal weights q,q+d forces q≥a and d a positive multiple of L; the previous extremal argument therefore rules out n<n0. To construct, place a ones at the end of the lighter word and r ones initially at the start of the heavier word. The gap between the integer offset numerators is Δ(n)=2^(n−a)A_a−A_r. A positive candidate root has numerator equal to this gap after any displacement and raw denominator 3^a(3^L−1).

Modulo 3 the lighter numerator is −2^n and the heavier numerator is 2 to the power of the last one position. Consequently the collision numerator is nonzero mod 3 exactly when the heavier last-one position has the same parity as n. There are two small displacements preserving that parity:
* If r−1 already matches n, use the original word and the word moving its last one two places right. Their offset increases are 0 and 3·2^(r−1).
* Otherwise move the last one one place right. For the second choice also move the penultimate one one place right. The increases are 2^(r−1) and 5·2^(r−2).

For L≥3, n0−r≥2 because A_r/A_a>3^L. Thus both words fit already at n0. Their numerator differences are 3 times a power of 2. By [Bang–Zsigmondy](https://zenodo.org/records/2131326), at least one preserves a primitive odd prime of order L on reduction, while both preserve precisely 3^a. Both are positive if Δ(n)>3·2^(r−1). At n0+1, Δ>A_r>3·2^(r−1), because r≥4. This proves the unconditional one-step bound.

The small orders are exact at n0. For L=1 and a≥2, n0=a+2 and the unchanged words have positive gap 3^a−2·2^a and correct parity; for a=1 shift the last one by one at n0=4. At L=2 and a≥2, n0=a+4; moving the last one once gives gap 7·3^a−14·2^a>0 and correct parity. At a=1 the unchanged words at n0=6 suffice. The numerator is odd in both L=2 cases, so the factor 8 is retained and has order 2.

## Why only finitely many pairs can miss n0

Put m=n0−a, h=(2/3)^a. If the small-displacement certificate fails, write ε=2^m(1−h)/3^L−1. The inequality 0<Δ≤3·2^(r−1) gives |ε|≤(2/3)^r. The quantity ε is nonzero because 2^m(3^a−2^a) is even. Also m=O(L+1) uniformly, since A_r/A_a≤3·3^L. The exact lower bound for the nonzero fixed-base expression 2^m/3^L−1 is polynomial in L, by [Matveev](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf). Yet that expression is positive and at most 6h, using (1+ε)/(1−h)−1. Thus a=O(log(2+L)). Apply Matveev again to the three rational bases 2,3,1−h. The third has logarithmic height O(a+1), so |ε|>exp(−K(a+1)(1+log(2+L))) for an absolute K. Comparing with |ε|≤(2/3)^r now forces L=O(log²(2+L)). Hence L, and then a, are bounded. This proves finite exceptional support, not a practical exhaustive cutoff.

## One sharp exception and an exact audit

At (a,L)=(4,3), n0=9. Weights q≥5 cannot overlap even at gap 3: for q=5 and q+d=8, the largest lighter numerator is 3376 and the smallest heavier is 6305, and the bound is monotone. For q=4 and r=7 the extreme gap is just 21; the next heavier offset costs at least 64, and the next lighter offset loses at least 432. So only the two extremal words collide positively, and the numerator 21 cancels a factor of 3 from the denominator, leaving the wrong exponent. At length 10 the unchanged pair gives numerator 2101 over denominator 2106=81·26. This is reduced and has ord_26(3)=3 as required.

An exact audit for 1≤a≤200, 3≤L≤180 flagged only (3,6),(4,3),(4,8) as needing anything beyond the two-displacement bound. Direct enumeration of positive collision pairs at n0 gave exact witnesses 29/19656 and 5135/531360 for (3,6) and (4,8), respectively. Thus (4,3) was the only actual delay in this audited box, not necessarily globally.

## Archive splices

* [One-extra-digit affine swap cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-swap-cubes-primitive-lifts-and-one-extra-ternary-digit.md): a literal move changes a higher ternary read without losing the needed lower information. Here the displacement pair protects a primitive factor after enforcing the 3-adic digit.
* [Binary tripling carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-tripling-carry-uniform-signed-interval-and-dyadic-block.md): dyadic moves must retain their actual sign/residue sidecar. Here the final one position, not just weight, decides exactly whether 3 cancels.
* [Depth-five signed collar](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-depth-five-bottleneck-offset-signed-collar.md): the formal slope fence can be unattainable because of a real offset. The length-nine failure is another finite nonattainment, with a different carrier.
* Read [Plasma word_values L745–810](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/word_values.tex#L745-L810): coupling changes the component-dependent parity slope at the prescribed time. That is not the residue condition controlling collisions of free words here.
