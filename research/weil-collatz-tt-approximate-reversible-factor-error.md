# A finite-prefix price for a reversible Collatz mark

The [TT rigidity mask](https://github.com/bjoernkjoshanssen/tt-auto/blob/968b04527849fc6e2e3b055f53733b6c06ae7fdb/TT_RIGIDITY.md) distinguishes exact reconstruction from success on generic inputs. The [periodic pullback calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/b1589df465f89fb4fc80dfa6d21bc5d450dbbd9a/abstract-concepts/tt-rigidity-collatz-pullback-two-extra-digits.md) shows that nonconstant exact periodic observables cannot survive indefinitely on the classical rails. Here is a quantitative version for imperfect, finite-prefix reversible observables on the fair 2-adic model.

Let T be shortcut Collatz on Z₂, h a mark determined by the first n parity bits (equivalently by the seed mod 2^n), and F an injection of the label set into itself. Let μ_a be the Haar probability of label a and let ε=Pr[h(Tx)≠F(h(x))]. Then
```
n ε ≥ 1 − Σ_a μ_a² ≥ 1 − max_a μ_a.
```
The order 1/n is necessary and sufficient to have two labels of probabilities bounded away from 0 and 1 and an approximately reversible update (here the sharp-order construction uses F=id). This is not an error estimate under positive-integer sampling conditioned on descent.

## Proof

Use the parity conjugacy to write T as the fair-bit shift. If none of the n one-step tests at times 0,…,n−1 fails, h(T^n x)=F^n(h(x)). A union bound and shift invariance make the probability of that equality at least 1−nε. But h(T^n x) and h(x) are independent because they use disjoint length-n windows. Hence the equality probability is Σ_a μ_a μ_(F^n(a)), at most Σ_a μ_a² by Cauchy–Schwarz and injectivity. Here probability weights of labels outside the support are zero. The same proof gives nε≥1−(Σ μ_a²)^(1/2)(Σ ν_a²)^(1/2) if the initial and length-n windows are independent but have different laws μ,ν and the total of the first n step-error probabilities is at most nε.

## Sharp order with a rare marker

For integer l≥2 set m=2^(l−1), n=m+l−1, and let h indicate whether the word 1 followed by l−1 zeros occurs at one of the m starts in the length-n window. If X is the number of occurrences, E X=1/2. Two placements with distance between 1 and l−1 cannot both occur; placements at distance at least l are independent. Thus E X²≤1/2+1/4, and Cauchy–Schwarz and Markov give 1/3≤Pr[X>0]≤1/2. On shifting one bit, interior starts stay; the indicator can change only if the lost start or the gained start carries a marker. Therefore ε≤2·2^(−l)=1/m for F=id. The successive n values grow by at most a factor two, so for any larger available prefix length one may use the largest such n no greater than the budget, obtaining the same O(1/n) scale.

This can be read on the named dyadic residue of an actual Collatz seed, but its probability statement is on Haar seeds: it uses independent initial and terminal parity blocks. There is no implication for any prescribed positive integer orbit. The proof uses the [parity-map cylinder chart](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), the atlas's [carrier-versus-observer distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/92a897ca2fe32aae45b14e2073d599325bc9350e/abstract-concepts/adaptive-mask-category-versus-measure.md), and the [first-crossing distinction](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md): recovering a label approximately says nothing about when an individual integer crosses its height wall. The same finite-window argument applies to an iid parity tape used as a Gilbreath control, not to the actual prime tape.
