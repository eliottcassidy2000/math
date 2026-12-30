# After the thirteen cancellations and at the sixth neighbor

**OPEN.** Hardy’s circle conjecture and existence of a Moore graph of degree 57 remain unresolved. The results here concern estimates for the actual disk and distances between hypothetical completions, respectively.

## The circle

**PROVED.** At $R=M^{41/40}$, with $R$ the radius and $M$ a dyadic spectral scale, the error exponent on $M$ in [the smoothed fourteen counts](../cassidy_near_zero_20261229/EXPANSION.md) decreases from 1.925 to **1.92125**, up to arbitrary epsilon. This is an exponent of the normalized remainder, not an exponent of the circle discrepancy. The target here is about **0.006274764**.

* [FULLTURN](FULLTURN.md) gives the strongest count, with $TV^{-6.3}$ in the second term. It builds on the [concurrent 6.242 proof](../../../research/torus-hardy-sites.md) by grouping the bottom with its adjacent run, splitting the central bin and using the reciprocal exponent pair $(1/9,13/18)$. The $2\pi$ moment on the original shell grid now has an arbitrarily small exponent loss.
* [SITES](SITES.md) bounds the number of $1/\sqrt M$-separated sites of height $V\ge1$ in length $T$ by $M^\epsilon(\sqrt M V^{-2}+TV^{-31/5})$ up to a constant. Taking differences twice converts a squared distance to a product of two differences. Grouping consecutive reflected scale intervals prevents a loss growing with the number of scales.
* [BUDGET](BUDGET.md) gives the remainder, the enlarged high-band range and the new $31/5$ grid moment. The [derivative-only argument](ERROR.md) independently gives $1.9247984011\ldots$ and explains the earlier cubic saving.
* [SHIFTS](SHIFTS.md) integrates the [concurrent squarefree-product reduction](../../../research/torus-hardy-coprime.md). At order 160, in bands $M\le R\le M^{1.03}$, the signed test may now discard every pair with $|vm_i-um_j|\le M^{9/16}$ for the prescribed ratios, including equal scales. It uses a common smooth average. This equivalent test still needs cancellation on the surviving factorizations.

The inherited mechanism was a sixth moment together with a maximum derived from the same $r_2$ in both domains. The [integer spectral perturbation](../cassidy_concentration_20261229/INTEGER.md) shows why size and support of the coefficients do not force the necessary maximum. A first reflected-index choice would have overshot the reciprocal phase range by one bin. The repaired choice leaves the top bin unpaired and treats the middle bin separately. The correction is incorporated into the proof. No value obtained with the overshooting indices is used.

## The exterior graph

All three results assume fixed erased data in a labeled four-branch chart. They do not compare arbitrary Moore graphs after arbitrary relabelings.

* [SIX](SIX.md) raises the [8,160 bound](../cassidy_near_zero_20261229/LATIN.md) to **8,400** replaced old edges, or **8,707** when every row loses at most six neighbors. A removed edge with changed degrees five and six forces a matching on two lists of 46 common contacts.
* [PACKING](PACKING.md) shows that two gains fix a six-neighbor exchange and limits a row to **1,768** candidates. It packs companions of one gain through size eight.
* [READINGS](READINGS.md) combines the calibrated angle with the fixed value of $L^2+L$. One placement template suffices to distinguish a fixed reference from every alternative in each of its charts, simultaneously over all roots and choices of four branches. At maximum changed degree six, **2,364** exact readings must differ in each chart and **2,903** in one designated chart. This is an existence theorem for the template. Exact observations at all sites are used.

The common research move is to retain both endpoints before taking absolute values or counts. On the circle it retains a product phase. On the graph it retains the action of $L$ on the histogram vector. The angle specifies a dilation ratio on the first side and a histogram decoder on the second. Neither side transfers the bounds of the other. The use of the [exactification principle](../../../00-navigation/META-PATTERNS.md#exactify-before-interpreting-a-decimal) concerns strict parameter margins and finite probability bounds.

## Reproduction

The proofs are written arguments. The exact computations check the indicated inequalities, profiles and margins. From this directory run

```sh
for file in powers scales turn shift_checks check_six marks
do
    python3 -B "$file.py" | diff -u "$file.out" - || exit 1
done
```

The [degree checker](check_six.py) and [placement checker](marks.py) enumerate necessary integer inequalities or relaxed profiles. They do not enumerate Moore completions. The [three-scale comparison](scales.py), [derivative comparison](powers.py) and [pair-deletion bounds](shift_checks.py) use rational arithmetic.
