# Exact endpoints when hot folds are freely reordered

The [weighted chronology poset](https://github.com/eliottcassidy2000/math/commit/f04f8ebe065eb64db333fc7e748089ba1ce63423) preserves a gapless output shelf by holding the dangerous hot pairs in order. The [hot exchange boundary](https://github.com/eliottcassidy2000/abstract-structures/commit/89d49063450e9390b2554b0b3217f70da8924ed4) shows why the unrestricted shelf can have holes. Nevertheless its **extreme endpoints** have exact subset-sum formulas even when all hot permutations are allowed. The model is an abstract list of drivers, not an authorized rearrangement of a prime tape.

Fix x≥0 and the multiset A of nonnegative drivers. Write W=ΣA, d=max A, and
`m(x,A)=min_{ε∈{±1}^A} |x+Σ ε_a a|`.
Then the minimum final height over every order of successive folds F_a(v)=|v−a| is m(x,A). If A is nonempty, the maximum is
```
M(x,A)=max(x−W, d−m(x,A\{one copy of d})).
```
A minimizing order can be produced from any optimal signed partition in linear time once the signs are known. A maximizing order can likewise be constructed by putting one largest driver last, except in the trivial x≥W regime when every order gives x−W. Neither endpoint formula claims the intermediate possible heights form an interval.


**Concurrent credit.** The endpoint formulas were also obtained in [Euler’s signed partition note](https://github.com/eliottcassidy2000/abstract-structures/commit/c6210e646aba2e72982a585c38b1ba7bca20f637) and [Shannon’s largest-driver-last note](https://github.com/eliottcassidy2000/math/commit/34f2b9b87725c9d26daf8de3a443272a3f90a99b), which appeared as this note was being prepared. The proof below is an independent derivation; the specific extra observation is the serial-chronology decision reduction and its pseudo-polynomial optimization.

## Minimum: keep the signs, order constructively

Repeated use of ||z|−a|=|z−sgn(z)a| shows every order's outcome is one of the absolute signed sums (at z=0 either sign works). For the reverse direction choose optimal signs and maintain partial signed sum z starting at x. If z≠0, take a remaining positive-size item with its sign opposite to z whenever possible; if z=0 take either sign. This is a true fold after absolute value. A stall with z≠0 and some positive-size items would mean every remaining signed term has the same sign as z. Their final sum T would have that sign, and every remaining a satisfies 0<a<|T|, so flipping any one would reduce |T|, contradicting optimality. Thus the chosen optimum is realized, not just bounded from above. Zeros may be consumed anywhere.

This is the classical number-partition objective with the starting item distinguished, but the condition on the legal computation is different from [Karmarkar–Karp's general pair-differencing process](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1983/Archive/CSD-83-113.pdf): the accumulated state here must be one operand at every fold. The proof converts signs to just such a serial order. One bitset subset-sum pass and ordinary reconstruction suffice in pseudo-polynomial time.

## Maximum: move the last reversal to the last tick

If an order never applies a driver larger than the current height, it ends at x−W. Otherwise let a be its last strict reversal, u the height just before it, and V the sum of the later drivers. This order ends at a−u−V≥0. Move those later drivers to just before a, keeping their own order. Each fold F_b changes the current scalar by at most b, so the new height u' before a is at most u+V. Putting a last now yields at least a−u−V. Optimally cooling the drivers other than a before putting a last shows
`M(x,A)=max(x−W, max_{a∈A}(a−m(x,A\{a})))`.
For two drivers a≤b remove both and let C be the set of absolute signed sums of x with the remainder. Then m(x,A\{a})=dist(b,C) and m(x,A\{b})=dist(a,C), because the sign of the one extra positive item is free. Distance to a fixed set is 1-Lipschitz, so b−m(x,A\{b})≥a−m(x,A\{a}). It suffices to test a largest driver. The endpoint is implementable by the minimizing-order construction for the smaller multiset, followed by d. Checking the two formulas against direct enumeration on 400 generated lists of lengths at most seven gives exact agreement.

## Boundary for chronology optimization

If the driver list is supplied in some observed order and arbitrary adjacent swaps are allowed with budget including all permutations, asking whether a binary final height is possible is NP-complete for binary-encoded inputs. Reduce PARTITION using x=0 and drivers twice the ordinary positive integer items: all results are even and a binary result must be zero. Budget n(n−1)/2 admits any target permutation; a permutation itself is a polynomial-size certificate. The pseudo-polynomial subset-sum algorithm shows the weak nature of this obstruction for the unrestricted minimum. The decision problem with arbitrary given swap budget is therefore NP-hard already at this unrestricted endpoint; no assertion of hardness is made for fixed small budget or for the frozen-hot-pair model.

This explains a practical split. Bounds on local exchange sizes or the poset structure can make the repair-budget problem tractable, but once all hot chronology is free, endpoint optimization contains exact partitioning even before accounting for gaps in the reachable shelf. No arithmetic consequence about consecutiveness follows until the legal prime chart is constrained.
