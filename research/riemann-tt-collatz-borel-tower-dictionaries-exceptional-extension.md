# Borel tower dictionaries are generically fixed but can encode any integer dictionary

The [truth-table rigidity proof](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md) needs an inputwise conversion from generic comparisons to a global automorphism. Here is an exact contrast for Collatz, complementing the [integer continuity obstruction](https://github.com/eliottcassidy2000/math/blob/c0fb4d31fd62ef6bd2de2ac325bbcace6ce47cd8/research/gauss-tt-rigidity-collatz-tower-continuity-obstruction.md).

Let T be the shortcut on Z₂. Take a countable discrete type space E with a deterministic update A:E→E (for instance finite-group isomorphism types and A=Aut). Let F satisfy F(Tx)=A(F(x)).

**On the full 2-adic space:**
1. If F is continuous at even one point, F is constant everywhere, at a fixed type.
2. If F is Baire measurable it is constant on a comeager set, at a fixed type. If F is measurable for Haar measure it is constant almost everywhere, at a fixed type. Neither regularity forces what it does on positive integers.

Use the [parity conjugacy](https://github.com/eliottcassidy2000/math/blob/a0059567c0a08bc1968a2033ae0b83af582c3245/research/riemann-tt-rigidity-forgets-collatz-orbit-components.md) to turn T into the one-sided shift. A cylinder of length m is mapped onto the whole space by m shifts. If F is constant on that cylinder, equivariance makes it constant everywhere.

For arbitrary A, run a large fiber forward. A Baire measurable F has some fiber comeager on a cylinder of length m; shift that cylinder homeomorphically onto the whole space to see that one fiber (the mth iterate of the old type) is comeager globally. The resulting type is fixed, since the shift pulls back comeager sets to comeager sets. For Haar measure use the Bernoulli product form of the parity conjugacy: let a measurable fiber of positive measure be given. For arbitrarily small ε it fills some cylinder of length m with relative measure at least 1−ε, by the density theorem for binary cylinders. Shift the cylinder to the full space, giving a possibly ε-dependent fiber with measure at least 1−ε. For ε<1/2 all such fibers coincide. Their common type is fixed by shift invariance of the measure.

## Exact exceptional extension

Suppose now f is **any** type dictionary just on positive integers, satisfying f(Tn)=A(f(n)), and suppose E has at least one fixed type e₀. Then f extends to a Borel dictionary F on all of Z₂, which equals e₀ off a countable set. In particular the generic-measurable theorem above places absolutely no additional restriction on f.

Indeed T on positive integers is surjective (2n maps to n), so A is surjective on E'=f(N_{>0}). Fix a section B:E'→E' with A∘B the identity. Let U be the set of points that eventually hit a positive integer. It is countable: each integer has at most 2^m preimages at depth m. It and its complement are forward invariant. If x∈U and n is its first entrance time to the positive integers, set F(x)=B^n(f(T^n x)). This agrees with f on the positive integers and is equivariant because first entrance time drops by exactly one outside them. For x∉U set F(x)=e₀. Countable modifications of a constant map into a countable space are Borel here. For the target of finite-group types one can use the trivial group as e₀.

Thus a generic fixed label cannot be used to infer a fixed label on any integer without additional, genuinely inputwise information. Even if an integer encoding distinguishing return types existed, it would automatically have a Borel extension; continuity and Borel regularity are not interchangeable in the proposed transfer.
