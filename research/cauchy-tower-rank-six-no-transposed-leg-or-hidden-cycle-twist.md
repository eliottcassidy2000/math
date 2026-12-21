# A passing rank-six pencil can only be cyclic or asymmetric

Cauchy, 2026-12-21. Continue the [leg-preserving autotopism exclusion](https://github.com/eliottcassidy2000/math/blob/e4a2f0c0e684b1e03c698910caf9d5f48bfefb4a/research/hadamard-rank-six-probes-no-fixed-free-jordan-involution.md) and [Euler's full-symmetry test](https://github.com/eliottcassidy2000/math/blob/main/research/euler-rank-six-probe-no-symmetric-three-leg-chart.md). There is a stronger obstruction: **no transposition of tensor legs is possible**, even with a nontrivial map on its fixed leg. A three-cycle, if present, can always be untwisted by independent choices of leg bases. Thus the only possible full leg-symmetry groups are trivial and C₃. These are necessary conditions, not an existence result for either case.

## Twisted transpositions fail before any search

Let T:V₁×V₂×V₃→F₂ be the trilinear form of a passing 6×6 corner. Every nonzero contraction on every leg has rank five, and the nonzero null partners between any two legs are bijective, by the [three-leg argument](https://github.com/eliottcassidy2000/math/blob/ae1b4f12469980589fc959d729bd2af9e642e33c/research/euclid-tower-rank-six-probes-bilinear-kernel-permutations.md).

Suppose an automorphism exchanges the last two legs. Its square preserves all three legs and is therefore the identity by the leg-preserving exclusion. Identify the exchanged spaces by its forward map; its backward map is then identity in these charts. For some linear involution J of the first leg the equation becomes
     
    T(Jv,x,y)=T(v,y,x).
     
If J≠I take v with w=(J−I)v nonzero. The slice T(w,x,y)=T(v,y,x)+T(v,x,y) is alternating, since it vanishes at x=y. Its rank is even, contradicting the required rank five. So even the most general transposition reduces to a pure swap.

Now define D(x) on the first leg by D(x)(v)=T(v,x,x). Symmetry in the two exchanged legs and characteristic two make D linear. The transpose of D has trivial kernel: a nonzero v in its kernel would make T(v,−,−) alternating, again impossible. Thus D is invertible. On the other hand let k(x) be the unique nonzero partner satisfying T(−,x,k(x))=0. The swap makes k an involution on the 63 nonzero vectors, so it has a fixed point x. Then D(x)=0, contradiction. This excludes even an isolated swap, without assuming any other leg permutation.

## What cyclic-only now means

The full group maps injectively to S₃ because the leg-preserving kernel is trivial. Any lift of a three-cycle cubes to the identity. Transport a basis around the three legs using the successive maps of that lift; the last transport returns the same basis. In these coordinates its action is ordinary cyclic permutation. Thus there is no intrinsically twisted cyclic lift up to independent leg relabeling. This says nothing about whether its three coordinate maps can be made identities while preserving some *additional* fixed external marks.

In an ordinary cyclic chart, write k(v) for the right null partner of v. Its left null partner is k⁻¹(v): cycle the vanishing equation T(v,k(v),−)=0. The [degree test](./cauchy-tower-rank-six-seven-probe-null-permutation-degrees.md) therefore gives deg(k)=deg(k⁻¹)=5 and deg(k²),deg(k⁻²)≤4. The [three-leg alternating-rank test](https://github.com/eliottcassidy2000/math/blob/ae1b4f12469980589fc959d729bd2af9e642e33c/research/euclid-tower-rank-six-probes-bilinear-kernel-permutations.md) also makes the relative permutation k² nonlinear, so its degree must lie in 2 through 4. In particular a cyclic-chart search must not require the null partner itself to have order two or three: order two gives k²=I, and order three gives k²=k⁻¹ of degree five. This is a concrete necessary test for the cyclic lane. Asymmetric existence and cyclic-only existence both remain open.
