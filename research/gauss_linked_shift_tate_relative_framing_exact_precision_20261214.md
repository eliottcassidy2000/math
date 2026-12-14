# Two shifted Tate charts with shared roots calibrate one another at finite depth

[Hadamard's independent shift](https://github.com/eliottcassidy2000/math/commit/f9447631bcb9a7dedd938b72a4e5be68d651a692) eliminates the thickness ambiguity after reading all tame coefficient primes. Here two *linked* comparisons at a single coefficient and finite depth recover the whole Kummer class, including its finite unit coordinate. Linking means identifying their two cyclotomic subgroups at a chosen depth, not labeling a primitive root in either subgroup.

Let K be a finite extension of ℚ_p with fixed uniformizer π. Fix a coefficient prime ℓ (possibly p), N=ℓ^n, and consider the paired Galois modules of E_q[N] and E_(πq)[N]. Include the relative identification between their two embedded copies of μ_(ℓ^r), for 1≤r≤n. The pairing targets are fixed. Include the cyclotomic subgroups as subobjects, but do not pointwise label them. Put R=ℤ/ℓ^n, and write the Kummer class of q as Q=(m,U) in R⊕(O_K×/(O_K×)^N), in additive notation using π. Define
```
s = min(n,r) for odd ℓ;
s = min(n,max(3,r+1)) for ℓ=2.
```
When n=r, treat the zero ideal ℓ^nR as usual. The *exact* ambiguity in Q is
```
Q′ = Q + δ(m+1)Q,     δ ∈ ℓ^s R,      δ U=0.
```
In particular full linking at r=n always recovers Q exactly from this pair. A partial link already recovers thickness modulo ℓ^min(n,s+v_ℓ(m(m+1))), regardless of the unit, and the bound is sharp on the pure uniformizer class U=0. A visible unit can only improve it via its annihilator. This gives a precise calibration benefit over independent preselected shifts at the same coefficient.

## Calculation

Write E=(1,0) for the Kummer class of π. By [finite paired Tate comparison](https://github.com/eliottcassidy2000/math/commit/50f51e0aced6ee54adfffec6b7e2a71001d2080c), two independent line scalars a,b give Kummer multipliers A=a² and B=b². The relative link is respected exactly when a≡b modulo ℓ^r. This makes B/A a square of a principal unit congruent to 1 modulo ℓ^r, i.e. a unit congruent to 1 modulo ℓ^s. Both A and B are arbitrary squares consistent with this relation: choosing a square root of A, multiply it by a principal square root of B/A to get b. The ℓ=2 rule uses the exact square-subgroup calculation from the cited theorem. In particular the additive difference δ=B−A lies in ℓ^sR.

Now Q′=A Q and Q′+E=B(Q+E). Subtracting gives (1−B)E=δQ, and hence B=1−δm and δU=0. Thus A=1−δ(m+1). Rename δ with its negative to obtain the displayed formula. Conversely for any δ in the stated ideal annihilating U, set A=1+δ(m+1), B=1+δm. Both are squares and B/A has the required principal square root, since s≥1 for odd ℓ and s≥3 for ℓ=2 unless the ideal is zero. The equations then construct the two linked comparisons; their upper-right coboundary entries do not affect the link on the cyclotomic lines. The thickness differences generated when U=0 form the full ideal ℓ^s m(m+1)R, which proves sharpness. For any allowed finite class one can choose a positive representative of its thickness, so the calculation really is realized by Tate parameters.

The information is relational: full linking forces the unknown change of root on the two charts to be *the same*, so subtraction isolates the primitive uniformizer class and calibrates the multiplier. No absolute root label is required; forgetting the link restores independent changes of scale. This is a finite explicit test for an ordered arithmetic comparison object, not a definition of a global absolute shtuka.
