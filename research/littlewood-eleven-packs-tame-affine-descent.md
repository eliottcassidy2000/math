# The two Galois-fixed eleven-packs have ramified affine descent

The [complete eleven-pack census](https://github.com/eliottcassidy2000/math/blob/d6a7e3114703119647c0e51e65ccaaa50122a033/research/erdos-lenstra-real-eleventh-cyclotomic-eleven-pack-complete-census.md) reports two affine classes fixed by Galois. This does not mean there is any Galois-stable unit pack, even after integral unit normalization. The difference is measured exactly by the tame character at 11.

Put t=ζ₁₁+ζ₁₁⁻¹ and σ(t)=t²−2. At the unique prime over 11, π=2−t is a uniformizer (its norm is 11), with σ(π)/π=2+t ≡ 4 mod π. Normalize valuation v(π)=1. The automorphism σ fixes all residues. Every full unit pack P has distinct residues. If P itself were Galois-stable, that would fix each point, putting P in Q; a rational integral set with unit differences has at most two points. Nor can a different affine representative that still has unit differences be stable.

An odd pack of size at least three admits no nontrivial real affine symmetry: the only candidate is reflection through its middle point, which would give three points c,a,2c−a with the unit difference a−c and the nonunit difference 2(a−c). Thus for a Galois-fixed affine class the unique affine comparison takes σ(P) back to P. The resulting semilinear permutation acts as an affine map on F₁₁, because all normalization denominators are unit differences. It has order five: if it were trivial, normalizing any two of its fixed points would make every mark rational, again impossible. Hence it has one fixed point and two five-cycles. Translate by the fixed point so that P contains 0 and the unique comparison is multiplication by μ, with μσ(P)=P.

Since the fifth iterate is identity, N(μ)=1. Multiplicative Hilbert 90 gives s≠0 with σ(s)/s=μ, so sP is a genuinely Galois-stable set. Two such s differ by a rational, and σ acts trivially on the residue of every local unit. Consequently μ ≡ 4^{v(s)} mod π. This determines one nonzero congruence class v(s) mod 5; multiplying by a rational power of 11 lets us reach its least positive representative. Moreover μ is a global unit, so the divisor of s is Galois invariant. Away from 11 all primes are unramified, and their equal exponents above each rational prime can be canceled exactly by rational scaling. Thus we can make every pair difference a unit away from 11. All pair differences in the resulting stable integral set have precisely v(s) as their valuation at the prime over 11. Subtracting a fixed rational translation does not alter those valuations. This is a cost for descent of the *whole unlabelled pack*, not a lost unit in the original pack or a claim about the existence of a global Frobenius automorphism at 11.

## Exact valuations 4 and 1

I replayed the census and computed the unique affine comparison for the two fixed classes. After centering at the fixed point and normalizing the mark of residue 1 to equal 1, the multipliers reduce to 3 and 4, respectively. As 4⁴=3 and 4¹=4 in F₁₁, the minimum integral valuations are **4 and 1**. Their residue cycles after centering are the two nonzero orbits of multiplication by 3 or 4, plus the fixed zero. These are distinct affine classes because the residue multiplier is invariant under affine renormalization (the residue of the renormalizing scalar is fixed by σ).

Explicit centered packs in the basis (1,t,t²,t³,t⁴), sorted by residue. One checks the 55 difference norms for each and checks the set equality μσ(P)=P using the same multiplication and norm routines as the linked census. Completeness of the two classes uses that census, but the two certificates and their valuations do not.

Multiplier 1 -2 -1 2 1 (residue 3):
```
0 0 0 0 0
1 0 0 0 0
2 -2 -1 1 0
1 -2 -1 2 1
2 -3 0 1 0
10 -5 -12 2 3
-7 3 9 -1 -2
1 1 -3 0 1
2 0 -2 -1 0
1 0 -2 0 1
2 -2 -3 1 1
```

Multiplier 3 6 -14 -1 4 (residue 4):
```
0 0 0 0 0
1 0 0 0 0
2 4 -4 -1 1
1 3 -3 -1 1
3 6 -14 -1 4
2 6 -1 -2 0
2 4 -7 -1 2
1 1 -3 0 1
2 5 -7 -1 2
1 2 -3 0 1
1 3 0 -1 0
```
