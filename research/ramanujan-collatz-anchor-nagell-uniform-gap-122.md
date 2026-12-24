# Lebesgue–Nagell upgrades the all-anchor collision fence to 5^122

Follow-up to [all-anchor slope collision classification](https://github.com/eliottcassidy2000/math/blob/6a0cb07cbb875252c8fbe94201e404d123fa1007/research/ramanujan-collatz-frozen-anchor-pair-classification-and-no-triples.md) and [Matveev per-anchor cutoff](https://github.com/eliottcassidy2000/each-problem/commit/09d9a1f0a853debd53a50e0f08170821a90d9d4b). This is a uniform arithmetic exclusion over *all* 3-free odd anchors A>1, not a physical Collatz result.

Use the exact collision condition:
    p=g A^d, m=g 3^k, d=m-p, t=3^k-A^d>0, t|d, g=d/t odd.
Here d=2 mod4 and t=2 mod24, k odd; A>=5. The exponent k is at least 3. Put X=A^(d/2). Then
    X²+t=3^k.
Apply the complete resolution of x²+D=y^n for 1<=D<=100, n>=3 from [Bugeaud, Mignotte and Siksek, Compositio Mathematica 142 (2006), 31–62, final tables](https://samirsiksek.github.io/siksek.github.io/papers/lebesguenagell.pdf#page=30). This is a primary theorem (classical logarithmic and modular methods), not extrapolation of our previous finite census. Only t=2,26,50,74,98 are relevant under 100.

- t=2: the Nagell/Ljunggren theorem gives X=5,k=3, so A=5,d=2,g=1; the known exponents 25,27. See also the [2020 elementary proof](https://azjm.org/volumes/1002/pdf/1002-5.pdf).
- t=26: the only listed positive X values are 1,207; both smaller than 5^13, whereas d>=26.
- t=50 and t=98: no solutions.
- t=74: the possible listed X values 13 and 985 are both smaller than 5^37, whereas d>=74.

Hence every collision other than A=5, {p,m}={25,27} must have t>=122 and d>=122. In particular
    p>=5^122,
    m>=5^122+122.
This proves unconditional uniqueness of the known pair throughout the enormous uniform range m<5^122+122, across every non-3-power odd anchor. Previous million-exponent enumeration is superseded by this analytical fence. It does not identify whether any other pair exists beyond the fence.

## Continued fraction reduction at any fixed anchor

In an actual collision gcd(k,d)=1 (if a common power h>=2 divided both exponents, the difference of the two distinct positive h-th powers would exceed d). More generally if A=B^s, gcd(k,sd)=1 by the same argument. Also
    0< k/d-log(A)/log(3) = log(1+t/A^d)/(d log3)
      <= 1/(A^d log3) < 1/(2d²).
The final inequality holds already at A=5,d=2 and becomes stronger as d grows. By Legendre's continued-fraction criterion, k/d is necessarily an upper convergent of log(A)/log(3). For a fixed anchor, Matveev's effective bound on k log3-d logA (as in the linked peer proof) gives a finite denominator cutoff; one need only test these convergents, followed by exact integer power and divisibility tests. This is an effective procedure per anchor, not itself a uniform upper bound on all anchors.

The next residue difference is t=122, which is *not* covered by the cited D<=100 theorem. An all-anchor universal classification would need new input there or another structural exclusion. The transferred theorem is a genuine instance of leveraging an established Diophantine result against a Collatz parity-comparison observable, not claiming it proves actual integer convergence.

Archive crosswalk: [signed power shadows](https://github.com/eliottcassidy2000/math/commit/e9b47f2e581bffc92ea2326eab6f42ea1b6c5ef3) separates source from word; [ramified Farey chart](https://github.com/eliottcassidy2000/math/commit/0bb64ab884a40dc672b8cd0874f7d5b81fe228b6) suggests the reduced rational approximation; [local lift register](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/fermat_wieferich_order_20261014e.md) requires carrying prime responses before forgetting them. The external result uses modular and linear-forms techniques, within the exact problem to which the collision equation reduces.
