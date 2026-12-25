# Physical Collatz peak bands through 27/4: exact rotation-lift entropy with a first forbidden pair

Extends the [two-letter peak entropy theorem](https://github.com/eliottcassidy2000/math/commit/8d0a33a37d9f4db3b9eff3c8e2dc05dcfb9eaf3a) and its [sharp language witness](https://github.com/eliottcassidy2000/math/commit/cb8078a7d9df888b1239deed4cb5eaef32eb0a2a). The 111 and 00 thresholds do not destroy the rotation. They simply introduce more possible lifts of the same phase.

For any fixed K>3, set L=ln(3/2), α=ln(9/8), β=L−α=ln(4/3), W=ln(K/2). Write W=mL+Δ with integer m≥1 and 0≤Δ<L, and f=Δ/L. Every first-drop orbit whose entire pre-drop physical shortcut trajectory is bounded by Kx, and every nonrepeating pre-drop prefix in that band, has length at most x^(γ(K)+o(1)), where
```
γ(K)= L[(1−f)ln m+f ln(m+1)]/(ln3 ln2).
```
For 3<K≤27/4=6.75 an exact word-language entropy calculation below improves this bound whenever K>6.

## Macro clock for arbitrary peak K

Parse after each even step, taking blocks 1^h0 with h≥0, including h=0 for consecutive even steps. The starting and ending boundary heights lie in [x,Kx/2]; boundary fragments have bounded length O_K(1) since each odd step increases the height by at least 3/2. For homogeneous log heights s=ln(y/x) the macro increment is hL−ln2, and for the actual affine macro it is hL−ln2 plus a nonnegative error O_K(1/x), as the h odd corrections each have log factor at most 1/(3x). Hence for a J-block window
```
s_j = s_0+jα+L Σ_(i<j)(h_i−2)+e_j,  0≤e_j≤C_K J/x.
```
Here α=2L−ln2. Let r_j=(r_0+jα) mod L, write s_j=r_j+L q_j+e_j, and denote b_j=1 if r_j+α≥L, else 0. Exact bookkeeping gives
```
h_j=2−b_j+q_(j+1)−q_j.
```
In particular, no neighboring lift pair with this number negative can occur.

Away from a vanishing guard around 0 and Δ, allowable q's are exactly 0,...,m−1 or 0,...,m according as r_j>Δ or r_j<Δ. Enlarging guards by C_K J/x covers all possible actual fractional shifts. Partition the initial phase into O_K(J) cells using the rotated seam and guard boundaries. On each cell there is a fixed set of possible lift values per time, and fixed b_j. Uniform irrational-rotation equidistribution shows the number of exceptional guard visits is o(J), and the fraction of high-multiplicity visits tends uniformly to Δ/L. Thus the number of macro words is at most exp(J[(1−f)ln m+f ln(m+1)+o(1)]). This holds for J≈ln x, and also when W is an integer multiple of L by treating its coincident guard endpoints together.

The physical word length is J+Σh_j=(1+ln2/L)J+O_K(1)=(ln3/L)J+O_K(1). Choose J≈log₂ x/(ln3/L) with a constant extra allowance so its word determines the starting integer uniquely in [x,Kx/2]. Distinct entrances in a nonrepeating orbit therefore yield distinct windows. The entropy in J divided by (ln3/L) must be converted from natural logs to the physical binary word length: J≈(L/ln3)(ln x/ln2), so the finite-time exponent is
```
[(1−f)ln m+f ln(m+1)] · L/(ln3 ln2).
```
Equivalently, with base-two log of lift multiplicity it is ((1−f)log₂ m+f log₂(m+1)) L/ln3.

## Exact homogeneous language through 27/4

For m=1 (3<K<9/2), the lift values are 0,1. Every consecutive choice is allowed because 2−b_j≥1. This includes h=3 and h=0 when physically legal: the last odd step's peak is twice its ending macro height, already inside the physical band.

For m=2 (9/2≤K<27/4), lifts are 0,1,2, and the maximum 2 is possible only if r_j<Δ. The only forbidden transition is (q_j,q_(j+1))=(2,0) when b_j=1, i.e. r_j≥β. If Δ≤β, no generic transition restriction occurs. This is precisely K≤6, since 2L+β=ln3.

If Δ>β (6<K<27/4), the forbidden pair occurs on every rotation visit r_j∈(β,Δ). Both the departing and arriving phases then have all three lifts: r_(j+1)=r_j−β<α<β<Δ. Such wrap transitions are disjoint (a wrap is followed by a nonwrap). There are eight allowed pairs instead of nine on each, and all other transitions are unrestricted. At K=27/4, m=3, Δ=0, lifts 0,1,2 generically at every phase, and exactly the same forbidden pair occurs at every wrap. This proves exact homogeneous entropy per macro
```
S(K) = (1−f)ln m+f ln(m+1)                      if 3<K≤6,
S(K) = (1−f)ln m+f ln(m+1)+(Δ−β)/L·ln(8/9)     if 6<K<27/4,
S(27/4)=ln3+(α/L)ln(8/9).
```
For the actual upper count we may ignore all constraints on the o(J) visits to enlarged guards and their neighbors; every remaining disjoint wrap restriction still costs the exact factor 8/9. Thus the same S(K) bounds actual words up to exp(o(J)).

Conversely start at normalized height s_0=0, choose the allowed lift independently (or by allowed pair on disjoint wraps) at each phase, with q_0=0 and q_J=q_(J−1)=0. Force zero at any noninitial equality with the upper wall (at most one by irrationality); these changes cost only a bounded factor. All remaining intermediate heights in (0,W) are strict, and macro lengths h_j≥0 are determined by the lift sequence. After the J full blocks append one even step: since final q_J=0, the height is below 3x/2<2x and this last step drops below x. The prescribed finite parity word is realized on an unbounded positive residue progression; choosing x sufficiently large makes each strict homogeneous inequality survive its affine correction. Every noninitial boundary lies above x, and all intermediate odd-step peaks are below Kx by the strict ending boundary condition. Distinct lift sequences yield distinct words. This realizes exp((S(K)+o(1))J) legal first-drop words, but not a matching lower time bound in terms of the seed x.

## Final unambiguous exponents

For any fixed K>3, the upper first-drop/nonrepetition exponent is
```
γ(K)= L[(1−f)ln m+f ln(m+1)]/(ln3 ln2).
```
For 3<K≤27/4 replace the bracket numerator by S(K) above: this is the exact language entropy per physical bit and the resulting upper time exponent. For m=1 it reduces to ln(K/3)/ln3, as in the previous peak theorem. For K=9/2 it equals L/ln3, and for K=27/4 it equals L/ln3·[log₂3+(α/L)log₂(8/9)].

Beyond 27/4, multiple lift-forbidden transitions can meet, leading to a genuine finite transfer matrix. The simple entropy upper bound still holds and can be reduced by disjoint wrap constraints. The geometric transition at K=6 is a new label-dependent obstruction, distinct from the physical 111 and 00 onsets. Compare the [marked phase rotations](https://github.com/eliottcassidy2000/math/commit/3171a2f1e1b6621576e07b032f5067fa39ea2f50) and [half-open marked cells](https://github.com/eliottcassidy2000/math/commit/38f0e80de5a773dac800bf90a7231f8cba23ec34). None of these results gives an unconditional bound on the global peak or proves Collatz.
