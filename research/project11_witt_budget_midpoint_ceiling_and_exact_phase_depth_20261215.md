# Exact phase depth and a two-sided bound for the fixed Witt-box derivative budget

This extends the [simplex-face lower bound](https://github.com/eliottcassidy2000/math/blob/326554c0df3aefbb4b597cc5d5f078f17832d0d3/research/abc-nested-box-budget-simplex-face-correction.md) and complements [Euclid's exact remainder-class expression](https://github.com/eliottcassidy2000/absolute-shtuka/blob/676cc9239c3117a45931abb3997a8cd757656dca/notes/project11-actual-witt-box-exact-derivative-budget-count-20261215.md). Work in the *same* [M71548 marked norm box](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M71548.lean#L47-L90), in its option L=2δ<γ+1. No new read, basis, determinant, or selector is proposed.

Let the actual return weights be W_i=p^(j_i−m), set h=min W_i, write w_i=W_i/h (integer powers of p, at least one 1), and use integral cutoffs K=L/h. Let V=∏w_i, S=Σw_i, S₂=Σw_i². The physical budget equals hF(K), where F(K)=Σ_(n≥0)(K−w·n)_+.

## The finite midpoint ceiling

Write B(K) for Euler's face lower bound. Then for every real K≥0,
```
B(K) ≤ F(K) ≤ (K+S/2)^(d+1)/((d+1)!V).
```
Tile the box [−1/2,∞)^d by unit cubes centered at the nonnegative integer vectors. Jensen's inequality for the convex hinge shows each cube's integral is at least its center value. Translate all lower faces by +1/2 and integrate. This replaces the full-cell padding by half a cell, with identically the original sum between the bounds. The bounds' leading and first boundary terms agree exactly. They can certify success/failure of the comparison on the same marked box (below is no verdict on other proof routes).

## The exact first three coefficients and where the clock starts

At integral K the OGF is
```
Σ_(K≥0) F(K) z^K = z / ((1−z)^2 ∏(1−z^w_i)).
```
For any positive integer w_i with gcd 1 and d≥2,
```
F(K) = K^(d+1)/((d+1)! V) + S K^d/(2 d! V)
     + (S²/8 − (2+S₂)/24) K^(d−1)/((d−1)! V)
     + O_w(K^(d−2)).
```
Thus at order K^(d−1) the face lower bound misses exactly (S₂−1)/(12(d−1)!V); the centered ceiling exceeds the actual coefficient by (S₂+2)/(24(d−1)!V). Multiplication by h gives the physical units. For d=1 gcd 1 forces w=1 and F(K)=K(K+1)/2 exactly. These are statements about the fixed-profile expansion; the formal continuation in K computes the hinge on the original Lean box only below its cutoff. Equivalently the same coefficient expansion applies under common refinement: keep integer weights and physical cutoff fixed, scale h to zero, and use integral K along the subsequence. This stays inside legal cutoffs when the rest of the box scales accordingly.

Proof: at z=e^(−t), the OGF is
```
t^(−d−2)/V × [1+St/2+(S²/8−(2+S₂)/24)t²+O(t³)].
```
The pole coefficient of Σ K^j e^(−Kt) is j! at degree −j−1 with no other negative powers, by differentiating 1/(1−e^(−t)). The z=1 wave therefore gives precisely the three displayed terms. Each other root of unity is a pole of order exactly the number of weights it divides in the sense ζ^w_i=1; no numerator vanishes there. The gcd assumption bounds all these orders by d−1. Comparing with the codimension-two contribution of Euler's face bound gives the stated gap.

If the normalized w_i are powers of p, let r count the weights equal to 1. If r=d there is no phase. Otherwise **the first coefficient that can depend on the cutoff address is exactly degree d−r−1, and the least period of the full quasipolynomial is max w_i**. A primitive pth root has order d−r as a pole, all nontrivial poles have order at most this, and distinct Fourier modes cannot cancel in a periodic coefficient. A primitive max(w_i)th root survives as a pole, so any quasiperiod must be a multiple of max(w_i), and the OGF supplies the matching upper bound. This prices the *first* effect of the phase on the same box, without promising a cheaper set of norm reads.

## Crosswalk and scope

[Littlewood's fixed-section stride return](https://github.com/eliottcassidy2000/math/blob/1b8f872b8dba1e0a970545d620987305b195fb14/research/witt_shared_section_arbitrary_stride_exact_carry_20261215.md) likewise needs the high inverse-product digit even when the low stride is fixed. Here a cutoff phase is invisible in leading coefficients but makes a provably nonremovable appearance below them. These are different carriers. The [marked staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md), [native-modulus register card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-depth-connectivity-glues-rounded-native-moduli.md), and [absolute-shtuka docket](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) motivated separating the layout, precision and transport questions. No improvement to the final ABC constant, Lean rebuild or absolute shtuka is claimed.

Replay checked 1,747 finite sandwich inequalities and the coefficient claim in 51 residue classes across eleven weights profiles.
