# Function-field frames: deterministic below-half-power spectral thinning

**Proved in the function-field model.** Fix a polynomial modulus M over F_Q. A single fixed bank of ordinary prime-polynomial line items, with no duplicated items or weighted slot charges, can recover the normalized inverse-root multiplicities of every Dirichlet character modulo M, including coincident phases. At degree d it deletes only
```
O_(Q,M)(Q^(d/2)/sqrt(d log(d+1)))
```
prime polynomials. Rounding is deterministic; a finite-dimensional balancing rule suppresses its influence in the Fourier read. This uses the proved function-field bound, not integer GRH.

The geometric bridge is [Euler’s exact function-field budget inverse](https://app.slack.com/archives/C0CR5PHT4LR/p1797061018474889). The spectral signal uses the [function-field explicit formula](https://www.math.tau.ac.il/~rudnick/papers/KeatingRudnickIMRNfinal.pdf). Contrast the [paired-bank integer half-power read](https://github.com/eliottcassidy2000/math/commit/5807360f86f222318fe7e3292f5a5f187a36e603), which has a continuous logarithmic resonance. Here the obstacle at half power is integer rounding, and it can be balanced across degrees.

## From one budget to the deleted counts

Write G=(F_Q[T]/M)^×, g=|G|, δ=1/g. At degree d each ordinary retained prime has cost Q^d+1 and credit d. Compare to the fractional full-prime bank with the known irreducible counts excluding factors of M (these counts follow from the usual Möbius formula and the supplied modulus). At D take the actual budget through all lower degrees and half the retained degree-D items, rounding down. Both fractional and actual cutoffs are in layer D for sufficiently large D. Indeed the total omitted slot cost up through D is O(Q^(3D/2)), negligible compared with the full capacity Θ(Q^(2D)/D) of layer D. Earlier finite departures from increasing cost-per-degree can be ordered first and do not change the eventual argument. The actual budget knot is an integer greedy optimum.

Let s_d=(Q^d+1)/d, let k_d be the number deleted at degree d, and let B_D be s_D times the comparator height minus the actual height. The half-layer cancels, leaving exactly
```
B_D = Σ_(d<D) (s_D−s_d) d k_d.
```
Hence consecutive divided differences in s_D, subtracted once more as in Euler’s inverse, recover d k_d at every sufficiently large degree. Only this one scalar budget sequence and the known full baseline are required.

## Bias, spectrum and the rounding problem

For a∈G let θ_a(d)=d times the number of monic irreducibles in that class at degree d, and R(a)=#{b∈G:b²=a}. The fixed-modulus explicit formula and removal of polynomial prime powers give
```
θ_a(d) = δ Q^d
       − δ Q^(d/2) Σ_χ conjugate(χ(a)) Σ_z m_χ(z) z^d
       − δ 1_(2|d) R(a) Q^(d/2) + O_(Q,M)(d Q^(d/3)).
```
Here z is a normalized nontrivial inverse root and |z|=1. The degree-square correction is the dominant higher power; powers at least three give the stated remainder. Trivial weight-zero inverse roots from the even characters and omitted primes go into this remainder.

Choose positive algebraic w_a, independent over the character-value field, as in the [ordinary marked decoder](https://github.com/eliottcassidy2000/math/commit/228d3807f7903e8d8d7a336c315483751d9508c4). Put b_d=√(d max(1, floor(log₂(d+1)))) and prescribe the *real target count* of deletions in class a to be
```
v_(a,d) = w_a θ_a(d)/(b_d Q^(d/2)).
```
Equivalently this is the class count times w_a d/(b_d Q^(d/2)). This is between zero and that class count at all large d. Use either its floor or its ceiling, deciding the choice below; take an arbitrary fixed order of primes within each class to realize that number of deletions. Thus the total deleted count is O(Q^(d/2)/b_d), as stated. Denote the summed rounding error at degree d by ξ_d.

Multiplying k_d by b_d, subtracting the deterministic main term δ Q^(d/2)Σw_a and adding the even square bias δ 1_(2|d)Σw_aR(a) gives
```
Z_d = −Σ_z z^d Σ_χ c_χ m_χ(z) + b_d ξ_d + O_(Q,M)(d Q^(−d/6)),
c_χ = δ Σ_a w_a conjugate(χ(a)).
```
The pointwise noise b_d ξ_d is too large to discard. Its harmonics, not its magnitude at one degree, must be controlled.

## Deterministic rounding against all possible phases

There is a finite set P of candidate normalized phases depending only on Q and M, without knowing the zeros. The unnormalized inverse roots are algebraic integers of degree at most deg(M) times the degree of the character-value field. Every conjugate is an inverse root for a conjugate character and has modulus √Q by the function-field theorem. Thus their monic minimal polynomials have bounded integer coefficients (use the elementary symmetric sums), giving a finite enumeration. Normalize all candidates of modulus √Q. This does not presume their multiplicities or even which candidates occur.

Let W_N=Σ_(d≤N)b_d^(−2), which diverges like a constant times log log N. Keep a discrepancy vector S_N in C^P with increment
```
S_d−S_(d−1) = (ξ_d/b_d)·(overline(z)^d)_(z∈P).
```
At degree d, hypothetically round each class to floor or ceiling with probabilities making its mean exactly v_(a,d). Then the increment has mean zero and expected squared norm at most |P|g²/b_d². Among the finitely many rounding choices take one minimizing the squared norm after the increment, with fixed deterministic tie-breaking. It follows by induction that ||S_N||²≤|P|g²W_N+O(1). This is a deterministic construction; the hypothetical random choices only certify that a suitable finite choice exists. With algebraic b_d and weights all comparisons can be exact.

For each z∈P take the Fourier mean Σ_(d≤N)b_d^(−2) Z_d overline(z)^d / W_N. The noise tends to zero at rate O(W_N^−1/2) by the discrepancy bound. The exponentially small error also vanishes after division by W_N. For every other phase, summation by parts gives a bounded oscillatory numerator, because b_d^(−2) is nonincreasing and the geometric partial sums at a nontrivial phase are bounded. Thus the limit is −Σc_χ m_χ(z). Independence of the w_a over the character field and character orthogonality recover each signed coefficient row, and hence the individual multiplicities. The same proof works for any nondecreasing algebraic b_d≥1 with Σ b_d^(−2)=∞ and the stated deletion schedule; the displayed choice is one explicit borderline-log example.

This is a finite-field spectral model connecting exact slot–height inversion with arithmetic rounding. It does not construct an absolute shtuka, assert a lower bound on deletion costs, or transfer its deterministic phase candidate set to the integer spectrum.
