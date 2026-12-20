# Rule 172: a chamber law for exact finite-seed stopping times

The [strict three-clock census](https://github.com/eliottcassidy2000/math/commit/7f40ca7f) finds line-only branching for the single reflection/complement orbit 172, 228, 202, 216. This is compatible with a sharp opposite statement for finite perturbations: on **either** homogeneous background every fixed column in all four rules eventually becomes constant. For rule 172 on the zero background, the entire row reaches a fixed point in an exactly computable time.

## Finite zero-background rows

A chamber is a nonempty block between maximal zero runs of length at least two. Its word starts and ends in 1 and has no 00 internally. Outer infinite zeros count as separators. If a chamber has length N, its surviving live site is its first site. Its exact stabilization time is
```
N−1 + 1[the penultimate bit exists and is zero].
```
The full time is the maximum over chambers (zero on the empty row). Consequently the maximum across width N is N for N≥3, attained by 1^(N−2)01. Changing the penultimate bit to 1 preserves chamber width and reduces its time by one. The single impulse is already fixed.

Proof. The local rule takes the center bit when the left bit is 0 and the right bit otherwise. Use [Fukś, Proposition 4.1](https://arxiv.org/html/2002.09362#S4): at site j and time n≥1 the value is the indicator of an initial 001 ending at j, plus a moving term. The latter is zero if an initial 00 starts anywhere from j−2 to j+n−3; otherwise it equals x_(j+n−1) if x_(j+n−2)=0 and x_(j+n) if x_(j+n−2)=1. This gives the permanent survivor and the eventual zeros. For an interior chamber site j not its first, let r be the first zero of the separator to its right and d=r−j. At n≥d+1 the moving term vanishes, including the two terminal triples adjacent to 00. For d≥2 it equals 1 at n=d iff x_(r−2)=0. Otherwise it equals 1 at n=d−1, because x_(r−2)=x_(r−1)=1. The second site of a chamber N≥3 has d=N−1 and realizes the claimed time, and all sites to its right are bounded by that time. For N=2 the second 1 dies on the first tick; N=1 is fixed.

## Exact counts by width and deadline

Put F_1=F_2=1 for Fibonacci numbers and let C_T(z) count allowable single chambers by length, for stopping deadline T. Then C_0=z and for T≥1
```
C_T(z) = sum_{n=1}^T F_n z^n + F_T z^(T+1).
```
At each n≤T all no-00 chambers are permitted; at width T+1 they must end in 11, leaving a chamber of width T after deleting the final 1. No longer chamber can finish by T. Thus the number of length-n words padded with zero exterior that are fixed by time T is [z^n] of
```
1/(1−z) + C_T(z) / ((1−z)^2 (1−z² C_T(z)/(1−z))).
```
The first term is the all-zero word. In the second term arbitrary zero margins and separator runs of length at least two are distinct factors. Exhaustive forward simulation agreed on all 262,143 indexed words through width 17 (counting all widths), and on all 324 width/deadline pairs with width and deadline at most 17.

## Why the line clocks are not selected

For 172 on the one background the initial zero-defects are finite. For any fixed column j, if there is an initial 00 starting at or to the right of j−2, the moving term in Fukś's formula eventually vanishes. Otherwise the moving triple eventually lies beyond the last defect and supplies 1, while the 001 term is zero. Thus every fixed column eventually becomes constant even if the entire row does not stabilize all at once. Spatial reflection takes 172 to 228; bit complementation takes it to 202; both take it to 216. These identities transfer pointwise freezing on both backgrounds to all four rules, and the exact finite-row formula transfers on the corresponding complemented or reflected background. They concern forward initial conditions; they give no assertion about the Rule 30 prizes. For Gilbreath the analogy is conditional: a blocker must be proved permanent before independent chambers can be counted. Two zeros alone are not such a blocker for the absolute-difference evolution.
