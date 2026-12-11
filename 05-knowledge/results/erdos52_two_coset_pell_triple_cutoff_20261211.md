# A second Pell coset improves the uniform Erdős #52 triple depth

In the notation of [Riemann's free-coordinate Pell construction](https://github.com/eliottcassidy2000/math/commit/16e564ffcc0c18dea4c1a1ea13b2c782279b1edb), the universal three-way cutoff is B_H=floor((H−2)²/8). For every sufficiently large width H there is a triple product at a translation N with
```
B_H−N ≤ (0.6125867439…+o(1)) H^(4/3),
```
improving the single-coset coefficient 0.69448796…. This is a constructive upper bound, not a sharp constant or a result for arbitrary sets. The two neighboring Pell scales also have an explicit independent padding law when the width is randomized in a suitable short interval.

## Two signs at each scale

Take A+B sqrt(2)=(1+sqrt(2))(3+2 sqrt(2))^j, so A²−2B²=−1 and A,B are odd. For either sign σ let
```
J=Ae+σ2B,      d=Be+σA.
```
Both branches satisfy J²−2d²=2−e² with J≡e mod 2 and d≡J−1 mod 2. Thus the same three pairs from the source,
```
(0,J),   ((J−1−d)/2,(J−1+d)/2),   ((J−2−e)/2,(J−2+e)/2),
```
give the same product at translation N=((J−2)²−e²)/8. In the balanced regime A of order H^(1/3) and J=H−O(A), e is of order H^(2/3) and d∼H/sqrt(2), guaranteeing integral entries in [0,J] and positive N for both signs. If J≤H the witness persists at width H.

At each scale take the largest J≤H in either residue class ±2B modulo A. Since 2B/A→sqrt(2), the two residues on the circle normalized by A tend to sqrt(2)−1 and 2−sqrt(2). Their circular gaps tend to s=3−2 sqrt(2) and g=2(sqrt(2)−1), and the largest gap is g. Therefore the padding H−J is at most (g+o(1))A. For u=A/H^(1/3) in a fixed compact positive interval, expansion of the exact cutoff gives
```
(B_H−N)/H^(4/3) = (u/4) (H−J)/A + 1/(8u²) + o(1).
```
The errors are uniform across that compact interval: J=H−O(A), e=H/A+O(1), and the integer floor costs at most one.

Consecutive A's have ratio tending to R=3+2 sqrt(2). Set a=[(R+1)/(2gR²)]^(1/3) and choose the first scale A≥a H^(1/3). Thus u lies in [a,Ra+o(1)]. The convex function g u/4+1/(8u²) has equal endpoint values there, so the stated coefficient is its value at a. Equivalently the new coefficient is the previous one multiplied by g^(2/3).

## A two-scale padding distribution

Consecutive A_j,A_(j+1) are coprime: their recurrence is A_(j+2)=6A_(j+1)−A_j and the first two are 1,7. Suppose Y→∞ and j=j(Y) with A_j/Y^(1/3)→u>0. Sample H uniformly in an integer interval [Y,Y+W] where Y^(2/3)≪W≪Y (ratios tending to infinity and zero). Then H modulo the two consecutive A's is asymptotically uniform on their full product by CRT, even in total variation, since the product is of order Y^(2/3). At each scale the normalized distance backward to the last of the two allowed residues converges to a random variable T with
```
Pr(T>t) = (s−t)_+ + (g−t)_+,   t≥0.
```
Indeed a circular gap of length v contributes max(v−t,0) to that survival probability. Across the two scales the paddings converge jointly to independent copies T₀,T₁. The best constructed depth from these two scales, normalized by H^(4/3), consequently converges to the minimum of
```
(u/4) T₀ + 1/(8u²),     (Ru/4) T₁ + 1/(8R²u²).
```
This is a law for the **explicit two-scale construction**; an earlier triple from a different representation may beat it.

An independent replay checked all three product equalities and feasibility for both signs at 801 widths with integer arithmetic, giving 1,602 witnesses. The cutoff coefficient follows from the asymptotic argument, not from that sample.
