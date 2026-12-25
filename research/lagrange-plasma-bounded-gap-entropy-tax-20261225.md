# Exact residue-average entropy tax for a finite Collatz gap cap

[Plasma's bounded-gap corollary](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/prescribed_histories.tex#L3550-L3607) shows a fixed gap cap causes exponential loss. The entropy penalty in its average upper bound has a sharper exact coefficient and a Poisson transition.

Let p=n/H stay in a fixed compact subset of (0,1), and require odd starts and n odd departures. A cap B on all gaps, including the last gap to the target, gives the word count
```
C_B=[z^H](z+⋯+z^B)^n,           C_∞=binom(H−1,n−1).
```
Fix an odd modulus M divisible by three and a source class prime to three. Each word fixes one target class modulo 3^n M by combining its dyadic source cylinder with the source class. That class is invertible and each sufficiently large representative has one source. Thus the limiting mean over positive odd unit targets of the unrestricted bounded-gap count is exactly 3 C_B/(2M 3^n). Its value bounds the minimum strict count from above, not below.

**Saddle and loss.** Write S_B(z)=Σ_(g=1)^B z^g. For B sufficiently large, let z_B>0 solve z_B S_B′/S_B=1/p. Set V_B equal to the variance of g under probabilities z_B^g/S_B(z_B). Then uniformly on the compact p range and for B≥B₀,
```
C_B=(1+o(1)) S_B(z_B)^n z_B^(−H) / sqrt(2π n V_B).
```
To check uniformity, the tilts lie in a compact subset of (0,1) for large B; the tilted laws have uniformly bounded third moments and uniformly positive probabilities at 1 and 2. Their centered characteristic functions are 1−V_B t²/2+O(|t|³) uniformly at the origin, and the two adjacent atoms give modulus uniformly below one away from zero. Fourier inversion at the mean gives the formula. At B=∞ the tilt is r=1−p. In natural logs,
```
H⁻¹ ln(S_B(z_B)^n z_B^(−H))
    = H₂(p) ln 2 − p r^B + O(B² r^(2B)).
```
Indeed at z=r the potential is H₂(p)ln2+p ln(1−r^B). Its derivative in ln z is O(B r^B), and its second derivative is pV_B bounded above and away from zero near r, so minimizing changes it by only O(B²r^(2B)). In particular the leading penalty per shortcut step is p(1−p)^B in nats, not (1−p)^B/B from a disjoint-block test. This identifies the logarithmic loss from the word bank and the averaged level, not the minimum physical level's exact rate.

**The critical growing cap.** When p stays in that compact set and n(1−p)^B→τ∈(0,∞), the ratio C_B/C_∞ tends to e^(−τ). For a uniform composition of H into n positive parts let X count the parts >B. Its exact factorial-binomial moments are
```
E binom(X,j)=binom(n,j) binom(H−jB−1,n−1)/binom(H−1,n−1),
```
by subtracting B on the j marked parts (zero if the sum is infeasible). Here B=O(log n). For every fixed j the binomial ratio equals r^(jB)(1+o(1)) by multiplying its jB factors, so the moment tends to τ^j/j!. The finite alternating inclusion-exclusion bounds, followed by increasing their order, give P(X=0)→e^(−τ). This is a real first threshold for loss in the average, not a target-by-target uniformity theorem.

Archive comparisons: [two-regime occupancy](https://github.com/eliottcassidy2000/math/commit/d7a05bf5fee8923bb3fe1ae87ee5bd1f79cf725c) separates occupancy constraints from a relaxed moment; [carry-fiber accounting](https://github.com/eliottcassidy2000/math/commit/2eb6c723984f663a0f6d377eebc7aa98b0552b10) highlights why the actual residue class and excluded words must remain named; [variance level decomposition](https://github.com/eliottcassidy2000/math/commit/678c69a0fd4d578c281b40bad9d11e99eec1c855) keeps the variance contribution separate from the exponential term. The [peer's relaxed erased-tail tariff](https://github.com/eliottcassidy2000/math/commit/3df662247cf83c09083353f367ac67f214150907) prices mandatory lost entries directly; here the mandatory loss is in the available whole-composition mass.
