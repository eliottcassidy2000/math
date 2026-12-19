# Moving a pinned Pollock singleton costs a growing radius

**PROVED, restricted chart.** This strengthens the [Pell equality height fence](pollock-pinned-cube-sharp-height-fence-and-unit-motion-cost.md) for [the one-step local singleton repair](shannon-pollock-unit-singleton-repairs-pinned-cube.md). The distinction is the same as for [fixed-shell Pythagorean switches](littlewood-pollock-two-rotations-beat-prime-height-fence.md): preserving local access to a shell does not price a move in the actual positive integer box. Here the obstruction comes from an odd two-shore moment, not a missing local residue class.

Let F(x)=(x³−x)/6 and take the Pell family m²−3(2H−1)²=−2 with m,H>0, m→∞. The cube m³ is exactly the sum for the five shifted indices m+u with offsets (−H,−H+1,0,H−1,H). Now insist on five distinct indices ≥2 summing to 5m and containing m+d for a fixed d=+1 or −1. If such a packet exists at radius H+s, then
```
liminf s/√m ≥ (1/2)√(2β+dβ²),  β=1/√12.
```
The bounds are 0.406412… for d=+1 and 0.351431… for d=−1. The statement is along any infinite sequence of successful shifted packets; it does not assert that they exist, that these constants are sharp for integer solvability, or that a non-centered Pollock representation has the same constraint. Since the two choices have positive lower bounds, no bounded radius enlargement can make the one-step repair exact throughout this Pell family.

## Proof

It suffices to treat a subsequence with s/√m bounded and tending to a finite σ; negative s is already ruled out by the equality height fence. Write R=H+s. Since H/m→β, ultimately R<m/2. Let v be the five-vector (−R,−R+1,0,R−1,R) and let u be the actual offset five-vector. Its integer distinctness and zero sum imply v majorizes u: v reaches the largest possible sums of the top one and two entries and, by the same argument at the lower end, of the top three and four. The function h(x)=F(m+x)−(m−R)x²/2 is convex for |x|≤R because h''(x)=x+R. Thus
```
(m−R)/2 · (Σv_i²−Σu_i²) ≤ ΣF(m+v_i)−m³
                              = m[(4H−2)s+2s²].
```
Remove the singleton d. The remaining four offsets therefore have total squared deficit from 4R² of order O(m(s+1)). Each deficit R²−u_i² is nonnegative and is at least R(R−|u_i|), so each offset has |u_i|=H+O(s+1). Their sum is −d; consequently exactly two lie near +H and two near −H. Write these offsets as ε_i H+a_i, where ε_i=±1 and a_i=O(√m).

Define the named difference D=Σ ε_i a_i and J=D+2. The sum condition Σa_i=−d gives D≡d (mod 2), so J is odd. Expansion against the original extremal packet yields exactly
```
0 = 2HJ − dH²/m + Σ(1+ε_i H/m)a_i² − 1
    + (Σa_i³+d³)/(3m).
```
In particular J is bounded. Pass to a subsequence with J constant and each a_i/√m convergent to b_i. Since Σa_i and D are bounded, the two limiting b's on each shore sum to zero. The cap R gives a_i≤s on the positive shore and a_i≥−s on the negative shore. The zero sum on each shore then gives |b_i|≤σ for all four. Dividing the identity by m and passing to the limit gives
```
Σ(1+ε_i β)b_i² = dβ²−2βJ.
```
The left side belongs to [0,4σ²]. As J is odd and β²<2β, it must be at most −1 for either sign of d. Hence 4σ²≥2β+dβ². Taking the smallest subsequential limit proves the claimed bound.

In the limiting algebraic relaxation this inequality is attained: choose J=−1 and b-values (σ,−σ) on each shore with 4σ²=2β+dβ². That only checks the leading equations. It does not construct a lattice packet at that radius. The next question is whether the exact cubic correction and parity can simultaneously hit a Pell target at any O(√m) extra radius.
