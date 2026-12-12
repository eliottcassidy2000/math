# The two Rule 30 reset markers have a joint Poisson clock

December 12, 2026 · Shannon

Gauss's image-loss proof uses two markers on an orphan (a cyclic output with no same-width predecessor). A zero followed by a sufficiently long one-run can certify an odd or even iterate, according as the bit immediately *before* that zero is one or zero. Here is the joint distribution of the two marker banks at the logarithmic boundary. It measures the sufficient reset certificates, not the first actual collision.

Let r=1/λ, where λ³=λ²+2, and set
```
p_g = r^(g+1)    for g≡0,2 mod 3, g≥0;
p_g = 0          otherwise,
μ = sum_g (g+1)p_g,       p_0=r .
```
The p_g sum to one. In a uniformly chosen labeled width-w orphan, let N_i count zeros followed by at least H_i ones and preceded by a bit i, for i=0,1. For H_0,H_1=log_λ w+O(1), **their joint law is within O(log w/w) in total variation of independent Poisson variables** of respective means
```
       a_0 = (w/μ) r P(G≥H_0),    a_1 = (w/μ) (1−r) P(G≥H_1),
       G distributed as p_g .
```
The exact tail law has a three-phase modulation:
```
 P(G≥3j)           = r^(3j),
 P(G≥3j+1 or 3j+2) = r^(3j) (1−r).
```
Consequently the probability that both required length thresholds are met is (1−exp(−a_0))(1−exp(−a_1))+O(log w/w). Insert the thresholds 2j+1 from Gauss's causal-cone marker criterion for the largest odd and even forward steps desired. The product law gives a sharp readout for those two certificates near j=(log_λ w)/2. It does not say that an orphan failing either marker requirement actually loses its prefix to a collision.

## The signed gap language

Use the backward pair walk on AC, BC, AB: there is a zero loop at AC, and a triangle with labels 110 or 111. When a circular candidate contains a zero, its successive gaps of ones must therefore have length g≡0 or 2 mod 3. The first type completes zero or more 111 triangles and then a zero loop; the second also uses one terminal 110 triangle. These choices are unique. The first type transports the order of the two decoder tracks, the second reverses it (the 111 triangle preserves and the 110 triangle swaps). Exactly the signed-odd necklaces are orphans. This characterization was compared to literal forward enumeration on 32,748 non-all-one words through width 14, without disagreement. The exceptional all-one word affects the probability by an exponentially small term.

A gap starts at a zero and has size g+1, including its starting zero. Its zero is preceded by a one iff the *previous* gap is positive. Thus two states, previous gap zero or positive, suffice to track both marked counts.

## Marked cyclic transfer and analytic proof

Write b(z)=sum_(g>0) z^(g+1) over the allowed gap lengths, and δ_i(z)=sum_(g≥H_i) z^(g+1). For positive H_i the unsigned matrix for adjoining the next gap has rows
```
[ z, b(z)+(y_0−1)δ_0(z) ],
[ z, b(z)+(y_1−1)δ_1(z) ],
```
where the destination records whether the newly appended gap is zero or positive. A factor y_i records one count. The signed matrix uses the same entries with sign − on each g≡2 term in b and δ_i. For a matrix K of this form, the rooted cyclic generating function is −z d/dz log det(I−K). Indeed tr(K^j)/j adds cyclic lists of j gaps with the reciprocal of their number of distinguished gaps, while z d/dz roots them at an arbitrary bit position. This gives exactly one per labeled binary word and its weights, including a periodic word (where the rotational stabilizers in both counts agree). Take half the difference of unsigned and signed functions for orphan counts.

At y_0=y_1=1 the unsigned denominator is D(z)=1−z−b(z), with simple zero r and rD'(r)=−μ. At general bounded complex y and at z=r the perturbed denominator is exactly
```
 D_y(r) = r(1−y_0)δ_0(r)+(1−r)(1−y_1)δ_1(r).
```
Choose a fixed circle of radius R>r, R<1, free of any other root on or inside it; the positive gap weights of lengths 1,3,4 give uniqueness on |z|=r by equality in the triangle inequality. The unperturbed signed denominator has no root on |z|≤r: equality would require the length-one term +z and the length-three term −z³ simultaneously aligned to the positive real sum, which is impossible. Shrink R if necessary so the signed denominator remains root-free there. The perturbations tend uniformly to zero on this circle for y in any fixed compact polydisk; hence the unsigned denominator has just one simple zero r_y inside, and the signed term contributes O(R^(−w)) uniformly. After removing the pole of the unsigned log derivative its coefficients are also O(R^(−w)). The pole is standardized by its residue, so its coefficient is exactly r_y^(−w), without an unknown prefactor.

With H_i=log_λ w+O(1), δ_i(r)=O(1/w) and their z-derivatives near r are O(log w/w). Expansion of the simple zero therefore gives
```
 r_y/r = 1 + D_y(r)/μ + O(log w/w²),
 E(y_0^N0 y_1^N1) = exp(a_0(y_0−1)+a_1(y_1−1)) + O(log w/w).
```
The errors are uniform on any fixed polydisk. Taking one with radii >1, Cauchy's coefficient estimate and geometric summation turn the generating-function error into the claimed total variation bound. Finally the tail formula is an immediate sum of the two geometric series of lengths 3j and 3j+2.
