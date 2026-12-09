# The twin-sandwich tetrahedron at 2, 4, 6, 8

**PROVED:** a unimodular simplex of marked local states, a canonical even-primary exterior lift, and exact multiplicative and angle readouts. This gives no twin-prime infinitude or passage from a local wheel to primality.

**Breadth-first inheritance.** The [dyadic gate](dyadic_twin_gate_catalan_moore_20261205/README.md), [wheel and tiling product](simplex_tournament_mod18_20261205/TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md), [one-carry projective odometer](twin_sandwich_27_projective_odometer_20261206/README.md), and [square packaging](twin_sandwich_arithmetic_geometric_lift_20261205/README.md) distinguish unit boundary, true exception and prime-power obstruction. The [prime hexagon and integral duality square](https://github.com/eliottcassidy2000/math/commit/3cb44ee63) distinguishes depth at 2 from support at 3. The concurrent [marked \(K_4\) cubic](rh_cubic_tournament_and_signed_square_hinge_20261209.md) and [physical quartet](four_vertex_prime_stencil_and_signed_cycle_20261209/README.md) warn that a third mixed difference must retain its address order. The [24/25 atlas](twentyfour_twentyfive_weighted_rh_atlas_20261209.md) supplies a useful reciprocal-coordinate comparison, not a prime theorem.

## 1. A literal vertex split in the ternary sieve

For an even midpoint \(m\), keep the binary flags
\[
 L(m)=[3\mid m-1],\qquad V(m)=[3\mid m],\qquad U_2(m)=[9\mid m+1].
\]
At the first \(3\)-wheel level there are exactly three states: lower flank blocked, upper flank blocked, and both flanks live. In the two recorded first-level coordinates \((L,V)\), the upper case is the origin. The third flag refines the upper case, distinguishing depth one from depth at least two:
\[
\begin{array}{c|c|c|l}
m&(m-1,m+1)&(L,V,U_2)&\text{actual marked reading}\\ \hline
2&(1,3)&(0,0,0)&\text{unit on the lower side}\\
4&(3,5)&(1,0,0)&\text{lower block equals the prime 3}\\
6&(5,7)&(0,1,0)&\text{both flanks live at every 3-power}\\
8&(7,9)&(0,0,1)&\text{upper block has depth two}
\end{array}
\]
Thus these are the origin and the three standard basis vectors: a unimodular tetrahedron in the state coordinates, of Euclidean volume \(1/6\). The dyadic triangle \(2,4,8\) is the face \(V=0\). The point 6 is the missing *live* vertex, not a third depth on the dyadic chain. Conversely, the projection forgetting \(U_2\) collapses \(2,8\), so the tetrahedron is a vertex split of the original ternary triangle. Refining the lower blocked state too adds the first depth-two lower representative \(m=10\) with flank 9; the four flags \((L,V,U_2,[9\mid m-1])\) are related to five one-hot states by a unimodular affine change, so \(2,4,6,8,10\) is a marked 4-simplex. The sieve still says nothing about whole-prime status on the live branch.

## 2. How the \(2,3,6\) triangle actually attaches

This triple is not literally a face of the numerical quartet: 3 is a prime *factor*. It gives the bridge \(6=2\cdot3\) from the even rail into the live ternary residue; meanwhile \(4=2\cdot2,\ 8=2\cdot4\) stay on the repeated-depth rail. There are two exact ways to track that distinction:
- In the centered prime wheel, \(v_3(6)>0\) clears both flanks; for \(2,4,8\), \(v_3(m)=0\) and a flank is divisible by 3. Do not identify that divisibility flag with actual primality (the 4 exception).
- In the integral factor square based at 2, the two moves are multiplication by 2 and by 3. Its commuting completion is \(12=\operatorname{lcm}(4,6)\), **not 8**. The four-vertex stencil keeps the repeated doubling output instead of filling the mixed-prime square. This is compatible with the old distinction of integral duality and coherent prime base change.

A canonical integral lift keeps the four labels \(C_m=\mathbb Z/m\). In the Koszul model of \(C_2\otimes^L C_4\otimes^L C_6\otimes^L C_8\), take \(e_2\) as anchor and \(k_m=e_m-(m/2)e_2\), for \(m=4,6,8\). The differential is \(d(e_2)=2,\ d(k_m)=0\). Hence the homology is the three-generator exterior algebra over \(\mathbf F_2\), in dimensions \(1,3,3,1\). The construction is compatible with all faces containing 2; deleting 6 drops \(k_6\) and leaves dimensions \(1,2,1\) for \(2,4,8\). By contrast \(C_2\otimes^L C_3\otimes^L C_6=0\) in the derived category (gcd 1); the two primary pairwise overlaps do not produce a triple intersection. This is a real distinction, not a new categorical model for twin primes.

## 3. One cubic and one reciprocal surprise

The four evenly spaced centers carry the signed stencil \(c=(1,-3,3,-1)\). As in the concurrent quartet result it is the centered score vector of the transitive tournament \(6\succ2\succ8\succ4\), in sample order \(2,4,6,8\); this is **not** a ranking by prime quality. With the actual flank product \(F(m)=m^2-1\) the stencil gives
\[
 \exp\!\left(\sum_{m}c_m\log F(m)\right)
 =\frac{3\cdot35^3}{15^3\cdot63}=\frac{49}{81}=\left(\frac79\right)^2.
\]
The two flanks contribute \(125/189\) and \(343/375\): the internal prime 5 cancels only after retaining both labels. There is also a distinct projective telescope on \(t(m)=(m-1)/(m+1)\): adjacent sandwiches share exactly one odd flank, so \(\prod_{j=1}^k t(2j)=1/(2k+1)\). At \(k=4\) this is \(1/9\); omitting the hidden vertex 6 leaves \(7/45\), not \(1/9\). Neither product is a primality test.

The reciprocal-angle reading reconnects to the earlier ratio:
\[
 \frac12+\frac13+\frac16=1,\qquad
 \frac12+\frac14+\frac18=\frac78,\qquad
 \frac12+\frac14+\frac16+\frac18=\frac{25}{24}.
\]
Thus replacing the independent prime angle \(1/3\) by the two dyadic angles \(1/4+1/8\) adds exactly \(1/24\); adding the live vertex \(1/6\) to the dyadic triangle also carries its \(1/8\) deficit past zero by \(1/24\). The \((2,3,6)\) triangle is Euclidean and the \((2,4,8)\) triangle hyperbolic; the four reciprocal weights are harmonic data, not a claim that such angles realize a Euclidean tetrahedron. The actual tetrahedron above came from three independent flags.
