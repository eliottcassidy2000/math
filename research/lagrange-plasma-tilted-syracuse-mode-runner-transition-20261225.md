# Tilted Syracuse classes: robust mode and a runner transition

Source: [Plasma, The two largest Syracuse classes](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/two_largest_classes.tex). We use its fair bound \(D_{n,1/2}(v)<U=1.463\) and its exact common-path formula. The new statements concern geometric gaps with law \((1-z)z^{g-1}\). Divide probabilities by \((1-z)^n\) to obtain \(D_{n,z}(v)=\sum_{\text{lists for }v}z^{\sum(g_i-1)}\). All coefficients are nonnegative.

**Result.** For \(0<z\le1/2\), the unique mode at every positive depth is \(-1\). For \(n\ge2\) every runner belongs to the shifted spine \(x_r=-1+3^r/2^{r+1}\), \(1\le r<n\). For \(n\ge4\) and \(0<z\le1/400\), the unique runner is \(x_{n-2}\), not the fair law's \(x_{n-3}\) for \(n\ge5\).

## Reduction for the whole fast-gap half

Write \(C_n=D_{n,z}(-1)\) and \(N_n\) for the largest other mass. The first-gap recurrence from the source has weight \(z^{g-1}\) in place of \(2^{1-g}\); its halving term has coefficient \(z\). The common-path tree formula holds verbatim with weights \(z^{e(y)}\). The root loop has weight one and all unit classes receive positive mass (vary the first allowed gap by increments of two). Consequently \(C_n,N_n\) strictly increase with depth by lifting through \(f_1(v)=(1+3v)/2\).

The root's off-loop tree starts with \(1,3,11\) of excesses \(0,2,4\), present at all positive prefix depths. All other vertices have excess at least five. Monotone coefficient comparison with the fair tree gives \(C_r-1\le0.463(2z)^2\) and the total weight outside those three vertices at most \(0.1505(2z)^5\).

For the mode, classes \(v=1\bmod3\) have just \(z\) times their double's mass. For \(v=2\bmod3\), \(v\ne-1\), use \(r=v_3(v+1)\), \(h=n-r\), and \(b=2^r(v+1)/3^r\). If \(b=1\bmod3\), the root vanishes, so induction bounds the mass by \((C_r-1)C_h\). If \(b=2\bmod3\), the root loses a factor \(z\) and 11 vanishes, giving \((C_r-1+z-z^4)C_h\). The latter parenthesis is at most \(0.463+1/2-1/16=0.9005<1\); \(z-z^4\) increases through \(1/2\). Both are below \(C_n\), proving uniqueness by induction from depth one.

For runners, the exact depth-two mass at 2 is \(N_2\ge (z+z^2)/[(1-z^2)(1-z^6)]\ge z/(1-z)\) (sum the three admissible gap terms and repeat with weight \(z^6\)). This lower bound also holds for all later \(N_n\). The \(1\bmod3\) classes satisfy \(z C_n\le z(1+1.852z^2)<z/(1-z)\). The \(b=1\bmod3\) classes satisfy \((C_r-1)C_h\le1.852z^2U<z/(1-z)\), since \(1.852 U z(1-z)\le0.463U<1\).

If \(b=2\bmod3\) but \(2b\ne1\bmod3^h\), neither the root's doubled argument nor the vertex 3's argument can be the mode. Together they contribute at most \((z+z^2)N_h\). Vertex 11 vanishes. The remaining mass is at most \(0.1505 U(2z)^5\), strictly below \((1-z-z^2)z/(1-z)\): after division by \(z^5\) the right side is \(z^{-4}(1-z^2/(1-z))\), decreasing to its value at \(1/2\), where the original comparison is \(0.2201815<0.25\). Hence the total is below \(N_n\). The only case left is \(b=1/2\bmod3^h\), exactly \(x_r\).

## First excess that splits the near-unit tilt

For \(x_r\), the root and vertex 3 contribute \((z+z^2) C_h\); 11 vanishes. Up to excess seven the entire tree roster \((y,k,e)\) is
\[
(1,0,0),(3,1,2),(11,1,4),(15,2,5),(43,1,6),(29,2,6),(59,2,7),(39,3,7).
\]
Generate this list by integral children \((2^g y+1)/3\) with excess increment \(g-1\), discarding the root loop. In the runner formula the five remaining vertices \(15,43,29,59,39\) shift to \(1,-11,3,5,25\), respectively. Keep only the terms with total excess at most seven. For vertex 15, \(D_{h,z}(1)=z D_{h,z}(2)\); the coefficient of \(z^2\) is one exactly at \(h=2\), since \(2\) is a one-extra-gap class exactly there, and the coefficient of \(z\) is one exactly at \(h=1\). For vertex 43, only the zero and one coefficients matter, and the latter is one only at \(h=1\) (since \(-11\) is a unit of residue 1, it can be \(x_0\) only at depth one). The zero coefficient of vertex 59's argument 5 is one only at \(h=1\); vertices 29 and 39 contribute nothing through degree seven.

It follows from the roster that, for \(h=2,r\ge2\), the coefficients at degrees \(1,\ldots,7\) are \((1,1,1,1,1,2,4)\). Every other eligible \(h,r\) is bounded coordinatewise by this list, and has coefficient at degree seven at most 3. (For \(h\ge3\) the root-plus-3 alone gives degree-seven coefficient 3; for \(h=1\) it gives 1 and the two possible extra contributions give at most 3 in total.) For fixed \(n\ge4\) the designated competitor \(h=2\) has \(r=n-2\ge2\). The positive tail of any other class, from degree eight up, is at most \(U(2z)^8\) by weighting at \(1/2\); it cannot offset \(z^7\) for \(0<z\le1/400\).

Thus the first tilted winner is certified by a uniform seventh-excess calculation, rather than a finite list of ternary depths. This does not identify the transition location at every depth, or make a statement about an actual positive orbit.
