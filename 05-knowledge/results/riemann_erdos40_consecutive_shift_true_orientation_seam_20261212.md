# The true five-shift orientation seam is lower than the projected notch

2026-12-12 · **PROVED**, ordered sum cap 4 or 5 and shifts \(1,2,3,4,5\).

Write \(y=x_1\), \(z_\lambda=x_2+x_3+x_4-\lambda x_5\), with \(\lambda>0\). In the actual five-coordinate retention region, consider continuous paths joining the two penalty-free top profiles
\[
 L=(0,1/4,1/4,1/4,0),\qquad H=(1/4,1/4,1/4,1/4,0).
\]
The highest achievable minimum value of \(z_\lambda\) along such a path is exactly
\[
 B(\lambda)=\max\left\{3/4-\lambda/8,\ 5/7\right\}.
\]
The optimizer switches at \(\lambda=2/7\). By contrast the [two-coordinate roof](https://github.com/eliottcassidy2000/math/commit/4b49bd86db198e831efdcd816f3b2191fd97f4a2) switches its formula at \(1/4\) and \(1/3\); for **every** \(1/4<\lambda<1/3\), the projected route overstates the true bottleneck. This is a finite overlap theorem, not a density statement for Erdős #40.

The unique highest meeting profile for \(0<\lambda<2/7\) is \(P=(1/8,1/4,1/4,1/4,1/8)\); for \(\lambda>2/7\) it is \(Q=(1/7,1/7,2/7,2/7,0)\). At \(2/7\), the entire segment \([P,Q]\) and no other points are highest meetings.

## Two charts and a separator invisible in the projection

Use the [finite compatible-tile atlas and penalty-free top classification](https://github.com/eliottcassidy2000/math/commit/424ba40c07ac44e2c5520b0d5f1ce3c6be83bea4). The Low region \(R_L\) is the union of convex hulls from banks containing no penalty-free High tile; \(R_H\) is defined by omitting penalty-free Low tiles. Both are closed finite unions. They cover the whole region because penalty-free Low and High tiles cannot coexist. Also \(L\notin R_H\), \(H\notin R_L\): a representation of either must have \(z_0=3/4\), \(x_5=0\), and hence use only penalty-free saturated tiles of its own type. Every continuous path between them must meet \(R_L\cap R_H\).

The following two distinct support inequalities detect the missing full-coordinate constraint:
\[
\begin{array}{rll}
 y+4(x_2+x_3+x_4)-x_5&\le3 &\text{on } R_L,\\
 -y+3(x_2+x_3+x_4)-x_5&\le2 &\text{on } R_H.
\end{array}
\]
To check them, a connected Sidon tile with \(n\) vertices has each nonzero coordinate equal to \(1/n\). At \(n=3\), at most two of the positive shifts \(2,3,4\) occur; at \(n=4\) the only saturated tiles use all three. Those with \(x_5>0\) have either High or Low value of \(y\), and direct substitution gives the bounds. The two exceptions where one inequality fails are exactly the excluded penalty-free type in that region. At \(n\le2\) and \(n\ge5\), size alone gives strict inequalities. Thus the following are the *complete* sets of possible equality profiles (some require oriented representatives):

| Region | Equality profiles |
|---|---|
| Low | \(L\), penalized \(H'=(1/4,1/4,1/4,1/4,1/4)\), triples on \(\{1,2,3\}\) or \(\{1,3,4\}\) |
| High | \(H\), penalized \(L'=(0,1/4,1/4,1/4,1/4)\), triples using just \(\{2,4\}\) or \(\{3,4\}\) among the measured shifts |

Indeed, for Low equality a three-site tile needs \(y=1/3\), two of \(2,3,4\), and no 5; with distance 1 only the sets shown are three-point shapes. For High equality a triple has \(y=x_5=0\); the pair \(2,3\) cannot coexist without producing distance 1 or 5.

Adding the inequalities gives \(z_{2/7}\le5/7\) on the intersection. Also \(z_0\le3/4\) globally. For \(\lambda\le2/7\), interpolate these support bounds, giving \(3/4-\lambda/8\) on the intersection. For \(\lambda\ge2/7\), use \(z_\lambda\le z_{2/7}\) since \(x_5\ge0\). The bound on the best path follows.

## Attainment and the entire highest seam

Concrete compatible banks on the two sides are
\[
 \big\{\{0,2,6,9\},\{0,2,5,6\},\{0,3,4\}\big\},\qquad
 \big\{\{0,4,6,7\},\{0,4,7,9\},\{0,4,7\}\big\}.
\]
Compatibility follows by the reflected-triple test: for each pair, no increasing gap pair of one tile appears in reverse in the other. Their profiles are respectively \(L,H',T_{34}\) and \(H,L',U_{34}\) where \(T_{34}\) is the triple on \(\{1,3,4\}\) and \(U_{34}\) measures just \(\{3,4\}\). These banks show \(P=(L+H')/2=(H+L')/2\), \(Q=(4L+3T_{34})/7=(4H+3U_{34})/7\). The paths formed by two straight segments through the better meeting point attain the bound. Compatibility of the whole listed banks also gives the full segment at the crossover.

For uniqueness at the crossover, let \(t\) be the total triple weight in a tight representation on either side. The sum of the three positive coordinates is \(3/4-t/12\), so both representations have the same \(t\). The Low triples all give their extra mass to coordinate 3; the High triples all give it to coordinate 4. Equality in both representations therefore forces all triple mass onto \(T_{34}\) and \(U_{34}\). If \(\alpha\) is the weight of the penalized four-site tile, then \(x_5=\alpha/4\) in both charts, and matching \(y=\alpha/4+t/3=(1-t-\alpha)/4\) gives \(\alpha=(1-7t/3)/2\), \(0\le t\le3/7\). This is exactly the segment from \(P\) to \(Q\). For \(\lambda<2/7\), equality in the interpolated bound also requires \(z_0=3/4\), forcing \(P\). For \(\lambda>2/7\) equality forces \(x_5=0\), selecting \(Q\).

Finally, the projected bottleneck at \(1/4<\lambda<1/3\) is \(3/4-\lambda/[4(1+4\lambda)]\). Its deficit from \(3/4\) is strictly less than both \(\lambda/8\) and \(1/28\), proving the strict projection gap. The loss is not that the projective roof was miscomputed: its two optimal mixtures disagree on the hidden coordinates.

## Dictionary and archive transfers

* The source objects are compatible Sidon banks; an orientation change is a continuous path of retention limits, not a single arc reversal. The true bottleneck retains the full five-vector; the two-coordinate map preserves optimization in each fibre but can identify points from different banks that cannot be glued. The support inequalities and complete equality segment are a finite test of that loss.
* [Ordered transport changes seam stability at fixed orbit and move size](https://github.com/eliottcassidy2000/math/commit/ffc20634e1edfcf21cae55e67d8e4137d01e3060): test overlap of the marked carriers rather than assume a scalar cut value determines the seam. Here the translated question is exactly whether two full-coordinate support faces meet.
* [Hasse deletion digits](https://github.com/eliottcassidy2000/math/commit/f45d105d129b6933623e0b3b6405c62a80dea6a2): keep the residual coordinate through the last comparison. In this setting the two tight mixtures can have different \(x_5\) even with the same displayed \((y,z_\lambda)\); no algebraic Hasse assertion is transferred.
* [Dyadic middle passages from odd-cycle packs](https://github.com/eliottcassidy2000/math/commit/c9065c9893309281f9ea366521e105459daaa6f1): use a concrete joint passage rather than count separate endpoint possibilities. The two explicit compatible three-tile banks play that certificate role; this is not an equality of tournament observables.
