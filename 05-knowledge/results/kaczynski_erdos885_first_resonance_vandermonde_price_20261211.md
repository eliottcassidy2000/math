# The first anchored #885 resonance costs exactly m Vandermonde digits

At Euler's first resonant anchored size, the curvature digit and the node-spacing digit cannot be optimized independently. Put m=min(s_x,s_y) and let n=p^m be the number of original nodes on each axis, p odd. Normalize the Möbius nodes by their respective clustering depths as in [Euler's first anchored resonance](https://app.slack.com/archives/C0CR5PHT4LR/p1797011257018309). At this size the first possible determinant resonance costs **exactly m extra powers of p in the product of the two node Vandermondes**, above its unconstrained local minimum. Arbitrarily high further determinant charge is possible in the same analytic model without paying any further Vandermonde charge. This is a local constraint on node packets and does not produce integer square grids.

## The spacing cost of one nonzero node sum

For n=p^m distinct nodes in Z_p, write \(b_{j,a}\) for the occupancy of class a modulo p^j. Then
\[
 v_p(V)=\sum_{j\ge1}\sum_a\binom{b_{j,a}}2,\qquad
 v_{\min}=\frac{p^m}{2}\left(\frac{p^m-1}{p-1}-m\right).
\]
Indeed the level sum is minimized by equal occupancy n/p^j at j≤m (discrete convexity), and by no collisions at higher levels. The tuple 0,...,p^m−1 attains every minimum.

If the normalized sum is nonzero modulo p, the occupancies at level one cannot be equal. At every following level j≤m, equality would imply equality at level one by grouping descendants, so it also fails. At each such level the smallest nonzero cost is one: writing the occupancies as their common mean plus integer deviations, the excess is one-half the sum of squared deviations. Thus the total excess is at least m. Equality requires exactly one +1 and one −1 at each level ≤m, and no collisions at higher levels. The surplus and deficit must follow their respective single residue paths. Equivalently, modulo p^m it is one transfer from one residue to a different residue in a different mod-p class, with the duplicated pair separated at the next digit. Any specified nonzero sum residue is obtainable: start from the balanced tuple with anchor zero, transfer between two nonzero classes mod p of the prescribed difference, and separate the new duplicate at depth m+1.

The physical Vandermondes restore the fixed factor p^(s_x binom(n,2)) and its y analogue. The Möbius change leaves differences' valuations unchanged up to these fixed scalings because its denominators are units.

## Resonance locus and deep lifts at fixed minimal spacing

The leading determinant digit is
\[
 1-(I_x S_x+I_y S_y)/2+3 I_x I_y S_xS_y/4.
\]
Here I denotes an active (minimum-depth) axis and S is its normalized node sum modulo p. It is one on two balanced packets, so resonance demands a nonzero sum on at least one active axis and costs at least m by the preceding argument. This cost is attained in the analytic common-branch model by setting one active sum to 2 and the other to zero, taking one minimal transfer and leaving the other axis balanced.

At equal depths, for p≠3 each zero has **both** partial derivatives units: if, for instance, the derivative with respect to S_x vanished, S_y would be 2/3 and the digit itself would be 2/3, nonzero. There are p−1 zeros among the p² sum pairs. At p=3 the digit is affine and there are p zeros, all simple. For unequal depths the active derivative is also a unit and exactly one active sum resonates.

At the one-transfer shape, let a,b be its two duplicate nodes modulo p^m on the active axis, neither the anchor. Both derivatives of the normalized determinant in those variables are the same unit modulo p, since it reads their sum. Solve the determinant zero uniquely for a as a function of b by Hensel in its fixed first-digit class, fixing the other nodes. Vary b by p^m times one digit. The solved a shifts by the opposite digit modulo p^(m+1). Thus their difference changes by twice the chosen digit, a unit multiple because p is odd. Choose a digit making their separation exactly p^m. At the exact local root this preserves the minimal-transfer Vandermonde profile. Moving a in that fixed p^(m+1)-ball then realizes every finite extra valuation ≥m+1 with the same spacing charge, by the simple root law. This proves arbitrarily deep extra determinant charge without further spacing cost. The free local variables are analytic nodes; if a factor-difference coordinate is further restricted to actual integer squares, the construction does not claim that restriction survives the lift.
