# One fixed vertex can repair every aligned two-clock seam

Fix an odd prime p and the permutation consisting of two p-cycles A and B and one fixed vertex z. Exactly

    2^p (2^p−2)

labeled prime tournaments are fixed by this permutation. More explicitly, the seam between A and B must be nonconstant, and z must point into one shore and receive arrows from the other. There is no extra exclusion for alignment. Without z, [aligned seams are decomposable](https://github.com/eliottcassidy2000/math/blob/2d33bff4471c8c8f30a137c2af460ea57d83f6bf/research/euler-prime-tournament-two-rotating-cycles.md), so adding one external viewpoint repairs them.

If the seam is constant, A is a module; if z sees both shores the same way, A∪B is a module. Suppose neither holds. An invariant proper nonsingleton module would have to be A, B, A∪B, A∪{z}, or B∪{z}. The seam rules out all but A∪B, and z rules that one out. A noninvariant strong module would have p disjoint translates, hence have size two if it were nonsingleton, as 3p>2p+1. It cannot contain z, which all its translates would share. The only disjoint matching available crosses the shores. But z distinguishes the two endpoints of every such edge, so no matched pair is a module. A tournament with no proper nonsingleton strong module is prime or transitive by Gallai; the transitive possibility has no such automorphism. The criterion follows.

There are 2^((p−1)/2) independent skew choices on each shore, 2^p−2 nonconstant relative-phase masks, and two choices for the sense of z. Dividing by the centralizer factor 2p² gives the coefficient of p₁p_p² in the prime-root cycle index. At p=3, this gives 48 fixed labeled tournaments and coefficient 8/3 at order seven, agreeing with the small orbit census (three C₃ quotients plus the order-21 automorphism group). At p=5 it gives 960 fixed labeled tournaments and coefficient 96/5 at order eleven. Among the fixed prime configurations at 2p+1, precisely 4p·2^((p−1)/2) arise by repairing a previously aligned seam; deleting z from the others leaves a prime tournament.

There is a direct analogy with retaining one marked observer in a tournament tiling: what matters is its different comparison to the two shores, not merely that the total vertex count increased from the even rail to the odd rail. This is a structural way to read one nontrivial prime-cycle coefficient, not a formula for the entire sequence.
