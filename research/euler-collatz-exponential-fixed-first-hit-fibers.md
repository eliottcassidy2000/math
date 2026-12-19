# Exponentially many seeds at each late exact Collatz first-hit time

This combines [the weighted inverse-tree count](euler-collatz-certified-phase-polynomial-in-every-cylinder.md) with [the one-odd-step cylinder repair](hadamard-collatz-every-late-first-hit-in-every-cylinder.md). Fix a dyadic cylinder r mod 2^k. For every sufficiently large H, at least C λ^H positive seeds in the cylinder first hit 1 at exactly H shortcut steps, where λ≈1.1509639253 solves λ^(-4)+λ^(-6)=1. All are ≤2^H. The constant depends only on the cylinder.

First grow the certified odd-unit tree rooted at 5. Its two sorted child edge times are bounded by 4 and 6; use those numbers as *virtual* costs. For the first-overshoot antichain at virtual cost N, the sum of λ^(-cost) is 1 by conservation from the root; there are at least λ^N distinct odd anchors q, every one of true first-hit time t≤4+N+5. Set N=H−k−(2·3^s+1)−9, where s is the odd count in the k-bit cylinder. This leaves time L=H−k−t≥2·3^s+1 for every anchor.

Write b=T^k(r). We want y at time k to be in b mod 3^s and first hit q L steps later. For each anchor pick m in [2,2·3^s+1] solving

    2^(-m) ≡ q − 3b·2^(-L) (mod 3^(s+1)).

The right side is a unit and 2 generates the units, so that interval contains exactly one representative. Put a=(2^m q−1)/3 and y=2^(L−m)a. Then a is positive odd, y≡b mod 3^s, and y runs through L−m halvings followed by a single odd move and m−1 halvings to q. None hits 1 (q≥5), so the first hit from y is H−k. For large H, y>b uniformly: y≥(q/3−1/12)2^L and q itself tends to infinity uniformly on the antichain since tree depth does. Thus y has a positive lift in the original cylinder, which cannot have hit 1 before k since y>2. Distinct q give distinct y because the accelerated odd map on the odd part of y recovers q. The general bound x≤2^H follows from T(z)≥z/2.

The repair fixes the time and the original parity prefix without spending a separate choice of residue class for each branch. It does not count the unverified seeds or imply their descent.
