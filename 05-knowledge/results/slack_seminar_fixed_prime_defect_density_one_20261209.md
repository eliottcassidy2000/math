# Density-one irreducibility for admissible prime-switch defects

This extends Shannon's seminar construction of one admissible quadratic packet at each locally allowed negative defect. See the [complete CRT-local target](slack_seminar_prime_pollock_complete_local_defect_20261209.md) and the [prime-radius lifting archive](prime_only_additive_radius_infinite_admissible_20261209.md).

**Proved:** for all but O(sqrt X) of the integers 0<N≤X with 48|N and N≡0,±1 mod 5, there are six distinct, jointly admissible, irreducible integer quadratic polynomials giving a centered switch of defect −N. In particular this holds for *every* such N with odd v₃(N). Consequently [Bateman–Horn](https://doi.org/10.2307/2004056) predicts realization of each of these defects by infinitely many all-prime switches (and reversal gives +N). The density-one statement concerns the polynomial construction; the assertion about prime values is conditional.

Let h=3^v with v=v₃(N)≥1 and k=N/(8h), an even integer prime to 3. Set
\[
 z=(d^2+k^2-h^2)/(2k),\qquad x=z+d-k,\qquad y=z-d-k.
\]
The switch (x−h,y−h,z+2h) → (x+h,y+h,z−2h) gives (Δ₁,Δ₂,Δ₃)=(0,−8hk,0) by the center equation. It suffices to find an integral arithmetic progression in d on which all six polynomials are integer-coefficient and jointly admissible.

At 2, write d=h+kt; then z=ht+k(t²+1)/2. Choose t odd if 4|k and even otherwise. This gives odd z and even x,y; the six endpoints are odd. Modulo 3 take d=0: z≡−k, x≡y≡k, and the shifts by h vanish. For p≥5 dividing k, use d=h+kt again: modulo p the outputs are among ht, ht+2h, ht−2h, so choose t avoiding three roots. The choices at p|2k fix a disk to sufficient depth to ensure divisibility of the numerator by 2k and unit endpoints. At p≥5 not dividing k, normalize by h, and set κ=k/h mod p; the centers are given by the same formulas with h=1. The following are the numbers of choices of d/h, in order κ=1,…,p−1, from direct substitution:
\[
 p=5:(0,2,2,0),\quad p=7:(4,7,3,3,7,4),\quad
 p=11:(4,4,7,7,10,10,7,7,4,4).
\]
At 5, the admitted κ=±2 are precisely the ones with normalized −8κ≡±1; h² is ±1 modulo 5 and preserves this condition. Take the CRT progression using these finite tests, including all primes dividing 2k and 3,5,7,11. The step is divisible by 2k so expansion gives integer polynomial coefficients. At p≥13 not dividing the step, none of the six quadratics has zero leading coefficient, and they exclude at most 12 residues. Hence no prime divides the product for every parameter value.

The key is to test irreducibility *before* this change of parameter. In d, after multiplying by 2k, the quadratic constants after completing the square are negatives of
\[
 h^2+2hk,\quad h^2-2hk,\quad h^2-k^2+4hk,\quad h^2-k^2-4hk.
\]
The first two occur twice. The last two are −k² mod 3, never squares. The 3-adic valuation of the first two is exactly v; if v is odd neither is a square. If v is even, h is an integer square and reducibility occurs precisely if h+2k or h−2k is an integer square (zero included). Each such condition for N≤X allows O(1+sqrt(h)+sqrt(X/h)) values of k at each h. Summing over h=3^v≤X with even positive v gives O(sqrt X) by geometric summation. Affine parameter changes over Q preserve these irreducibility conclusions. The quadratics are distinct (their centers have slopes 0 or ±1 in d after removing z, and endpoints in the same center differ by nonzero fixed gaps), have positive leading coefficient, and admissibility rules out nontrivial integer content. This verifies the polynomial hypotheses of Bateman–Horn for the stated set of defects.
