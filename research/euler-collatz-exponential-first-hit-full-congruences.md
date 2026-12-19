# Exponential exact-time Collatz fibers in every congruence class

Combine [bounded congruence routing](collatz-bounded-profinite-routing-tower-collapse.md) with [the exact-time inverse tree](euler-collatz-exponential-fixed-first-hit-fibers.md). For every positive modulus M and every residue r, there are at least C_M λ^H seeds x ∈ [1,2^H] in that class whose first hit of 1 is exactly H shortcut steps, for all sufficiently large H. Here λ≈1.15096 satisfies λ^(-4)+λ^(-6)=1. Unlike a bounded-time route, the repair must use *exactly* the available time, not merely its parity.

**Equal-time translation bank.** Write M=2^k 3^ell m with gcd(m,6)=1. Write E(x)=x/2, O(x)=(3x+1)/2. The two chronological blocks EO and OE have the same slope A=3/4 modulo m and constants differing by 1/4. Take a fixed long sequence of two-step blocks. At positions whose number of following blocks is a multiple of ord_m(A), replacing one block changes the final output by the same unit 1/4. With m−1 such positions all translations are available, with exactly the same length and odd count. For m=1 take no blocks. This is a local equal-time shear, not an inverse of the actual Collatz map.

**Synchronize the exact clock at 3.** Follow the first k parity bits fixed by r with one translation-bank word and then B consecutive odd steps, where B=1+v_3(d), d=ord_m(2) (d=1 if m=1). Every resulting word has the same length h and odd count s≥B. For a chosen word, CRT supplies a source progression modulo 2^h 3^ell m on which the time-h outputs have the form b+3^(s+ell)m z. Modulo 3^B every such b is the same b0, by the odd suffix. Modulo m the bank can choose b arbitrarily without changing h or s.

For an odd certified unit anchor q≥5 of true first-hit time t, put L=H−h−t. Aim for the time-h output

    y=(2^L q−2^(L−a))/3

with 2≤a≤L. This gives one odd step and L−1 halving steps to q, and never hits 1 earlier. Choose a0 solving

    2^(−a0) ≡ q−3 b0 2^(−L) (mod 3^(B+1)).

This unit equation fixes a0 modulo 2·3^B. For choosing the bank word, specify b mod m by the displayed formula for y modulo m using a0 (all denominators invertible there). Now solve the deeper equation and bank compatibility:

    2^(−a) ≡ q−3 b 2^(−L) (mod 3^(s+ell+1)),
    a ≡ a0 (mod d).

Since b≡b0 mod 3^B, the first exponent class agrees with a0 modulo 2·3^B. The gcd of d and 2·3^(s+ell) divides that number, so both equations have a solution a in a fixed bounded interval [2, 1+lcm(d,2·3^(s+ell))], independent of q and H. This gives y in the required output progression. Taking L at least the upper endpoint makes the word valid. For q sufficiently large it also makes y>b, uniformly over the finite bank, so y lifts to a positive seed in the original cylinder. For such q, y>2 rules out early arrival at 1 before step h.

**Many distinct anchors.** Use the 4/6 virtual-cost stopping antichain from the exact-time inverse tree. At virtual threshold H−h−1−lcm(d,2·3^(s+ell))−9, there are at least λ to that power distinct anchors, with true time t at most the threshold plus 9. Their minimum height tends to infinity. The time-h output of a seed recovers its anchor as the accelerated odd successor of its odd part, so distinct anchors give distinct seeds even across different bank words. Iterating T(x)≥x/2 gives x≤2^H. Taking minima and maxima over the finitely many r mod M gives uniform constants for fixed M.

The equal-time bank is what is missing from parity-only routing. This gives lower bounds on certified fibers, not an estimate for the unresolved seeds or an automorphism-tower equivalence.
