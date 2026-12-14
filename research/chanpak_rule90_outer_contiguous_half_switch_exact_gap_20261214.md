# The outer contiguous Rule 90 switches cannot act as exact +2 moves

2026-12-14. [Hadamard's physical mod-four seam](https://github.com/eliottcassidy2000/math/blob/1e1275609a138d8be9aea1bd3af2e664fe16470e/research/rule90_prime_blocks_chan_pak_seam_cyclotomic_norm_20261214.md) flips a contiguous half of the apex arcs at the last mixed Rule 90 layer. Its change is 2 mod 4. Here we determine exact lower bounds for the outer switches, including a growing range of switching addresses. Modulo-four success does not give a small integer move.

## Model and exact jumps

Use an apex over a transitive spine with 2m sites. The copied mask is w w, where w has length m, starts with 1 and ends with 0. Choose a contiguous switch of length m starting at index p, with 1≤p≤m−1. It preserves the two strong contacts. Split w=UV with |U|=p and |V|=q=m−p. The new mask is (U complement(V)) (complement(U) V). The Hamming distance is m, independently of w. The formulas below apply to all m, although m dyadic is the Rule 90 selection.

- For p=1 or p=m−1, and m≥3, the **exact smallest absolute jump** is 3·2^(m−1)−10. At p=1 the unique minimizing w is 11 followed by zeros, and the jump is negative. The first m=2 switch does give +2.
- For p=2 or p=m−2, and m≥4, the exact smallest absolute jump is **22**.
- More generally, for p≥2 and q≥3p+6, the exact smallest absolute jump is **3·2^p+10**. The unique minimizing w is U=10...01 followed by V=10...00. By reflection the corresponding statement holds from the other edge. Thus for all dyadic m, a growing outer range of minimum-size contiguous flips cannot give an exact ±2 move. The central switches and noncontiguous switches are not covered by this theorem.

## A common count identity

For any binary word W let R_W be its binary integer read most-significant-bit first, W_W its reversed (least-significant-bit first) value, and Z_W=2^|W|−1−W_W. Write H(W) for the one-apex path count. From the [weighted-inversion formula](https://github.com/eliottcassidy2000/math/blob/1e1275609a138d8be9aea1bd3af2e664fe16470e/research/rule90_prime_blocks_chan_pak_seam_cyclotomic_norm_20261214.md) with weights 1,1,2,4,..., crossings between concatenated words satisfy

    H(XY)=H(X)+H(Y)−1+R_X Z_Y + last(X)(1−first(Y)).

The product counts all cross pairs with geometric weights, and the final term repairs the adjacent pair. Also

    H(complement X)−H(X)=W_X−R_X−first(X)+last(X).

For the second identity, subtract the contributions of 1→0 and 0→1 pairs and collect the coefficient of each bit. Both formulas hold even when the shorter words do not themselves meet the strong endpoint condition.

Put A=2^p, B=2^q, a=R_U, b=R_V, u=W_U, v=W_V, c=last(U), d=first(V), Z=B−1−v, K=B/2−b, and D=2u−A+1. The exact signed jump Delta=H((U complement(V))(complement(U)V))−H(UVUV) is

    Delta = (2AK−4a−2)Z + B[1+u+a(D+1)−A/2] + AK−2a−2(c XOR d).      (*)

For the inner H-sum minus 2H(UV) the two identities give u+v−a−b−2(c XOR d)+a v+(A−1−3a)Z. The exterior products are (Ba+B−1−b)(u+AZ) versus (Ba+b)(A−1−u+AZ), with correction +1 on the complemented side; combining gives (*).

## The first two outer addresses

At p=1 use Q=2^(m−1), R=R_w, Z_0=Z_w, e=1−w_1. Formula (*) equivalently becomes

    Delta = 3Q+1−2e − (2R−3Q+3)(Z_0+1).

For m≥3, R is even, Q is divisible by four, and Z_0+1≥Q+1. The odd multiplier K_0=2R−3Q+3 is 3 mod 4. If K_0≤−1 then Delta≥4Q; if K_0≥7 then Delta≤−4Q−6. At K_0=3 necessarily R=3Q/2, so w=110...0, e=0 and Z_0+1=2Q−3. This gives Delta=10−3Q and proves the first minimum. The m=2 count is 9→11. Reversing and complementing the mask preserves H and sends p to m−p.

At p=2 the two possible prefixes U give, with B=2^q≥4 and even K,

    U=10: Delta=(8K−10)Z + 4K−4−2d;
    U=11: Delta=(8K−14)Z + 14B + 4K−6−2(1 XOR d).

Here Z≥B/2. For U=10, K≤0 gives magnitude at least 5B+4, and K≥2 gives at least 3B+2, already >22 for B≥8. The only K≥2 case at B=4 is K=2 and V=00, giving +22. For U=11 and K=0 the suffix is V=10...0, giving +22. At K≥2 the value exceeds 14B; at K≤−2 it is at most −B−14, which is ≤−22 for B≥8. The K≤−2 case is impossible at B=4 since b≤B−2. This proves the second minimum.

## Why the outer range has an exact discrete cutoff

Let p≥2 and B≥64A³. Suppose |Delta|≤3A+10. Rewrite the last term of (*) using (2AK−4a−2)/2, so that the coefficient is multiplied by Z+1/2 and the remaining constant is 1−2(c XOR d). The B-bracket has magnitude ≤A²+A. As Z≥B/2, this implies |K|≤A+4. Also K is even, since b ends in zero as a binary integer (V has last bit zero), and B/2 is even.

For a fixed K, let rho(j)=sum_(i>=0) j_i 2^(−i−1) be the binary radical inverse. The long suffix has the following exact reverse-value chart:

    K<=0: Z=B(1−rho(−K))−2, d=1;
    K>0:  Z=B rho(K−1)+1, d=0.

For the first row, b=B/2+(-K) so the leading 1 of b becomes the trailing 1 of v. For the second, b=(B/2−1)−(K−1), a complemented lower block. The coefficient of B in Delta is therefore a rational with denominator at most 4A, while the remaining integer has magnitude at most 3A²+18A+4. Our size separation ensures any nonzero B coefficient gives |Delta|>3A+10: B/(4A)≥16A². Thus only exact cancellation is relevant.

- At K=0, the coefficient equals (2a+1)(u−A/2−1). Its zero forces U=10...01, and the remaining jump is 6a+4=3A+10.
- At K<0, the remaining jump is −3AK+6a+2+2c, already >3A+10 since K≤−2 and a≥A/2.
- At K=2, the coefficient equals 2A+(2a+1)(u−A/2). For it to vanish, the odd integer 2a+1>1 would have to divide the power of two 2A, impossible.
- At K≥4, the remaining jump is 3AK−6a−2−2c≥6A+2>3A+10.

This gives the stated minimum and witness. The argument uses a leading-scale bound plus an integrality test at the potentially canceling address, not an assumption that the leading product determines the sign.

## Exact finite checks and a scope guard

The displayed jump formula was compared with literal weighted inversions for 20,481 pairs (w,p) at 2≤m≤12. For m=4,8,16, exhaustive search finds no exact ±2 anywhere among the contiguous endpoint-preserving switches. This finite observation does not extend the proved outer range to all inner switches. Also, minimum-size **noncontiguous** bundles can give an exact jump at other widths: at m=10 the copy of w=1000010010 has H=389785, and the complement pair with first half x=1010110001 has H=389783; exactly one contact in each opposite pair is flipped. The restriction to the physical contiguous clock matters.

Archive draws: [Petersen/Paley temporal coupling](https://github.com/eliottcassidy2000/math/blob/1df16d4b3bd8d79cf74fb958e006b4640a2c4a6c/05-knowledge/results/ternary_phase_recursion_paley_polya_torsion_20261209/README.md) distinguishes order from a common marginal; [the Pell norm address sieve](https://github.com/eliottcassidy2000/math/blob/1df16d4b3bd8d79cf74fb958e006b4640a2c4a6c/05-knowledge/results/overnight_norm_and_selector_20261207/NORM-ADDRESS-SIEVE.md) splits a scalar product before testing its congruence; the [twin-prime sandwich return](https://github.com/eliottcassidy2000/math/blob/1df16d4b3bd8d79cf74fb958e006b4640a2c4a6c/05-knowledge/results/twin_sandwich_18_dyadic_and_42_common_return_20261209.md) retains both flanks when a shared dyadic return has hidden defect. Here the radical-inverse address and the exact product are the two separate requirements.

This is an exact obstruction for a particular Rule 90 tournament compiler. It neither proves a Chan–Pak gap for unrestricted tournaments nor bounds the Gilbreath wall. The next construction must either use inner/noncontiguous switching or carry another physical arc edit with an exact compensating integer count.
