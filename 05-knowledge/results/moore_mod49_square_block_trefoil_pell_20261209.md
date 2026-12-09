# One mod-49 digit: packet holonomy, Moore ports, and the 3:1 Pell rail

This extends the [prime-seven packet family](../../01-canon/theorems/THM-794-unbounded-full-active-prime-seven-packets.md), [tournament Moore-port decoder](moore_tournament_port_decoder_20261203/README.md), [rank-variance and signed circuit ledger](relational_circuit_reciprocity_6_12_24_20261209.md), and [marked torus-winding inverse](torus_winding_positive_blocks_20261209/README.md). The shared statistic is a first lift through reduction mod 7. The underlying graphs, affine packets, and Pell orbits are not identified.

## 1. The prime-seven packet really has a hidden translation

In THM-794 the owners have speeds w_j=49H+1−7j for j=0,...,7. Keep its exact event order and lift the sheet token −w_j^(-1) round(w_j x) from mod 7 to mod 49. Each round(w_j x) increases by one in a complete period, at matching sides of the endpoint walls; no new wall-order calculation is needed. As w_j^(-1)≡1+7j mod 49, the token increment is −1−7j. Subtract the increment of owner 0 to remove the common diagonal sheet gauge. The resulting marked return vector is

    (−7j)_(j=1,...,7) modulo 49.

It vanishes mod 7 but not mod 49. Independently the seven visitor inverse residues sum to 7+7·28≡7 mod 49; with signed token updates the visitor sum drift is −7. These are two distinct readouts. In either case every complete period has nonzero lifted drift of order seven. H−1 periods add it H−1 times; if seven divides H−1 the total vanishes. The precise claim is not that every possible full run has nonzero total. The [archive's sheet tournament](../../01-canon/theorems/THM-794-unbounded-full-active-prime-seven-packets.md) is invariant under rotation and remains a useful reference; without a marked lift it cannot see this motion.

## 2. The tournament minority matching must retain that same layer

The verified small Moore carriers use a majority tournament arrow and an exceptional matching contact between fibres. [Hafner's biaffine presentation](https://www.math.auckland.ac.nz/~hafner/his.pdf) of Hoffman–Singleton uses the field rule a→a+ij; it is the 5-symbol rule of the earlier tournament port decoder. A move back subtracts the shift. In such a translation table the composite around an alternating rectangle has displacement

    κ = ij − i'j + i'j' − ij' = (i−i')(j−j').

Adding a shift depending just on the source fibre or just on the destination fibre does not change this curvature. In a field, distinct opposing fibres preclude zero curvature, hence preclude an alternating four-cycle. Over Z/49, a rectangle flat mod 7 can either move or stay flat at the next level:

- exactly one of i−i', j−j' divisible by 7 gives a nonzero translation in 7Z/49;
- both divisible by 7 gives zero translation, hence a square through each of the 49 symbols.

Using all 49 addresses on both sides, the literal product rule gives exactly 49·[7 binom(7,2)]²=1,058,841 such alternating four-cycles. These are about the decoded matchings, not triangles in the majority tournament.

There is a stronger obstruction independent of the product formula upstairs. Suppose every matching on 49 symbols lifts the mod-7 translation by i_0 j_0, depending only on the reduced address labels. Fix two rows with the same i_0 and a starting symbol in one. Every two-hop output in the other row, through any opposing fibre, has the same low symbol mod 7. There are at most seven outputs available. With more than seven opposing fibres, a collision and hence a four-cycle is forced, irrespective of the high-digit permutations. The symmetric claim holds with the sheets interchanged. In particular, if both sides have more than seven fibres among seven low address classes, **no such lift can satisfy Moore uniqueness**. This is a finite information obstruction, not a nonexistence proof for a Moore graph of degree 57. The ring Z/49 and the field F49 must not be interchanged; in the field, the no-zero-divisor argument for the rectangle works.

## 3. Exactly classify the 3:1 unit-stride block rail

Balance the squares in adjacent positive blocks of lengths p and q. Write r=p−q, L=p+q, P=pq, and let c be the center of the whole interval. The signed quadratic read is

    r c² − 2P c + r(r²−1)/12.

To see the constant, reflect the q positions on the right into the first q positions on the left; their squared offsets cancel. The r positions left over are central and their squared offsets sum to r(r²−1)/12. The linear coefficient follows by summing signed offsets, which gives −P. Thus the discriminant in completed-square form is V²=P²−r²(r²−1)/12. For c=(P+V)/r the first base is c−(L−1)/2.

Now put p=3q. Then r=2q and

    V²=q²(23q²+1)/3,
    w=V/q,  3w²−23q²=1,
    x=3w,   x²−69q²=3.

For integral block lengths and unit-stride integer starts, w is rational; its denominator squared divides 3 by the middle equation, so it is integral. Conversely a positive solution has w>q and w,q of opposite parity, and gives the positive integer first base a=(w−q+1)/2. The other completed-square root has negative first base. Therefore the Pell test is equivalent to the block identity, with no further integrality filter.

The entire positive 3:1 rail is a single orbit:

    x+q sqrt(69) = (108+13 sqrt(69)) (7775+936 sqrt(69))^k,  k=0,1,2,...

One can prove completeness with a small exact check. The unit ε_69=7775+936 sqrt(69) has norm one (the continued fraction [8;overline(3,3,1,4,1,3,3,16)] also shows it is fundamental, though that fact is not required). Multiply any positive norm-three solution by a power of ε_69 to place it in [sqrt(3), ε_69 sqrt(3)). Its q is then nonnegative and at most 1621: the endpoint is sqrt(3)(ε_69−ε_69^(-1))/(2 sqrt(69))=936 sqrt(3)<1622. The entire exact check is:

    from math import isqrt
    assert [(isqrt(69*q*q+3),q) for q in range(1622)
            if isqrt(69*q*q+3)**2 == 69*q*q+3] == [(108,13)]

The next q values after 13 are 202163 and 3143634637. For q=202163 the two positive blocks are 178801,…,785289 and 785290,…,987452. Multiplication grows the actual interval, not just a normalized congruence class.

## 4. The trefoil hits the 3:1 rail once, and both Pell units lift through the same finite torus

The primitive marked winding (3,2) is the Berggren child (5,12,13) of (3,4,5); on Euclid coordinates the branch is (u,v)→(2u−v,u), taking (2,1) to (3,2). See [Conrad's descent proof](https://kconrad.math.uconn.edu/blurbs/linmultialg/descentPythag.pdf). For the Gaussian odd-leg marking the trefoil selects (W,V,P) proportional to (5,12,13). On the 3:1 rail P=3q², so V/q=36q/13. Substitution into 3w²−23q²=1 gives q²/169=1. Thus **q=13 is the unique intersection with this marked winding on the entire 3:1 rail**, not a claim of trefoil uniqueness among all block-length ratios. It gives sums of squares over 12,…,50 versus 51,…,63. The trefoil does not persist on the norm-69 orbit: that orbit preserves the 3:1 ratio, not V/P.

The imbalance at the common point is r=26=(real part of (2+sqrt(3))³), and the Gaussian norm condition is r²−3s²=1 with s=15, W=rs/2=195. Thus a different Pell unit ε_3=2+sqrt(3) preserves the **Gaussian imbalance norm**, not the 3:1 length test. The Pythagorean tree changes the winding; neither Pell rail is the whole ternary tree.

The modular comparison is sharper than a shared appearance of 7:

    ε_3^8  ≡ 1+35 sqrt(3)   (mod 49),
    ε_69^8 ≡ 1+14 sqrt(69)  (mod 49).

Both units have order 8 mod 7, verified by squaring (their fourth powers are −1). Each eighth power acts as a nonzero translation on the norm-one lift coordinate 1+7t sqrt(D): it adds 5 or 2 to t. So each has order 56 mod 49, and order 8·7^(j−1) mod 7^j by the binomial lift. More concretely, 11²·3≡69 mod 49, so sqrt(69)→11 sqrt(3) is an isomorphism between the two quadratic rings **at this modulus**. Under it ε_69 maps to 33+6 sqrt(3)=ε_3^45 mod 49, and its eighth power maps to 1+7 sqrt(3). The exponent 45 is a unit modulo 56, so the two rails generate the same local norm-one clock with different steps. For the norm-three orbit the clock acts on the marked starting point, a unit at 7, not on the norm-one origin itself.

This is the same order-seven translation mechanism as the packet lift, after choosing and rescaling a marked coordinate. The number 56 here is a group period, not a realization of the 56-row Moore decoder. Indeed the two-hop collision bound above is exactly why a faithful arithmetic clock is not, by itself, a source of Moore matchings.
