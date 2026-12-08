# The elliptic Singer tower: which returns lift to tournaments, Witt, and Collatz?

This builds on the supplied elliptic Frobenius / signed trefoil identification, the [Singer orientation dictionary](../singer_pencil_mirrors_chanpak_20261208/README.md), [Fermat multiplier strata](../fermat_multiplier_fractal_blue_20261208/README.md), [the prior level-11 trefoil lifting](https://github.com/eliottcassidy2000/math/commit/dbaebbcb315ec00edb7f5d7870f04fef9ab351e1), and the [level-11 Euclid parameters](https://github.com/eliottcassidy2000/math/commit/81bb6eb15733af0e26bed4083c7155a62a4d0a02). The user's trefoil naming is retained for its stated multiplier; this note does not assert a new topological realization.

## One curve gives an infinite Singer tower, with an exact every-third-rung break

Use E:y²+ωy=x³+1 over F₄, ω²+ω+1=0. Its F₄ count is 7 (direct replay), so the characteristic polynomial of 4-Frobenius π is X²+2X+4. By the Frobenius endomorphism identity,

    π³=[8].

For r≥1 put q=2^r. The eigenvalues are twice the nontrivial cube roots of unity, so

    |E(F_(4^r))| = q²+q+1    if 3∤r,
                  (q−1)²    if 3|r.

On the first branch the group is cyclic. Indeed a noncyclic group of elliptic-curve points has invariant factors C_m×C_n with m|n, m dividing 4^r−1 by the Weil pairing. The gcd of q²+q+1 and q²−1 divides 3. Moreover if 3 divides q²+q+1 it does so only once. Thus m=1. In the second branch π^r=[q], so E(F_(4^r)) is the full E[q−1], namely C_(q−1)×C_(q−1), since q−1 is prime to 2.

For 3∤r, identify the cyclic group with the Singer address group of PG(2,q), both of order q²+q+1. Normalized Frobenius α=[2]^(-1)π has order three, and α^r=[q]^-1 because π^r is identity there. Hence α is multiplication by q² when r≡1 mod3 and q when r≡2. On the Singer presentation these are the inverse and forward field Frobenius. This transports an operator, not just a cardinality. In particular the sequence begins 7,21,49,273,...: the third rung is already a two-coordinate torsion torus, not another Singer clock. This does not imply an embedding of the whole elliptic curve into a projective plane, or transport elliptic-curve addition to a geometric line operation.

## Point returns and tournament returns at 21

On the cyclic 21 addresses let B=8 (Baer), J=−1 (reciprocal), U=4 (normalized Frobenius), and T=−4 (signed inverse trefoil). As permutations,

    B²=1,   T³=J,   T²=U²,   T⁶=1,   BT=TB.

B and T generate all 12 units mod21. B fixes multiples of 3 and exchanges the two remaining seven-point cosets. T has point cycles 1,2,6,6,6. Negation J is not the same operation as B and is forced to be the cube of T.

A circulant tournament chooses an orientation of each of the 10 antipodal displacement pairs. J sends every choice to its converse, so T has no odd-length orbit on these 1024 labeled choices. There are 16 choices invariant under U (at the five-line pencil, three vertices cycle and two are fixed; that leaves four bits). Consequently T has exactly **8 two-cycles and 168 six-cycles** on tournament presentations. This 168 is a count of orbits, not an identification with the simple group PSL₃(2) of order 168. Using both B and T gives 4 affine classes of size 4 in the odd-symmetry stratum and 84 of size 12 elsewhere. This follows because a tournament multiplier stabilizer is odd, and the only nontrivial odd subgroup of the units mod21 is <4>. B cannot be a multiplier automorphism of any of these tournaments; nor is it an anti-automorphism, since it fixes nonzero displacement addresses. J is always an anti-automorphism, and T is one precisely on the 16 special presentations.

The same orbit argument works at each cyclic rung. With N=q²+q+1 and f=gcd(N,q−1), the number of U-fixed orientation bits is (f−1)/2+(N−f)/6. The first term comes from fixed pairs; every other mirror pair is on an orbit of size three. The signed rotation has 2-cycles exactly on these fixed orientations, and 6-cycles otherwise. This is a recursion of finite clock presentations; it is not an assertion that these moves are the full blue/black tournament metagraph.

## Which moves lift to Golay and Leech?

Derive the Witt design S(5,8,24) at three marked coordinates. The remaining design is PG(2,4). The pointwise triple stabilizer in M24 is the simple group PSL₃(4); the setwise stabilizer restricts faithfully to PΓL₃(4) on the plane ([Mathieu geometries](https://ir.cwi.nl/pub/13079D.pdf)). Thus U is a projective linear Frobenius (order three, determinant one by the field normal basis), and its lift fixes the marked triple pointwise. B is the field involution x→x⁸ on F64, semilinear over F4; its lift exchanges two of the marked triple. Both lift to Golay code coordinate permutations and hence to Leech lattice isometries using the Golay construction.

J does **not** lift with that triple preserved: it sends noncentral points of one pencil line to different pencil lines, although it fixes the center, by the Singer dictionary. Since U is a collineation, T=JU also fails. This is a genuine obstruction between return structures despite the fact that all of them act on the same 21 labels. It says nothing about unmarked lattice isometries not preserving this design presentation.

## A tree appears only after a noninvertible move

On 21 residues the Collatz shortcuts are E(x)=x/2 and O(x)=(3x+1)/2. For the pure even word, E³=B exactly. The odd shortcut has O(x)+1=(3/2)(x+1). It collapses three-to-one onto the coset x=−1 mod3, and then acts as a permutation there; mod7 the translated nonzero values rotate with period six. It is not the trefoil's invertible signed return.

On moduli 7·3^s this gives a finite rooted-tree layer of depth s over the recurrent mod-7 clock: translating x+1, multiplication by 3/2 removes one ternary digit at a time, and its image after k steps is divisible by 3^min(k,s). Any prescribed finite all-odd shortcut cylinder can be lifted by CRT to actual positive starting integers (the parity guard is x=−1 mod2^k). This is not an infinite integer orbit claim. There is also an elliptic analogue on the nonsinger r≡0 mod3 branch: whenever 3 divides q−1, multiplication by 3 on the full torsion C_(q−1)^2 deletes one ternary digit on each axis, so each point in its image has nine preimages in the full torsion group, not three. A choice of one cyclic coordinate recovers the threefold version. This is where two genuinely different branching structures emerge after the same finite-field return.

## The modular, Pythagorean, and Fermat boundaries

- The local Euler polynomial here is 1+2t+4t². The level-11 newform has a₂=−2 too, but at norm 2, not norm 4. After base change to F₄ its trace is a₂²−4=0, so its point count there is 5, not 7. The scalar trace coincidence loses both the norm and the endomorphism action. The correct modular analogy is to retain a Frobenius operator or marked torsion readout alongside traces; there is no claim that a tournament has a weight-two newform. See [level 11 in LMFDB](https://www.lmfdb.org/EllipticCurve/Q/11/a/) and [Frobenius point-count theory](https://ocw.mit.edu/courses/18-783-elliptic-curves-spring-2021/6b139f926bbbe94db322ea23300b0246_MIT18S21_notes13.pdf).
- Primitive Pythagorean triples are the integer charts of a rational norm-one conic, with Euclid's coprime opposite-parity parameters. Its unit-circle groups mod 3 and 7 have orders 4 and 8, respectively: −1 is a nonsquare and the norm-one subgroup is the kernel of the quadratic field norm. Their product mod 21 is a 2-group and cannot include the order-three U. The analogous use of rational parameters and a descent tree therefore has a sharp algebraic boundary. The torus keeping the elliptic Singer phase is not the Pythagorean unit circle.
- On a Fermat prime order the multiplier group has no odd part, so every multiplier action is free on the orientation cube. In particular one never gets the 16 exceptional shorter presentations above from an order-three odd stabilizer. At composite F₅ the [nonunit shelves and paired-orbit cube](../fermat_multiplier_fractal_blue_20261208/README.md) reintroduce that distinction between regular versus shortened presentation orbits. Neither statement claims there are only five Fermat primes.

The common test is not “does the number return?” but “which marked transport returns, and in which category?” At 21 the elliptic curve gives a cyclic group, the plane gives incidence, the tournament gives oriented pairs, and the Witt/Leech lift distinguishes the actual transformations. The Collatz map is the one that forgets ternary digits rather than just permuting these labels.

Run replay.js for point counts, torsion congruences, the 21-address orbit census and the exact odd-step collapse.
