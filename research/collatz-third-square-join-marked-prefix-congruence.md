# Third fresh square join: the exact ternary prefix guard has seven addresses

This is a compiler improvement for the fixed winning pair, not an extension of the [63-step exclusion](https://github.com/eliottcassidy2000/math/blob/fd458d4fd23e6e8bdf5f571fe68ee4f1876d7d7f/research/heraclitus_collatz_third_square_join_exclusion_63_full_ternary_phase.md) by itself. The earlier [census](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md) used a generic ternary square test at internal nodes and recovered the marked Pell phase only at terminal tapes.

## Exact projection to the prefix

By the six-class Pell isometry in the 63-step proof, the entire image of v² modulo 3^s is the inverse image, under reduction to 3^min(s,3), of the seven residues
`
    1, 4, 9, 10, 13, 19, 22 mod 27.
`
In fact the mod-9 unit classes 1 and 4 extend freely, and the nonunit class is exactly 9 mod 27 with unrestricted higher digits. This is a statement about the ternary image alone; we have not combined it with the dyadic and global marked phases.

For a landing j, let g=v₃(A), D=2^j, A=3^g, and reverse prefix state (a,c,H)=(A·2^ℓ,c,3^h), so its rival value is (aB+Dc)/(DH). The marked constraint is PB=8·3^20 v²+K with P=14755320499, K=92064214136. Put M=3^min(h,g+23). Ternary integrality at this prefix is possible for some Pell exponent **if and only if**
`
 c mod M belongs to {−a D⁻¹ P⁻¹ (8·3^20 x+K) mod M : x in the seven-element set}.
`
Proof: a(8·3^20 v²+K)+DPc vanishes modulo 3^h. Its coefficient of v² has valuation g+20. Up to three residual digits are prescribed by the seven-address image. When more digits are prescribed, every lift of a passing residue occurs, by the same six-class isometry. At smaller h simply reduce the seven alternatives. The inverses are units. Precompute at (j,ℓ,h), deduplicate if desired, and the verifier is one modular reduction and at most seven comparisons. No high-precision inverse or orbit on the interior of the search tree is required. Exact ternary phase reconstruction is still useful for the prime tests at terminals.

## A sharp limitation of this particular pruning mechanism

Once h≥g+23, **no suffix can ever fail this ternary-only test** if the prefix passed it. Now M is fixed. On either edge a doubles and c becomes 2c or 2c−3^h, both giving 2c modulo M. Thus the marked target and achieved residue double together. Every suffix has at least one ternary lift, although different suffixes may require different exponents; none is thereby a genuine square join. A search that wants further pruning beyond that level needs height, dyadic constraints or linked prime phases, not more digits of the independent ternary test.

A quick finite check: the sizes of the ternary images through depths 1,…,9 are 2, 3, 7, 21, 63, 189, 567, 1701, 5103. The exact image theorem, rather than the finite check, justifies using the table at all depths.

Archive transfers: the [Project 04 atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/eb81a171f4e1b49de55b366b112c59f5463b3092/translations/absolute-shtuka/project04-ground-denominator-smith-profile.md) suggests separating a maximal loss from the full lift profile; the [fixed tape elliptic obstruction](https://github.com/eliottcassidy2000/math/blob/0f07ee8a417397712bf9e653c181a0596f0f1f89/research/collatz-third-raw-square-join-fixed-tapes-elliptic-finiteness.md) separates bounds on words from the surviving global curve; the [named-prefix wheel sieve](https://github.com/eliottcassidy2000/math/blob/04cbc284f28a78fe8f00fede9391d5395c8017be/research/gilbreath-3617-pin-prefix-holes-excludes-31-through-33.md) suggests an exact address list rather than a count. These are analogies, not reductions.

## Hardwiring the already marked phase reduces seven addresses to one

The four exponent classes modulo P−1 listed in the 61-step proof are 1,4,1,4 modulo 6, and v₃(P−1)=1. Therefore only the unit pair r=1,4 remains: **v²≡4 mod 9**, with every higher ternary digit free. The dyadic exponent modulus is 2^17 and so shares only parity with the ternary class modulus 6·3^j. Both parities are represented in the marked dyadic classes. The P−1 condition shares only 6 with the ternary class modulus, and there is a compatible choice at each parity. Hence this is the exact ternary projection even after imposing those two preliminary marked phase banks. It does not incorporate any of the later small-prime vetoes.

Replace g+23 by g+22 and the seven-element set by x=4. The prefix test is now one congruence, and the inverse tree cannot receive further pruning from these three projected phase conditions after h reaches g+22. The terminal tests need the actual exponent constraints rather than the projection, because they share larger gcds with the small-prime periods.
