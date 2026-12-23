# E8 root transport of the integral ten-plane Fano bank: the nonsplit 2.A9 and PΓL2(8)

2026-12-23. This independently obtains a short Fano/octonion version of the rank-eight integral uniform bank, in agreement with the concurrent [E8 ten-bank result](https://github.com/eliottcassidy2000/math/commit/90c9350c8b9c14748a993ba9a14ddda4dcf2e928). The new result is the internal slope-generated group and its actual root stabilizer. This is NOT the full ten-plane name group acting on the rank-sixteen ambient lattice.

## Explicit E8 realization

Let e_i, i=0..7, be the standard iterated Cayley-Dickson basis, e_0=1. Use the recursion (a,b)(c,d)=(ac−conj(d)b, da+b conj(c)). The seven imaginary left multiplication matrices L_i satisfy L_i²=−I and L_iL_j+L_jL_i=0 for i≠j; these identities follow from alternativity or directly from their signed permutation entries.

Take Fano lines

    123,145,167,246,257,347,356

(the seven two-dimensional binary subspace triples, labels 1..7). Put X_l=Σ_{i∈l}L_i and T_l=(I+X_l)/2. Directly X_l²=−3I and X_lX_m+X_mX_l=−2I for l≠m since the lines meet at one letter. Thus

    T_l²−T_l+I=0,
    T_l T_m + T_m T_l = T_l+T_m−I,
    (T_l−T_m)²=−I.

They are orthogonal matrices of order six, and T_l−T_m is orthogonal as well because X's are skew. On the integral lattice below all relevant pair differences are invertible: T_l inverse I−T_l, T_l−I inverse −T_l, and T_l−T_m inverse its negative. The graphs of 0,I,T_l and the vertical plane form ten complementary rank-eight lattices. Every four-card is equianharmonic: the ratio of any two distinct nonzero slopes solves f=x²−x+1; for a triple of finite slopes translate A to 0 and divide by A if nonzero, then use (B−I)^(-1)(C−I)+(C−I)^(-1)(B−I)=I from the pair relation. For four finite slopes in the chart sending A,B to the axes, let X=B−A,Y=C−A,Z=D−A. Their quadratic difference relation gives Y(Y−X)^(-1)=XY^(-1), Z(Z−X)^(-1)=XZ^(-1); the resulting cross-ratio YZ^(-1) is equianharmonic. This yields the actual all-card property. The binary sharp capacity at n=8 proves global maximality.

For an explicit common lattice use L=(1/2)D8^+, with basis

    b0 = (e0+e1+...+e7)/4,
    bi = (ei+e7)/2 for i=1..6,
    b7 = e7.

Its covolume is 1/256; twice this lattice is D8 plus the coset (1/2,...,1/2), the standard E8 lattice. For each of 56 columns T_l b_j verify the named coordinates are integers via

    c0=4v0, ci=2(vi−v0), c7=v7+5v0−sum_{i=1}^6 vi.

The maximum absolute matrix entry and maximum entry of every pair difference in this basis are both 3. Thus this is a single explicit integral height-three basis, not merely an existence argument using all monomials.

## New exact transport group

Let G=<T_l> on E8. Each T_l permutes its 240 norm-two roots (112 integer roots ±ei±ej and 128 half-coordinate roots with an even number of minus signs). Acting on this actual root shell, G is transitive and has order

    240 · 126 · 12 = 362880.

More precisely it is a nonsplit double cover 2.A9. A direct reproducible simultaneous permutation calculation establishes this without a group-name assumption: for the seven slopes in the line order above, pair each root permutation with the 3-cycle (0 1 i) on nine symbols, i=2..8. The group of paired permutations on the disjoint union of 240 roots and nine names still has order 362880, with projection onto the root group a bijection. Its projection to the nine names is A9 since these 3-cycles generate A9. Therefore G→A9 has kernel of size two. The matrix −I is in the kernel since each T_l³=−I and each 3-cycle cubes to 1. Non-splitting is directly visible: T_l T_m projects to a double transposition, but (T_l T_m)²=−I, because its inverse is −T_l T_m by the pair relation. Both lifts have order four.

The root stabilizer has order 1512. Its projection to A9 is injective (−I does not fix a root) and is EXACTLY the semilinear projective line group PΓL2(8) after interchanging name labels 7 and 8. In particular the 120 antipodal root pairs are a literal coset space A9/PΓL2(8). This is not merely a comparison of cardinalities and not the same as the full ten-name group 2.A10 of the ambient complementary-plane configuration.

## Exact group replay and root stabilizer certificate

Use root vectors scaled by two, ordered as follows: first for 0≤i<j≤7 enumerate a,b in (-2,+2) in nested order; place them in coordinates i,j and zeros elsewhere. Then for sign mask 0..255 with even parity enumerate vectors (±1)^8, bit i=1 meaning negative. Index 0 is (-2,-2,0,...,0). Generate the seven permutations by multiplying T_l on these 240 vectors.

Simultaneous stabilizer-chain base is root indices

    [0,1,4,8,12,16,20,24]

followed by all nine name indices. The eight chosen root vectors are independent, so they alone are a faithful base for the root matrices. Use elementary Schreier sifting:

    SGS = initial 7 paired generators
    repeat:
      for each base position i, select SGS fixing earlier positions
      BFS its orbit at base[i], with transport representatives r_v
      for each i, each orbit point v, each selected generator g:
        a = inverse(r_(g v)) g r_v
        sift a through later levels using their orbit transports
        if a maps a later base point outside its current orbit:
          append residual a to SGS; restart
      if all residuals identity: stop

Run both on the root permutations alone and on the paired permutations. Both terminate after six chain rebuilds with 12 strong generators, orbit sizes [240,126,12,1,1,1,1,1] (the paired action has nine further ones). Therefore the asserted order and injective projection are exact. This is a standard finite stabilizer-chain computation; no abstract group recognition is used.

The paired strong generators that fix root0 project to these five permutations of the nine names, written as images of 0..8:

    [7,3,1,2,4,0,6,5,8]
    [6,4,1,3,2,0,5,7,8]
    [3,4,0,2,7,5,6,1,8]
    [0,5,8,3,2,7,6,1,4]
    [0,6,2,4,8,1,5,7,3]

In F8=F2[x]/(x³+x+1) use bit labels 0..7 for field elements, 8 for infinity. Enumerate every nonzero-determinant 2x2 matrix (a,b;c,d) over F8 and evaluate x↦(ax+b)/(cx+d), then compose with Frobenius powers 0,1,2. Distinct permutations number 1512. Conjugating the five displayed generators by the transposition (7 8) gives permutations belonging to precisely this list. Since the root stabilizer has order 1512, containment implies equality. This is an independent explicit projective-line identification.

## Historical dictionary

- [THM-868 E8 tournament score lattice](https://github.com/eliottcassidy2000/math/blob/f03e80d5bbefc278f0216a9c3b208c7aa0909ac9/01-canon/theorems/THM-868-e8-bridge-score-lattice.md) identifies 70 score-realizable half roots. The new slope group is transitive on all 240, hence mixes that 70-subset with its complement rather than preserving the score mark.
- [December 15/112/113 root atlas](https://github.com/eliottcassidy2000/math/blob/f03e80d5bbefc278f0216a9c3b208c7aa0909ac9/05-knowledge/results/triple_15_112_113_20261201/ROOTS.md) records a 240-perimeter axis-marked split; the new root stabilizer is a complete homogeneous action, not evidence that the marked split is intrinsic.
- [S31an octonion Fano synthesis](https://github.com/eliottcassidy2000/math/blob/f03e80d5bbefc278f0216a9c3b208c7aa0909ac9/04-computation/lrc_octonion_g2_fano_associator_kps.py) has a literal Fano incidence carrier here: the line sum matrices produce the required Gram. These T_l are left multipliers, not asserted to be octonion algebra automorphisms.
- In the preceding [binary nine-plane A9 geometry](https://github.com/eliottcassidy2000/math/commit/a607fdde0bc58cc1e90497cf76b114721e38b346), A9 acts on nine plane labels, whereas the E8 slope-generated group acts on 240 roots over a common lattice. The rank-eight bank provides a genuine integral relation to the alternating-group clock. The peer's sharply 3-transitive PGL2(7) cover and the new PΓL2(8) stabilizer have different degrees and distinct underlying geometric markings.

No open conjecture or arithmetic shtuka existence is implied.
