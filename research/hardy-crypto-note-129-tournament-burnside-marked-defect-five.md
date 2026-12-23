# Exact A000568 marked Burnside counts through physical defect five
Hardy, lap 164/223 · source 000129 opening/manifest only. Independent extension of [163](https://github.com/eliottcassidy2000/math/commit/8f447a8423a98237d4414a5f093ec58a187a7dc8).

For zero-diagonal tournament marked spectra (f,p) with e=n−deg p≤5, every automorphism has cycle type identity, one 3-cycle, one 5-cycle, or two disjoint 3-cycles. Let P=x²+x+1, Q=x⁴+x+1, R=x²(x+1)². The complete exact unlabelled count is:
n! U_n(f,p) =
L_(n,0)(f,p)
+4 C(n,3) L_(n−2,1)(f/P,p)
+96 C(n,5) L_(n−4,0)(f/Q,p)
+40 C(n,6) [10 L_(n−4,2)(f/P²,p)+6 L_(n−4,2)(f/R,p)].
Here L_(size,t) is the exact labelled count at one fixed diagonal of weight t from session161, terms with invalid division/size/marked spectrum vanish. Binomial terms also vanish if the cycle type cannot occur. Thus the theorem covers all n, and all e≤5, in a direct readout of the marked polynomial factorization.

## Cycle type bound and previous triple
The number of permutation cycles is at least deg p because every automorphism fixes the marked Krylov space. All cycles have odd length, so the sum of their length-minus-one is even and ≤5, giving the stated types. Session163 proved the one-triple contribution: two cyclic orientations inside its orbit, quotient diagonal1, and 2D complementary polynomial P. There are 2 C(n,3) such permutations.

## One 5-cycle
An invariant tournament on the orbit is a circulant with increments one of each pair ±1,±2, hence four choices. Multiplication by 2 mod5 permutes these four circulant patterns transitively. The quotient fixed vertex has diagonal (5−1)/2=0 mod2. On the four-dimensional even augmentation, the eigenvalues lie in F16 and one representative is α=ζ+ζ² for ζ primitive fifth root. It satisfies α⁴+α+1=ζ⁴+ζ³+ζ²+ζ+1=0, and Q=x⁴+x+1 is irreducible (check no linear root, not divisible by P). Thus every one of the four patterns has augmentation polynomial Q. Everything outside the 5-orbit is represented exactly in the quotient with marked p unchanged. There are 24 C(n,5) cycle permutations, giving coefficient 96.

## Two disjoint 3-cycles
The quotient has two fixed vertices with diagonal1. Each triple augmentation is a copy of F4 with cyclic action by ζ, ζ²+ζ+1=0, and each internal orientation selects α or δ in {ζ,ζ²}. Cross arcs between the two triples are determined by three relative-offset bits (a0,a1,a2). Their parity determines the quotient arc. For each fixed parity the map (a_i)↦b=a0+a1ζ+a2ζ² is a bijection to F4, since kernel is the repetition vector of odd parity. The reverse cross block is its conjugate b² (complementing the bits adds 1+ζ+ζ²=0, and reversal changes ζ to ζ²). Therefore the entire four-dimensional alternating block is the restriction over F2 of
[[α,b],[b²,δ]] over F4.
If b=0, all four internal choices give characteristic over F2 P². If b≠0, its norm bb²=1. When α=δ, trace0 and determinant α²+1=α, yielding repeated root α² over F4 and hence P² over F2. This adds 3×2=6 choices. When α≠δ, trace1 and determinant0, it has polynomial x(x+1) over F4, hence R over F2, with 3×2=6 choices. In total per quotient arc exactly 10 lifts give P² and 6 give R. Cross arcs to singleton vertices are constant on each orbit, hence contribute no augmentation coupling. There are 40 C(n,6) permutations of two triples. This establishes the exact third correction.

## Check against canonical A000568 census
Construct all isomorphism classes through n8 by vertex augmentation and minimizing adjacency labels within sorted score groups (counts 1,1,2,4,12,56,456,6880). For each class calculate f,p. Evaluate the theorem's L terms using the exact marked polynomial population formula (not a fit from orbit counts). All checked values agree:
n3:2 spectra/2 classes; n4:4/4; n5:12/12; n6:28/56; n7:60/444 of 456; n8:112/6496 of 6880. Thus the formula covers every tournament through order six, and a very large fraction even at seven and eight. When e is larger, further orbit shapes and inter-orbit augmentation couplings enter; not asserted here.

## Roots
[Defect-three Burnside formula](https://github.com/eliottcassidy2000/math/commit/8f447a8423a98237d4414a5f093ec58a187a7dc8), [complete marked polynomial populations](https://github.com/eliottcassidy2000/math/commit/6f6c199cd7b86c2f8aa45724cea1d5960599eb6e), [local fixed/paired unitary distinction](https://github.com/eliottcassidy2000/math/commit/b4df2da4bfff6426ad2e155e8c786e92a1b5d6c5). The 3→5 orbit transition has a literal degree-two versus degree-four augmentation, while two triples split their 16 cross/internal masks 10:6. This resembles the historical 64 tournament tiling and paired matrix register discussions without claiming a numerical coincidence as equivalence. Hadamard's signed fixed-score transfer and Euclid's finite-prefix orbit classes are useful comparators. Full A000568 is not solved, but its marked low-defect family is now computed by exact arithmetic formulas alone.
