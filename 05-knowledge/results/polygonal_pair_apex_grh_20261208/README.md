# Polygonal pairs, the 1–3–21–55 clock, and a GRH triangle budget

## A quartic is the surviving part of an exponential census

Shift to k=s−2≥0 and j=n−1≥0. A polygonal cell is exactly

    P(k+2,j+1) = j+1 + k binom(j+1,2).

These are j+1 single sites plus k marked copies of all unordered pairs of sites. A tournament orients each of those unordered pairs once; the count deliberately forgets the choice of direction. For arbitrary positive a,b and diagonal index t=ak+bj, the ordinary generating function, in t starting at 0, is exactly

    G_ab(z)=1/((1−z^a)(1−z^b)^2)
            + z^(a+b)/((1−z^a)^2(1−z^b)^3).

This follows by summing the two monomials in the cell formula. The coefficients are quasipolynomial (period dividing lcm(a,b), with the coefficient at zero included). For coprime a,b their leading term is t^4/(24 a² b³); if g=gcd(a,b)>1 there is zero off g|t and the leading term on the support is multiplied by g. The quartic is due to a joint degree-three term k j² (fixed-column degree two) and one summation dimension. Both parity formulas in the request check exactly, but the leading constants on total-line index differ: 1/192 for s+2n=c and 1/96 for 2s+n=c. The fixed shifts from c to t do not affect the constants.

At a=b=1 and m=t+1 the answer is

    binom(m+1,2)+binom(m+1,4) = sum_{r=1}^4 binom(m,r).

So this is not merely close to Pascal at small m: it is **exactly the part of Pascal that uses nonempty subsets with at most four labels**. An explicit dictionary: for the j+1 term of a cell with n=j+1, choose a 2-subset of [m+1] with right member n+1; for the k-pair term choose two labels from [n], the separator n+1, and one label above it. This accounts bijectively for every 4-subset by its third label. Deleting label m+1 if present turns the former 2-subsets into subsets of sizes 1–2 and the latter 4-subsets into sizes 3–4, without collisions. The full nonempty Pascal line is 2^m−1; the first losses at m=5,6,7,8 are 1,7,29,93. The [OEIS diagonal](https://oeis.org/A055795) has an extra leading zero. The losses 7 and 29 are a precise subset calculation, not a statement of path-count nonexistence.

## What is shared by Fibonacci, triangular numbers, and the paired board

By [Luo Ming's theorem](https://fq.math.ca/Scanned/27-2/ming.pdf), the only positive numbers both Fibonacci and triangular are 1,3,21,55, namely binom(2,2), binom(3,2), binom(7,2), binom(11,2). The [June archive](https://github.com/eliottcassidy2000/math/commit/4dc8d17fbb4fcbeed739df50da81895b7c1b3a92) already tracked these as a prefix of the 2×6 Burnside census and of T_(4n−2) after adjoining 1. The Burnside action is the regular Klein four group V4 on each of three four-site packets. Its k-subset orbit count is (binom(12,k)+3[2|k]binom(6,k/2))/4, since the three nonidentity actions each consist of six 2-cycles. At k=0,1,2,3,4 it gives 1,3,21,55,135. The last term is the check against identifying the whole sequences. In the triangular continuation the next term is instead 105.

There is a pair-level explanation that holds with r packets, not just three. Within each packet, a pair orbit is labeled by one of the three nonzero differences in V4. Between each pair of distinct packets there are four orbits, with arbitrary difference in V4 and trivial stabilizer. Thus the number of pair orbits is

    3r+4 binom(r,2) = binom(2r+1,2).

For an explicit bijection with the comparisons on 2r+1 tournament sites, give packet i two sites and add one common distinguished site. Put its three internal difference orbits onto the three edges of that triangle (choose a fixed labeling of the nonzero differences). Between two packets put the four difference orbits on the four cross comparisons, using the two binary coordinates of the difference as the two endpoint selections. This identifies pair positions and permits any subsequent orientation; it does not induce an orientation from an unordered pair orbit. At r=3 the split is 9 shorter orbits plus 12 free ones; r=5 gives 55 by the same mechanism. Moreover the three nontrivial characters on V4 supply three binary cuts: the nonzero difference of a pair lies in the kernel of exactly one. This ties the short orbit label to exactly one cut that fails to separate it.

## A literal tournament encoding of the prime pair weight

Take the [previous rooted-tree criterion](../grh_rooted_tree_deficit_20261208/README.md). Let every prime item i have nonnegative smoothed weight w_i and unit residue label r_i. For g residue classes write W_a=sum_(r_i=a) w_i and M=sum_a W_a. Put

    T = sum_(i<j, r_i≠r_j) w_i w_j.

This is the weight of pairs in different residue classes. Its sharp elementary cap is T_max=(1−1/g)M²/2, because T=(M²−sum W_a²)/2. In particular

    T_max−T = (1/2) sum_a (W_a−M/g)².

To read T as a literal tournament statistic, orient item pairs in increasing item order. For each chosen binary cut of residue labels add an apex and its complementary apex. The apex beats exactly those items whose label has bit 1 (and the complementary apex reads the other bit). For a marked triangle with one apex and two items, its directed-cycle indicators sum to 1 across the apex pair exactly if the two labels are separated. Give that triangle the item-pair weight w_i w_j times the cut weight. Arcs among the apices may be arbitrary. Taking the g singleton cuts, each weighted 1/2, counts each different-label pair exactly once, and equal-label pairs not at all.

**Sharp number of paired apex tests in this architecture.** For g≥2, the minimum number of positively weighted binary cuts whose total separation is exactly 1 on every different-label pair is either g−1 or g. It is g−1 **iff** a real Hadamard matrix of order g exists.

Proof: with cuts of weights α_l and signs ε_il, give residue i the row vector (√α_l ε_il)_l. Its norm squared is W=sum α_l, and every distinct pair has inner product W−2. The Gram matrix is 2I+(W−2)J, so its rank is at least g−1. With exactly g−1 cuts its constant eigenvalue must be zero; hence its columns are balanced, mutually orthogonal, and each squared norm is 2. This forces α_l=2/g for every cut. Appending a constant +1 column to the sign matrix gives a Hadamard matrix. Conversely normalize any Hadamard matrix to have a constant first column and use its remaining g−1 cuts with weights 2/g. The g singleton construction proves the upper bound even without a Hadamard matrix. This is a characterization of exact pair-weight counting in the specified architecture, not a lower bound for arbitrary ways of estimating the energy. A nonorthogonal set of g−1 independent centered probes can still control the norm up to fixed constants without exactly counting every pair.

When the Hadamard construction is used, write d_l=sum_i ε_(r_i),l w_i. The exact deficit is ∑_l d_l²/(2g). For g a power of two the cuts are Walsh characters; for g=4 they are literally the three Klein-four cuts from the marble analysis above. The same pair counting projects onto a small signed balance vector, without compressing away a needed direction.

## What has and has not been bounded

For the actual prime weights, Dirichlet GRH gives T_max−T=O_(q,ε)(X^(1+ε)) for every fixed modulus q; in the opposite direction this estimate for all q together with the principal estimate M−X/2=O_ε(X^(1/2+ε)) gives GRH by the earlier tree/Mellin criterion. Prime powers may be omitted at O(√X) cost on the single-residue weights. The elementary cap proves one side exactly, and the classical fixed-modulus prime number theorem gives only a much weaker X² times an arbitrary negative power of log X for the deficit. To obtain the square-root gain independently, one must lower-bound the marked cyclic-triangle weight to within O(X^(1+ε)) of its cap. Neither the quartic shell identity nor positive triangle weights force this: equal total mass concentrated in one residue gives T=0 with the same board construction. The [independently verified Dirichlet GRH proof](https://math.mit.edu/~drew/shortgrh/) supplies the bound, but this is not a replacement for its arithmetic step.

[Replay](replay.js) checks 1,200 diagonal cases, both parity formulas, and the literal weighted-cycle census with singleton and Walsh cuts.
