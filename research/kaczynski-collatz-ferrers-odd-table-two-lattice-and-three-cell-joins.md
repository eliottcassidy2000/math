# Odd-table Collatz receipts as a weighted Ferrers product board, and sharp two/three-cell join geometry

This extends [the signed multiplication-table overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-signed-table-overlap-and-return-quotient-spectrum.md), [the joint mod-5/mod-9 ledger and endpoint aliases](https://github.com/eliottcassidy2000/math/blob/2db045ee3315308038d54360b87ddb42a11b1117/research/weil-collatz-joint-mod-five-nine-reset-ledger-and-endpoint-alias.md), and the current marked integral comparison effort. Use the shortcut T_s(x)=x/2 on even x and (3x+s)/2 on odd x for s=±1. The statements concern actual legal congruence cylinders and genuine joins of separate starts, not termination of every orbit.

## A rank-one odd-table board stores the whole carry

Fix t shortcut steps, o odd and e=t-o even. For a binary parity word write 0<=j_0<...<j_(o-1)<t for its odd positions. Then
    T_w(x) = (3^o x+s B_w)/2^t,
    B_w = sum_i 3^(o-1-i) 2^j_i.
Let z_i=j_i-i count the zeros before odd i. The weakly increasing sequence 0<=z_0<=...<=z_(o-1)<=e is a Ferrers diagram in an o-by-e rectangle (reverse row order if using ordinary partitions). Compared with all odds first, its carry is
    B_w=(3^o-2^o)+sum_i sum_(0<=h<z_i) 3^(o-1-i) 2^(i+h).
Therefore the entire carry is a weighted Ferrers area on the outer-product board with row labels 3^(o-1-i)2^i and column labels 2^h. **At every odd modulus M this is literally a subboard of the multiplication table mod M**, with repeated row/column labels retained as named positions; its carry mod M is the sum over the marked ideal. The integer weight and its quotient on division by M are the same area before wrapping. Comparing adjacent parity swaps changes exactly one cell, not a recomputed endpoint. No generic mod-M alias can be declared a join unless the indicated integral condition below holds.

Each word is legal on a unique residue class mod 2^t, given by 3^o x+s B_w≡0 mod 2^t. Sufficiency follows backward from the final integrality: write the carry recursion, at the first step the numerator forces the stipulated parity mod 2 (suffix carry terms are even), then divide the condition by2 and apply induction to the suffix. Equivalently every positive residue follows its unique shortcut parity word; the affine formula is integral only on that cylinder. Large positive representatives realize either sign without leaving positive magnitudes.

## Two lattice comparisons in one frame

For each word keep the integer matrix
    A_w=[[3^o,s B_w],[0,2^t]].
Among words of equal t,o, the column lattices in the SAME Z² frame agree iff 3^o divides ΔB; their intersection has index 3^(o-min(o,v_3(ΔB))) in each. The row lattices agree iff 2^t divides ΔB, with intersection index 2^(t-min(t,v_2(ΔB))) in each. Indeed in the column comparison the second-column multiples must agree in their lower coordinate, requiring the common multiplier times ΔB divisible by3^o. The row calculation is the transpose counterpart. The two comparisons are forward and reverse marked residues in one affine frame, not split scalar eigenvalues.

Column equality is also exactly the existence of a **genuine integer join**: solve 3^o(x-y)=s(B_w'-B_w), then choose x in its dyadic cylinder. The same integral output forces y into the second cylinder, and x,y may be taken positive and arbitrarily large. Row equality, by uniqueness of the forward cylinder, forces the two words identical. The raw bound 3^o-2^o<=B_w<=2^e(3^o-2^o)<2^t3^o also lets the two lattice residues reconstruct the integer carry directly by CRT. For a single adjacent pair swap in odd row i at position J, ΔB=±2^J 3^(o-1-i); the row intersection index is 2^(t-J) and the column index 3^(i+1). Thus a one-cell comparison NEVER gives a genuine join.

## Sharp smallest join moves

Distance in this Ferrers graph is the sum |z_i-z'_i| (number of cells in the symmetric difference). If only one odd position i is moved by k>0 slots, the carry difference is ±3^(o-1-i)2^J(2^k-1), where J is its smaller position. A genuine join therefore requires ord_(3^(i+1))(2)|k. By the elementary factorization/lifting of 2^(2r)-1 the exact first positive length is **2·3^i**. For an additional odd modulus M coprime to3, equality of the affine carries mod M also requires ord_M(2)|k, so the least combined length is lcm(2·3^i,ord_M(2)). All statements are conditional on the available neighboring space for the slide.

Distance-two joins are precisely a slide of the first odd (i=0) by two slots. Two distinct changed rows each with one cell have different 3-adic valuations, so the smaller cannot cancel. If a single row moves two, its first permissible length is 2·3^i, giving exactly i=0. This is the actual 100 versus 001 local join with starts separated by 1, followed by a common suffix.

Distance-three joins have the following complete classification. One row moving three slots gives v3(2³-1)=0 and cannot join. Three single-row changes have distinct modulo-3 leading valuations and cannot join. Hence there must be a row moving two slots and a row moving one; the later changed odd index k must be the two-slot row, and the earlier index must be k-1. Otherwise the smallest 3-adic valuation is uncancelled. Write I for the smaller position of odd k-1, J for the smaller position of odd k, and ε,ε' for the directions of their moves. Then
    ΔB = 3^(o-k) (ε 2^I + ε' 2^J).
The join condition is exactly:
- opposite signs: J-I divisible by 2·3^(k-1);
- same signs: J-I congruent to 3^(k-1) modulo 2·3^(k-1).

Indeed 2 has order 2·3^(k-1) modulo 3^k and its half-period is -1. The directed Ferrers constraints that the two resulting odd orders be strictly increasing are retained. The same-sign least separation 3^(k-1) is attained: take the first k-1 odd positions fixed before I=k-1, then J=I+3^(k-1); shift those two odds right by one and two and leave sufficient trailing zeros. This gives legal cylinders and a genuine join by the column test. Thus three cells can replace the exponentially expensive single-row slide deep in the odd history, but only by paying an exponentially large separation in elapsed time. This is an exact area-versus-span tradeoff, not an assertion that a prescribed source has these words.

## Bounded normalized height with growing lattice defects

For a single adjacent swap with common prefix of a even steps and common suffix of b odd and h even steps, ΔB=2^a3^b and total time t=a+b+h+2. The normalized real translation difference of the two affine maps is 3^b/2^(b+h+2). Choose h>=ceil(b log₂(3/2)) to keep it <=1/4, uniformly in a,b. Both local exponents of the *difference carry* can thus grow without the same normalized height cost, in actual legal word cylinders. The column comparison still detects a missing factor 3 relative to the genuine join threshold; this is an exact model of why a bounded real defect is not the same as a common physical orbit. Multiplicity of the difference and whole lattice index have been distinguished.

This is a marked weighted product table and exact integral lattice comparison. It supplies new explicit join constructions and obstructions, but does not give universal descent or solve absolute shtuka.
