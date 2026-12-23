# Exact Hamiltonian-path extremal bands for one-mark strong tournaments

Cycle 32/223, 000017 (index of encryption/complexity; cryptographic methods excluded). Independent Chan–Pak subfamily theorem. Let the unmarked m vertices form total order 1->...->m, and add z with bit w_i=1 iff z->i. Strong iff w_1=1,w_m=0. Let a=#ones,b=#zeros, a+b=m.

## Formula and ordering
The path count is
 H(w)=2+#adjacent 01 pairs+sum_{j<i, w_j=1,w_i=0} 2^(i-j-1).
Proof: paths before and after z have increasing labels. If z is first or last there is exactly one path each. If both sides nonempty, let i=max before and j=min after, requiring w_i=0,w_j=1. If i<j, j=i+1 (otherwise a label cannot be placed), accounting for adjacent 01 pairs. If i>j, middle labels can independently go before or after; 2^(i-j-1) choices. This is an exact weighted inversion board.

Any interior adjacent swap 01->10 strictly raises H with fixed a,b. If the swap positions are i,i+1 and neighboring bits A,B, its increase is
 sum_{j<i,w_j=1}2^(i-j-1) + sum_{l>i+1,w_l=0}2^(l-i-2) +1[A=0]+1[B=1].
The own inversion adds 1, canceled by loss of the central 01; the two sums price earlier/later pair changes. First and last marks guarantee both sums positive. Thus H is strictly increasing along the ordinary binary inversion poset, no comparison of individual Hamiltonian paths required.

For fixed a,b>=2:
 H_min=2^(m-2)+2^(a-1)+2^(b-1)+1, unique minimal word 1 0^(b-1) 1^(a-1) 0.
 H_max=(2^a-1)(2^b-1)+2, unique maximal word 1^a 0^b.
For a=1 or b=1 the single word has H=2^(m-1)+1. At fixed a,b>=2 the unique second-maximal word is 1^(a-1) 0 1 0^(b-1), with exact deficit 2^(a-1)+2^(b-1)-2, by the adjacent swap formula and sorting poset. These are labeled contact words; no claim of distinct isomorphism classes.

Consequently for m>=4 the global minimum is 2^(m-2)+2^(floor(m/2)-1)+2^(ceil(m/2)-1)+1, and maximum 2^m-2^floor(m/2)-2^ceil(m/2)+3. Both choose balanced a,b, by convexity of powers; the extreme a=1 case ties the minimum at m=4 only. At m=2,3 the counts are 3,5 respectively.

## Exact upper gap (odd/even split)
For even m=2r>=6, the next-largest global count is H_max-2^(r-1), attained at sorted word of shore sizes r-1,r+1 (or swapped). A balanced nonsorted word loses at least 2^r-2, strictly larger. Every more imbalanced sorted word loses more by convexity.
For odd m=2r+1>=5 it is H_max-(3*2^(r-1)-2), attained by the single boundary-swap below one of the two balanced words. Next sorted shore sizes lose 3*2^(r-1), two more. This proves exponentially growing top gaps for every fixed order in this construction.

Since 2^(m-2)<H<2^m for strong one-mark charts with m>=2, each attainable odd q>1 can use at most TWO neighboring unmarked sizes m=ceil(log2 q), ceil(log2 q)+1 (the q=3 case has m=2). Hence 7,21 fail in this subfamily: at m4 H∈{9,11}; m5 H∈{15,17,19,23}; lower/upper bounds exclude all other candidate m. The global Chan–Pak question is not reduced to this class.

## Exact replay and archive joins
Enumerated every strong contact word m=2..13 (4095 words). Extremal formula verified for fixed a,b and global bounds; direct m4,5 sets above. Counts of distinct H at m6,7,8,9,10,11,12,13 are 9,14,31,57,116,211,435,846.
- [November one-vertex deletion and flip increments](https://github.com/eliottcassidy2000/math/commit/1abbd516bee088e795ad55b1b735d0a8fc286f40): increment obstruction general; here moving one adjacent contact in a named chart has exact strictly positive tariff.
- [July primitive staircase harmonic law](https://github.com/eliottcassidy2000/math/commit/cacc87070e8d20b0f82a0e0bc75ce85a5d18ff7f): the weighted staircase is a genuinely discrete budget not only a diagram.
- [November Chan–Pak dyadic gluing](https://github.com/eliottcassidy2000/math/commit/42339323589d249ade7c186ea0aef7d2fbd93834): fixed-root dyadic inverse obstructions are complemented by the exact inversion-order upper gap.
- Peer laminar triangle parity no-sharing budget: an adjacent change alters whole earlier/later contacts even though all fixed spine arcs remain unchanged.
