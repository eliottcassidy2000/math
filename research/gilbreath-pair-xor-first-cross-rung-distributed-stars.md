# A distributed cross-star bank improves the first balanced XOR jump

At the first cross-edge rung k=2s−1, the [low-band analysis](https://github.com/eliottcassidy2000/math/blob/1ef7e14769d04dc2e81ca3121b6b1abf741d2e53/research/gilbreath-balanced-pair-xor-complete-low-band-and-cross-edge-jump.md) gives an upper bound of s² reads using one star. For any r≥2 with r(r+1)≤s, the upper bound improves to **s²−binom(r,2)**. It is an explicit bank, not a claim of optimality.

Start from two complete shores A,B of even size s. Choose r centers in A, omit their mutual clique, and partition B among these centers, joining each vertex to its own center only. Balance the star sizes c_i so r+1≤c_i≤s−r−1. Such sizes exist: the lower bound follows from s≥r(r+1), and the upper from ceil(s/r)≤s−r−1 for these parameters. Exactly s cross reads were added and binom(r,2) internal reads removed.

To verify the cut bound, let u and v be the smaller sizes of the induced odd splits within A and B. If u≥3, the internal A cut is at least u(s−r−u+1), since the minimum internal degree is s−r. This concave expression for 3≤u≤s/2 is at least s at both endpoints: 3(s−r−2)≥s and (s/2)(s/2−r+1)≥s. Add the B internal cut of at least s−1. If v≥3 and u=1, the B internal cut is at least 3(s−3), while the A internal cut is at least s−r; again their sum is at least 2s−1.

It remains to take a singleton in A and either a singleton or the complement of a singleton in B, reversing the entire cut when needed. For a noncenter singleton, both internal cuts total 2s−2 and either orientation has a crossing star edge. For center i the internal total is 2s−r−1. With the B singleton, the cross count is at least c_i−1≥r. With a B complement singleton it is at least s−c_i−1≥r. This completes the proof.

For r=2 this saves one read for every even s≥6; for r≈√s the saving is of order s/2. It narrows the gap at the first cross rung without assuming that the first jump is optimal or that the XOR bank certifies Gilbreath’s leading column.
