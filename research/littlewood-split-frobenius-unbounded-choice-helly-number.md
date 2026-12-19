# Choosing commuting split Frobenius lifts has no finite Helly number

For every k ≥ 3, there is one finite free split congruence order of rank k(k+1)/2 and k marked primes such that **every proper subcollection** of marked primes admits commuting lifts on that full order, but the whole collection does not. This extends the [five-coordinate obstruction for three primes](https://github.com/eliottcassidy2000/math/blob/9e35239fee422316603b6c6b95cfa0f1a7f11efc/research/split-frobenius-pairwise-compatible-no-triple-five-coordinates.md); we do not optimize rank.

## The selector model

Let X consist of the binary k-bit words of weight 1 or 2. Choose distinct primes p_1,…,p_k. In R ⊆ Z^X impose at p_i just the congruences identifying all entries in each of the two shores x_i=0 and x_i=1. This is a unital order of full rank, containing (∏ p_i) Z^X. At unmarked primes the identity lifts Frobenius.

On the split generic algebra, a lift is precomposition by a map f:X→X. At p_i it must choose one representative per i-shore and preserve *all* the shore partitions. For completeness, the image of x stays in its i-shore by testing arbitrary residue values on the two shores. The congruence mod p_i R then forces the map to be constant within each i-shore: x_j^p and x_l^p agree mod p² when x_j≡x_l mod p, but any two distinct source coordinates can be distinguished mod p² by adding a multiple of p on one coordinate (with CRT to keep the other prime congruences). Preservation of every other partition follows by testing its two residue values independently. These conditions also suffice: at p_i the difference is coordinatewise divisible by p_i, and the divided vector has constant residues within each shore by the same mod-p_i² power congruence; all other tests survive division by p_i.

Every pair of bit positions has all four joint patterns in X. Thus preserving shore j≠i forces the two representatives of an i-lift to have the **same j-bit** (use two inputs on the same j-shore but opposite i-shores). In other words an i-lift is precisely the choice of a full coordinate edge {v,v⊕e_i} in X, returning the endpoint with the input's i-bit. These coordinate edges are the same marked directions as for the elementary binary cube.

## Exact joint choice test

A set S of directions admits simultaneous commuting lifts iff some v ∈ X has its entire S-star in X. In one direction, commuting idempotents have a common fixed point, obtained by applying their product to any x. Each lift at that point therefore uses the coordinate edge through it. Conversely, choose every edge through v. For i≠j each j-selector sets bit i to v_i; hence both orders of composition of the two selectors are constant at v.

Now the weight-one word e_i has every neighbor except the one in direction i. The weight-two word e_i⊕e_j has only its two lowering neighbors; since k≥3, it too is missing a direction. Thus for every proper S we use e_i with i outside S, whereas no point supports the full star. This proves the theorem. The rank is k+binom(k,2), the triangular number T_k; here the equality is structural, counting vertices and edges of the k-name simplex rather than just matching integers. The weight-one witness belongs to the nerve of every proper subset missing its label: the feasible prime sets form exactly the boundary of a (k−1)-simplex. Direct enumeration of stars and pairwise shore patterns was checked for k=3 through 18.

This is a choice obstruction, not a bond-unit obstruction. The rational projection still exists and the earlier [single-field compression](https://github.com/eliottcassidy2000/math/blob/8973340bb0385539e61661672f552b226c6483f4/research/littlewood-finite-flat-frobenius-single-field-compression.md) does not preserve specified lift maps.
