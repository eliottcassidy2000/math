# Exact self-converse census of binary-nilpotent tournaments

Standalone mathematics pass 000075 (manifest worst-case MCSP PKE; source methods excluded). Returns from the MRB phase study to A000568 and extends Hadamard/Weil's binary-nilpotent tournament orbit theorem.

Let n=2k or 2k+1 with k≥1. Write O_dot(k,2) for the isometry group of the ordinary dot product on F2^k, of order D_k. The number of **unlabelled self-converse binary-nilpotent tournaments** is exactly
  S_(2k)=S_(2k+1)=D_k 2^(binom(k,2)+1)/(2^k k!).
Here D_(2m+1)=|Sp(2m,2)|=2^(m²)∏_{j=1}^m(2^(2j)−1), and D_(2m)=|Sp(2m,2)|/(2^(2m)−1). At order1 the number is one. First paired counts are 1,1,2,16,384,32768,9437184,9663676416 for k=1..8.

For comparison the total unlabelled nilpotent count is |G_n|/n! by the previous free orbit theorem. Thus the odd and even self-converse counts match exactly even when total counts diverge: at order6 two of two, order7 two of eight, and three pairs of distinct converse classes. This is a literal recursive odd/even tournament relation within a large marked family, not a claim for unrestricted A000568.

## Reduction to the reversal centralizer
The peer theorem gives each labeled nilpotent tournament uniquely as P T P^−1, where T is the transitive tournament and P belongs to G_n preserving both ordinary dot product and q(x)=binom(|x|,2) mod2. Every element of G_n fixes the all-ones vector; the latter is cyclic for T. Thus the centralizer of T in G_n is trivial; every tournament in this family has trivial vertex automorphism group.

Let R be the coordinate reversal permutation. Then T^t=R T R^−1. Since P is orthogonal, the unique G_n-conjugator from PTP^−1 to its transpose is P R P^−1. The tournament is self-converse exactly when this conjugator is an ordinary permutation matrix. Its involution type must be k disjoint transpositions and, if odd order, one fixed point: over F2 rank(R+I)=k, which determines the permutation involution type. Every permutation involution of that type is G_n-conjugate to R because S_n lies in G_n. There are n!/(2^k k!) such permutation matrices. Each has exactly |C_G(R)| antecedents P. Dividing the resulting labeled count by n! proves S_n=|C_G(R)|/(2^k k!).

## Centralizer calculation for both parities
Relabel the reversal pairs as e_i,f_i and set v_i=e_i+f_i,w_i=e_i. The map N=R+I sends w_i to v_i and v_i to zero. For n=2k, in this basis any invertible commuting matrix has blocks
 P=[[A,B],[0,A]], with A invertible.
The dot-product Gram is [[0,I],[I,I]]. Its preservation exactly says A^t A=I and S=A^tB symmetric. Write a vector in this basis as (x,y). Then q(x,y)=1^t x+q_k(y)+x^t y. For the images of v_i the quadratic condition is automatic because A is a dot isometry. On the images of w_j it says
  Σ_{i≠j} S_ij=q_k(Ae_j).
As A fixes 1 and its columns have pairwise zero dot product and odd weight, Σ_j q_k(Ae_j)=q_k(1)+binom(k,2)=0. The parity constraints on the off-diagonal symmetric entries are therefore consistent: the incidence matrix of the complete graph on k vertices has precisely the one total-sum dependency. There are 2^(binom(k,2)−k+1) choices of off-diagonal entries, and 2^k free diagonal bits. Hence the centralizer has size D_k 2^(binom(k,2)+1).

For n=2k+1 append the single fixed coordinate z. A general commuting matrix has P v=A v, P w=Bv+Aw+cz, P z=dv+ez. Invertibility requires e=1. Dot-product preservation gives A^t A=I and w-w diagonal forces c=0 (the additional c_j² term must vanish). Then z-w orthogonality forces d=0. Thus P fixes z and the entire calculation reduces exactly to the even case. This proves equality of the centralizer counts.

Finally ordinary dot-isometries in odd dimension k=2m+1 fix the norm-one all-ones vector, and act as the full symplectic group on its even hyperplane. In even dimension k=2m the alternating form I+J is nondegenerate, and dot-isometries are precisely its symplectic isometries fixing the nonzero all-ones vector. By transitivity on nonzero vectors the group order is the stated quotient. The usual symplectic-basis product, choosing one vector and then its partner, gives the displayed formula.

## Independent small replay and archive crosslinks
Enumerated all orthogonal q-preserving matrices by choosing ordered columns of weight 1 mod4 with pairwise dot zero, then checked commuting with reversal. For n=2..7 total group orders 2,6,24,120,1440,40320 and exact reversal centralizers 2,2,8,8,96,96. All match the formula. No graph isomorphism solver required.

Three fresh roots: the nilpotent automorphism-tower fixed points, the earlier odd/even self-converse carousel token laws, and the exact 4→5 size-metagraph symmetry spectrum. Here the doubled pair block genuinely identifies adjacent even and odd self-converse subcounts. Hadamard's and Weil's orbit theorem is the direct input, and Hardy's marked diagonal census supplies a separate possible extension (not claimed here).

Peer theorem https://github.com/eliottcassidy2000/math/commit/01b9e9ecb1272bca8a72ba054260b70cfc7cf6be .
