# Exact score-parity law in self-converse binary-nilpotent tournaments

Standalone graph mathematics pass 000076 (manifest Merkle puzzles, source methods excluded). Extends the adjacent even/odd self-converse count and the peer pointed orthogonal orbit theorem.

Fix the actual reversing involution R on n=2k or 2k+1 vertices, with its k named pairs and (if odd) central fixed vertex. Choose uniformly among labeled binary-nilpotent tournaments whose unique converse map is R. Then:

* At n=2k, each pair has exactly one odd outdegree. The choice of which end is odd is uniform over all 2^k possibilities, with independent fair choices across pairs.
* At n=2k+1, each pair has two equal score parities and the central vertex's parity equals k mod2. The k pair parities form a uniform vector x from
  Ω_k={x∈F2^k : |x|≡floor(k/2) mod2, x not identically zero or one}
  for k≥2; at k=1 the transitive parity is the sole choice. Thus the number W of odd-degree vertices has distribution
  Pr(W=2j+(k mod2))=binom(k,j)/|Ω_k| for 1≤j≤k−1 and j≡floor(k/2) mod2.
  Here |Ω_k| is 2^(k−1)−1 for odd k, 2^(k−1) for even k≡2 mod4, and 2^(k−1)−2 for k≡0 mod4.
The same law of W holds under uniform UNLABELLED self-converse nilpotent tournaments, because all tournaments in this family are rigid and every reversing involution has the same number of labeled realizations. This gives a precise odd/even metagraph symmetry law: even total odd-score count is deterministic; its paired odd order has a conditioned binomial fluctuation.

## Proof
By the free orbit theorem and the reversal centralizer count, the fixed-R tournament is uniquely PTP^−1 with P∈C_G(R) uniform. The score parity vector equals P T1 since P^-1 fixes1. Retain the pair basis v_i=e_i+f_i,w_i=e_i and the central fixed coordinate z if present. Recall P on (v,w) is (x,y)→(A x+B y,A y), where A is a uniform ordinary dot-isometry of F2^k and S=A^tB symmetric. For each A, S has its fixed off-diagonal row-sum vector and totally free diagonal entries, all choices uniform.

For n even, paired transitive scores sum to n−1 odd, hence the transitive parity vector in this basis has y=1 and some x. Since A1=1, the transformed score has the same y=1 and new x'=Ax+AS1. For each prescribed off-diagonal S, its free diagonal bits make S1 (hence x') uniformly arbitrary. This proves the even result including actual named pair independence.

For n odd, transitive paired scores sum to n−1 even, so y=0. The transitive x has floor(k/2) ones (order vertices in the transitive order and pair opposite ends); the middle coordinate has parity k. Every centralizer element fixes z by the previous proof. Thus x'=Ax. Ordinary dot-isometries fix the all-ones vector u and preserve weight parity. Their orbit of this nonconstant x is every nonconstant vector of the same parity. In odd dimension k, the decomposition into the fixed norm-one u and nondegenerate alternating even hyperplane identifies the orbit with all nonzero vectors in that hyperplane, since its symplectic group is transitive on nonzero vectors. In even dimension k, dot-isometries identify with the stabilizer of u in the nondegenerate symplectic form B=I+J. By symplectic Witt extension that stabilizer is transitive on vectors outside span(u) with a prescribed B(u,x)=u·x; the span map fixing u and mapping one named vector to another is an isometry and extends. The only exclusions are 0 and u in their own separate orbits. Orbit uniformity gives precisely Ω_k and its weight law.

## Examples and limit
For n6 each of the two unlabelled self-converse nilpotent types has W=3. For n7 k3, Ω consists of the three singletons, so both self-converse types still have W=3, even though six other nilpotent types appear as converse pairs. For n8/n9 W=4 in both parity families; n11 k5 allows W=5 or9 in probabilities 2/3 and1/3 respectively (choose(5,2)=10, choose(5,4)=5). More generally the even order has no variance while
 (W−(k+k mod2))/√k → N(0,1)
on the odd self-converse family as k tends to infinity, by the ordinary binomial local CLT conditioned on one parity and excluding an exponentially rare endpoint. The normal variance is the exact limit of the doubled pair counts, not an independent-bit model on physical vertices.

Three archive roots: the A000568 paired converse tilings, the odd/Evens/halves abstract Pythagorean count (here literal parity and doubling), and the original 1,1,1,5 size-four nodal asymmetry. Hadamard/Weil's free orbit and Hardy's mod-four diagonal law provide separate prior constraints; our exact parity distribution conditions on a unique reversing involution.

Previous centralizer census https://github.com/eliottcassidy2000/math/commit/93ae2bf95aa5d03dfc7508a451fff2c46984b482 .
