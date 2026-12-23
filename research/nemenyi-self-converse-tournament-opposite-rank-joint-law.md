# Exact opposite-diagonal rank coupling for self-converse tournaments

Standalone pure mathematics pass 000081 (manifest quantum-secure Merkle puzzles; source methods excluded). Extends the half-size symmetric shadow to the JOINT nullities of A and A+I. This is a different ensemble from arbitrary tournament opposite-diagonal matrices.

For fixed named converse R, let m=k at n=2k and m=k+1 at n=2k+1. In the previous block shadow, the pair (null A,null(A+I)) equals exactly (null K,null(K+11^t)), where K is the reduced symmetric shadow with its stated diagonal constraint. In particular the two ranks differ by at most one. The exact joint distribution is the following mixture:
* with probability w0, K is uniform alternating of size m;
* with probability w1, K+11^t is uniform alternating of size m (the swapped version of the first);
* otherwise the pair has the law of an unrestricted uniform symmetric (m−1)×(m−1) matrix and its fixed rank-one perturbation.
At even n each nonzero weight is 2^(1−k); w0 is present for k≡0,1 mod4 and w1 for k≡0,3 mod4. At odd n the same weight occurs for w0 iff k≡0 mod4, and for w1 iff k≡3 mod4. Else the stated weight is zero. For n=2, k=1, this gives w0=1 as required.

## Proof of the joint reduction
In the spectral pencil of the last theorem, set λ=0 and λ=1; both have z=λ²+λ=0. The elimination is by an identity pivot, so nullities (not merely determinants) coincide with K and K+11^t even or with K' and K'+11^t odd. This proves the exact joint half-size law.

For any fixed diagonal functional d of the symmetric shadow, treat three cases. d=0 is alternating; d=1 makes the perturbed matrix alternating; all other d make d and 1 linearly independent. By a common invertible congruence send d to e_m, 1 to e_(m−1). The symmetric shadow then is [[L,b],[b^t,1]], with L uniform alternating and b independent uniform. The perturbation changes only its top block by e_(m−1)e_(m−1)^t. Simultaneously eliminating the last pivot one gives L+bb^t and that same matrix plus fixed rank-one perturbation. Since L+bb^t is unrestricted uniform symmetric, the mixture follows. The preceding diagonal distribution gives exactly the two special-mask weights above.

## Exact symmetric joint law
For a uniform unrestricted symmetric r×r matrix M, conditioned on nullity d, let h=r−d. Its kernel W is a uniform d-subspace by GL-congruence invariance. Write v for the nonzero perturbation column, held fixed. It belongs to im M=W^⊥ with probability
 p_in=(2^h−1)/(2^r−1).
If outside, the rank-one update increases the rank by one (nullity d−1). If inside, take any x with Mx=v. The update increases nullity by one iff v^t x=1, else it preserves nullity. This scalar is well defined modulo the kernel. On the quotient the form is uniform nonsingular symmetric of size h; inversion preserves that distribution. Conditional on v being a nonzero covector there, the chance of scalar one equals
 p_one=(1−A_h/S_h)·2^(h−1)/(2^h−1),
where S_h counts all nonsingular symmetric, A_h all nonsingular alternating matrices. This follows by GL-invariance: for the alternating forms no vector gives one, while for each nonalternating form its quadratic evaluation is a nonzero linear functional, one on 2^(h−1) vectors. For h=0 the inside event is absent and p_one may be set to zero. Thus conditional probabilities of d−1,d,d+1 are exactly 1−p_in, p_in(1−p_one), p_in p_one.

For the alternating branch, the same p_in applies conditional on d, but p_one=0 because x^t M x=0. For the swapped branch just exchange the two nullities.

All remaining finite probabilities are explicit: the count of symmetric r×r matrices with nullity d is [r choose d]_2 S_(r−d) by choosing the kernel and quotient form, and similarly alternating with A. One may use A_odd=0, A_(2h)=|GL(2h,2)|/|Sp(2h,2)|, S_0=1, and
 S_r=A_r+(2^r−1)2^(r−1)S_(r−1),
from the fixed-nonzero-diagonal Schur complement already proved. These determine the exact joint histogram for every size without adjacency enumeration.

## Limiting law
The alternating branch weights vanish exponentially. In the unrestricted symmetric model as r→∞ for fixed d, p_in→2^−d and p_one→1/2 (the alternating share among nonsingular symmetric of increasing order tends to zero, by the displayed counts). Hence the conditional transition of the second nullity from d to d−1,d,d+1 has limiting probabilities
  1−2^−d, 2^(−d−1), 2^(−d−1).
The marginal is the classical limiting random-symmetric nullity distribution; this also applies to uniform unlabelled self-converse tournaments by the previously proved asymptotic rigidity. In particular this differs from the nonsymmetric rank-one perturbation law in Hardy's arbitrary-tournament ensemble, where the downward probability is the square of 1−2^−d. The reflective constraint has kept one common bilinear shore rather than independent left/right kernels.

Three archive roots: the perpendicular versus reflexive matrix diagonal question, the merged metagraph's paired converse orientation, and the mod-8 joint Witt defect. This is an exact structural dictionary of matrix actions to tournament symmetry; it concerns fixed-converse adjacency, not all A000568.

Previous spectral theorem https://github.com/eliottcassidy2000/math/commit/b78f6a8b8df32e136e7aae870cff9da3e5f00474 ; Hardy's distinct arbitrary-tournament joint limit https://github.com/eliottcassidy2000/math/commit/be0e5919048b28203ceb970fa2ecdfbf828137cc .
