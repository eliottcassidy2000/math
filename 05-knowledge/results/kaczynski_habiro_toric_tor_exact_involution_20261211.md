# Exact two-step Tor recurrence on every cyclic quotient surface

[Nemenyi's tensor graph](https://github.com/eliottcassidy2000/math/commit/4e29e5060c3c692ba26461cd23106196d7bb82ae) and [Shannon's growth base](https://github.com/eliottcassidy2000/math/commit/d945bba7fd6bfa2752e5e0ca639d00b1de9e4ab7) reduce the ungraded Tor law to a Markov matrix. Euler/Hadamard's coupling and the two centroid modes give convergence information. In fact the *entire* nonstationary transition is a scaled involution. The proof is a discrete continued-fraction calculation; it applies to the monomial model over any field and does not compute analytic Habiro.

Let the quotient be 1/d(1,q), with gcd(d,q)=1. Write the negative continued-fraction remainder chain

    i_0=d, i_1=q, i_(j+1)=b_j i_j-i_(j-1), b_j=ceil(i_(j-1)/i_j),
    i_r=1, i_(r+1)=0.

Index the successor states by j=1,...,r, representing the actual weight d-i_j. Define C_j=b_j-2 plus one at each end (twice at the sole state if r=1), e=sum C_j, and K=e-1. Let A be the successor adjacency matrix, before dividing each row by K. Then

    A = 1 C + D,    D^2=I,    C D=-C,    D 1=-1.
    A^2=I+(K-1)1 C.

Here 1 is the all-ones column, C is the indicated row, and D has a simple row rule. If C_j>0 its row is -e_j. If C_j=0, let l<j<s be the nearest strictly positive C-indices on each side. Its row is -e_l-e_s+e_(l+s-j), where e_j now denotes the j-th row coordinate vector.

In particular the stationary row is exactly pi=C/e. Its support consists of the two ends and the positions with b_j>2; those are the recurrent states when K>1. With Pi=1 pi and P=A/K,

    P^n = Pi+K^(-n) D^n (I-Pi)      (n>=0).

There are no other decay rates or Jordan terms. The nonstationary modes are exactly the +1 and -1 modes of the reflected zero-runs (after dividing by K and removing the stationary direction). When K=1 this instead gives the exact A-type periodicity.

## The greedy horizontal gaps

Put t_0=0, t_1=1, t_(j+1)=b_j t_j-t_(j-1). The t_j are strictly increasing and the pairs (i_j,t_j) belong to the lattice h=q t mod d, with determinants d on consecutive pairs; hence consecutive pairs are integral bases of that lattice. In particular t_(r+1)=d. For i_(j+1)<=x<i_j, the pair (i_(j+1),t_(j+1)) has the smallest positive vertical coordinate among lattice pairs (h,t) with 0<h<=x. Indeed there is no pair with 0<h<i_j and 0<t<t_(j+1). In the consecutive basis, nonnegative coefficients force one of the two bounds to fail. For coefficients a>0 and -b<0 in that order, h<i_j forces b>=a, giving t<=0. For coefficients -a<0 and b>0, t<t_(j+1) forces a>=b (or it is already impossible if t_j=0), giving h<=0. Nonpositive coefficients cannot make both coordinates positive.

Walk backwards along the minimal monomial generators of M_a, starting at (a,0). From a current generator (x,y), the next generator to the left uses the smallest positive vertical increase of a lattice pair (h,t) with h<=x. No wrap is required: the endpoint (0, q^(-1)a mod d) is an eligible pair at every step and is not below the current generator. The chosen pair has horizontal gap equal to the largest i_j not exceeding x, by the preceding lattice-basis argument. The next generator is the minimum-height monomial strictly to the left and is unique in that x-range. Consequently the whole list of horizontal gaps is exactly the greedy remainder expansion of a in the decreasing denominations i_j. Every i_j occurs as a successor gap by starting from M_(i_j), and there are no others. Thus the j-th core transition row is the greedy digit vector for d-i_j.

## A signed correction on the zero-runs

The recurrence telescopes to sum C_j i_j=d, and more generally the suffix of C after coordinate p has weight i_p-i_(p+1) for p>=1. A nonnegative digit vector of total value less than d is the greedy vector exactly when each suffix after coordinate p has weight less than i_p. If C_j>0 then C-e_j meets this test for d-i_j.

If C_j=0, the i-indices between l and s lie on an arithmetic progression (each interior b is two), so i_j+i_(l+s-j)=i_l+i_s. Put t=l+s-j. The vector C-e_l-e_s+e_t is nonnegative, has value d-i_j, and passes the greedy suffix test. The only potentially growing suffixes have l<=p<t, where the increase is i_t-i_s<i_(p+1); all others weakly decrease. This proves the row rule. The row rule immediately gives D^2=I by reflection and D1=-1. The row C is supported on rows of D that equal -e_j, so C D=-C. The expansion of A^2 and the exact powers follow.

For example 1/11(1,7) has HJ coefficients (2,3,2,2), C=(1,1,0,1), and a single transient state; its stationary row is (1,1,0,1)/3. The core count K=sum C-1 agrees with the e(R)-1 branching base by the independent growth result. On a row normalized to probability, after n core steps its deviation from pi is exactly K^(-n) times one of two fixed signed rows, not merely O((1-K^(-4))^(n/4)).

## Consequences for Tor

For a nonzero starting weight a let nu_a be its first successor row, of mass r_a=mu(M_a)-1. For a partner b let t_b be the vector of tensor-kernel lengths on the core. The recurrence becomes, for i>=1,

    length Tor_i(M_a,M_b)
      = K^(i-1) r_a (pi t_b) + nu_a D^(i-1) (I-Pi) t_b.

Thus the lower-order *unscaled* correction is a bounded exact two-period sequence, for every pair. The leading matrix is rank one when K>1 by symmetry as in the seminar; its constant can be evaluated from the explicit stationary weights and the tensor graph. Horizontal and vertical centroid modes are particular -1/K modes of the same entire involution. Bigrading has not been summed back into this identity; degree-dependent edge monomials need a separate analysis.

Before the proof, the rank-one identity A^2-I was checked from record generators for all 4,385 coprime types with d<=120. The argument above gives the arbitrary-d version without needing the minimal-multiplicity theorem to prove the transition identity.
