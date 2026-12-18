# Full Frobenius-carry Smith staircase

This proves the staircase conjecture for R=Z_p and q=p^a in the [carry overlap](https://github.com/eliottcassidy2000/math/blob/2ba0a4475fc812a3cc88bd90059c3dd51cb11c71/research/absolute-shtuka-frobenius-carry-smith-gap-and-prime-square.md). There is one free slot; length j+p+...+p^(j−1) has multiplicity (p−1)p^(a−j), for 1<=j<=a. In particular q=81 gives 54 ones, 18 fives, six fifteens, and two forty-threes. This is local integral gluing, not a global shtuka theorem.

Set N=q−1, G_i=(1+X)^(p^i)−1, F_i=G_i/X and S_i=R[X]/F_i. The original overlap R[X]/(X^q,G_a) splits into its free constant and S_a/(X^N), by factoring X on the nonconstant summand. For i>=1 let e_i=(p−1)p^(i−1), m_i=p^(i−1)−1 and k_i=(N−m_i)/e_i=1+p+...+p^(a−i).

## The exact elimination

For i>=2, write B=S_(i−1) and O=R[X]/Phi_(p^i)(1+X). The latter is a totally ramified DVR with uniformizer theta=X, ramification degree e_i. The cyclotomic factor equals p modulo F_(i−1), by the geometric sum in (1+X)^(p^(i−1)). Thus S_i is the fiber product of B and O over D=B/pB=O/J, where J=theta^m_i O. Indeed F_(i−1) evaluated at theta has valuation m_i, since its numerator (1+theta)^(p^(i−1))−1 has valuation p^(i−1), and its denominator is theta. For the fiber product use the exact two-ideal sequence; the intersection of the principal ideals is their product by monic division. This uses the cyclotomic chart presentation, also found in [Joongul Lee's study of augmentation ideals](https://society.kisti.re.kr/sv/SV_svpsbs03V.do?cn1=JAKO201519264065423&method=download), but the Smith elimination below acts on the integral fiber product itself.

Inductively the least Smith exponent of X^N on B is k_(i−1). Since k_(i−1)−k_i=p^(a−i+1)>=2, h_B=X^N/p^k_i lies in p²B. The other component h_O=theta^N/p^k_i generates J because N−k_i e_i=m_i. Hence h=(h_B,h_O) belongs to the fiber product, and X^N=p^k_i h. Here is the key isomorphism:

    S_i / hS_i  ≅  B / (p h_B B).

Choose any R-linear map ell:O→B lifting the common residue map O→D (take an integral basis of O and choose lifts). Because pO⊂J=h_O O, the map

    L(o) = h_B ell(o/h_O)

defined first over the fraction field sends O into pB: o/h_O lies in p^(−1)O and h_B lies in p²B. On S_i use (b,o) ↦ b−L(o) mod p h_B B. This is onto: choose o with residue matching any prescribed b0 and take b=b0+L(o). If (b,o) is in the kernel then b∈pB, so o∈J. Now o/h_O in O and b/h_B differs from ell(o/h_O) by an element of pB. Thus (b/h_B,o/h_O) is in the same fiber product, proving the kernel is exactly hS_i.

The quotient on the right is multiplication by X^N/p^(k_i−1) on rank-m_i B. Thus the h map on S_i has e_i unit slots and the lower chart's Smith list shifted down by k_i−1. Restoring the common p^k_i multiplies every slot: the Smith list of X^N on S_i consists of e_i copies of k_i and the Smith list on B shifted up by exactly **one**. The smallest exponent really is k_i since k_(i−1)>k_i, completing the induction. The base i=1 is the single Eisenstein chart: theta^N has valuation e_1 k_1, hence all e_1 exponents are k_1. Iterating up to i=a gives each e_i slots at k_i+a−i, which is exactly the stated staircase. The argument keeps the same marked element and uses a linear shear rather than splitting the cyclotomic components as independent lifts.
