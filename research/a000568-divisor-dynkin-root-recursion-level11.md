# Reading A000568 by divisor-indexed Dynkin diagrams and the level-11 torsion register

A000568 counts unlabelled tournaments. Earlier archive notes [S507](https://github.com/eliottcassidy2000/math/blob/main/04-computation/lrc_a000568_isoclass_atlas_s507.py) and [S510](https://github.com/eliottcassidy2000/math/blob/main/04-computation/lrc_a000568_marked_chamber_s510.py) already interpret the Burnside sum as a marked quotient. The following is a way to read its summands as actual recursive root-register sizes, with a low-bit law and a level-11 elliptic test. It uses the classical [Davis–Harary formula](https://oeis.org/A000568) but does not enumerate tournaments.

## 1. Divisor-indexed Dynkin root registers

The unordered pairs of n vertices are the positive roots for A_(n-1); choosing their signs is exactly a labelled tournament. The Weyl group S_n permutes those roots up to sign. A permutation with any even cycle flips the antipodal pair on that cycle, so it fixes no sign system. For an odd cycle partition lambda=(a1,...,ak), let c_j count the cycles divisible by j. Only odd j appear. The number E of free orientation bits in the fixed space is

    E=(n-k)/2 + sum_{j odd} phi(j) binom(c_j,2).

Indeed, each odd cycle contributes (a_i-1)/2 internal cyclic-distance bits. Between two cycles a,b there are gcd(a,b) independent orbit bits. The Chinese remainder or character decomposition gcd(a,b)=sum_{j|a,b} phi(j) splits those into the common cyclotomic conductor levels. At conductor j there are phi(j) copies of the positive-root set of type A_(c_j-1), one bit per positive root. This is a bijective relabeling: identify the common phase in Z/gcd(a,b), partition by its additive order j, and within j by a primitive residue. Thus the entire fixed-orientation cube is a product of root registers and one independent internal-distance register. The centralizer denominator is z_lambda=product_j j^(m_j)m_j!, accounting for rotations and exchange of equal cycles. Summing the weights 2^E/z_lambda gives a(n). (The free root labeling need not be equivariant for all centralizer permutations.)

**Recursive update.** Insert an odd cycle of length a. Only conductors dividing a grow: at each such j extend the A_(c_j-1) staircase by one row of length c_j in each of phi(j) copies. Add (a-1)/2 internal bits and multiply the denominator by a(m_a+1). Thus a contribution is read via the actual growth of root diagrams. This is different from attempting to generate the same counts from a single ordinary automorphism tower.

At n=11 the isolated 11-cycle has 5 internal bits and no pair registers. If a second 11-cycle is inserted, conductor 1 contributes one cross bit and conductor 11 contributes ten: exactly eleven relative phases. This is why 1 and 10 have different roles even when their sum is the shared prime 11.

## 2. Low binary digits need only very short partitions

Let k be the number of odd cycles. The valuation of each Burnside summand, as a rational 2-adic number, satisfies

    v2(2^E/z_lambda) >= (n-k)/2 + binom(k,2) - (k-1).

Here v2(z_lambda)=sum_j v2(m_j!)<=k-1. Relative to (n-1)/2 for odd n, the bound is (k-1)(k-3)/2. Relative to n/2 for even n it is k(k-2)/2-k+1. Thus only O(sqrt(B)) cycles can affect the first B bits beyond the basic power of two, independent of n. This is a genuinely local read of the low bits through root ranks, not a full partition calculation.

For odd n>=5, write T_n=a(n)/2^((n-1)/2). Modulo 4 only the single cycle and lambda=(n-2,1,1) contribute, so

    T_n = n^(-1)+2/(n-2) = n+2 mod 4.

Modulo 8 one also reads the parity C(n) of partitions into three distinct pairwise coprime odd parts. The exact formula is

    T_n = n^(-1)+2/(n-2)+4 C(n) mod 8.

Proof: k>=5 has relative valuation >=4. At k=3, distinct parts contribute relative valuation exactly 2 when pairwise coprime, and >=4 otherwise. A repeated pair of ones has relative valuation one. A repeated odd part >=3 has relative valuation >=3; three equal parts >=3 likewise. This proves the formula. It refines the classical odd-order valuation (Cater and Robinson, [1991 paper](https://oeis.org/A007149/a007149.pdf), which already proves the lowest nonzero bit is at (n-1)/2). No novelty claim is made for that known valuation.

For even n>=8, modulo 4 after division by 2^(n/2), the only relevant partitions have two coprime odd parts: any k>=6 contributes relative valuation >=7, while k=4 contributes at least 3 (except n=4). The latter follows from the bound 4-v2(z) plus the repeated-part gcd corrections; at n>=8 at most three parts can be ones and repeating a part >=3 costs extra. Equal two-part partitions contribute at valuation >=3 for n>=8. Thus the normalized residue modulo 4 is

    (-1 if n=0 mod 4, +1 if n=2 mod 4) * phi(n)/2.

The phi(n)/2 pairs are exactly the unit residues of n modulo reversal. This gives a two-bit arithmetic address even when the leading bit cancels. It refines the known even-order equality criterion v2(a(n))=n/2 iff phi(n)/2 odd. The n=6 exception comes from (3,3); n=4 has an all-singleton correction.

## 3. The literal level-11 newform comparison

Use the old [level-11 Frobenius and 55 tower](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/micro_macro_descent_atlas_20261205/LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md), specifically E:y^2+y=x^3-x^2 (rational 5-torsion). For any good prime p not 5, Frobenius on E[5] has eigenvalues 1,p mod 5 and newform trace a_p congruent to 1+p mod 5. If p is not 1 mod 5, these eigenvalues are distinct and the action has an even cycle (order 2 or 4 on the p-eigenline). Thus it fixes **zero** tournaments on the 25 torsion points, and also zero on the six projective lines of E[5] (two fixed eigenlines, the remaining orbit lengths order of p). If p=1 mod 5, trace alone cannot distinguish identity from a nonidentity unipotent; the root-register readout does.

| Frobenius | 25-point cycle type | root-register bits | fixed tournaments | six-line bits |
| --- | --- | --- | --- | --- |
| identity | 1^25 | 300 | 2^300 | 15 |
| nontrivial unipotent | 1^5 5^4 | 8 + 36 + 24 = 68 | 2^68 | 3 |

For the unipotent, fixed vector line has 5 points; the other 20 form four 5-cycles. c1=9, c5=4, and phi(5)=4, producing the root layers A8 and four copies of A3 plus eight internal bits. On the projective line there is one fixed line and one 5-cycle: two internal bits and one cross bit. This is the exact 3-bit vs 15-bit transition. At bad split multiplicative prime 11 the inertia on mod-5 Tate torsion is likewise a nontrivial unipotent for this model (minimal discriminant exponent one). Thus the bad integral comparison has the same 3-bit projective readout while trace alone only names conductor/degeneration support.

This is a concrete connection between the level-11 form, the Weyl root structure, and tournament metagraph symmetry. It does not identify A000568 with Fourier coefficients of that form, and the 24 root bits above count independent cycle-orbit orientations, not distinct elliptic points.

## First terms as recursive root contributions

The first nontrivial odd order n=3 reads E=3 from three singleton cycles and E=1 from one triple, giving 8/6+2/3=2. At n=4 the allowed types are 1^4 and 3,1: E=6 and E=2, giving 64/24+4/3=4. At n=5 the types 1^5,3,1,1,5 contribute E=10,4,2; the weights 1024/120+16/6+4/5 give 12. The 3->5 splitting is not an arbitrary extrapolation: it comes from an extra odd primitive cycle and two growing staircase layers. Higher orders are exact weighted contributions, not simple products of the previous term.
