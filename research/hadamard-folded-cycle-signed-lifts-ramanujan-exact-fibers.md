# Folded odd-cycle signed lifts: exact Ramanujan fiber law

23 December 2026, mathematical pass 164. [Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000164-branching-program-time-space/README.md) motivates distinguishing physical signs from an aggregated register. Only the general mathematical resource idea is used. No branching-program or security argument is reconstructed here.

Continue [pass 163's folded odd-cycle dictionary](https://github.com/eliottcassidy2000/math/commit/2deeb61d59c9b5924b7855ba961948a3087d94da). For N=2m+1, put H=2I+A_m with the unit loop at the final endpoint. Its cokernel is C_N. The explicit charge map on integral coordinates is

    w_j=(-1)^(j-1)j, 1<=j<=m;   Z^m -> Z/N, x |-> sum w_j x_j.

Indeed the interior column equations 2w_j+w_(j-1)+w_(j+1) vanish, and the terminal equation w_(m-1)+3w_m=(-1)^(m-1)N. The map is onto since w_1=1. Its kernel is exactly H Z^m by the index determinant N.

Restrict the coordinate lifts to signs +/-1; the alternating weights can be absorbed by a fixed sign relabeling. Write C_N(r) for the number of signed sums sum_{j=1}^m epsilon_j j congruent to r modulo N.

**Theorem.** If c_d(r) is the integer Ramanujan sum and chi_8(d)=(2/d) equals +1 for d=1,7 mod8 and -1 for d=3,5 mod8 (value 1 at d=1), then

    N C_N(r)=sum_{d|N} chi_8(d) 2^((N/d-1)/2) c_d(r).

**Proof.** Fourier inversion for the cyclic residue sum uses

    F(a)=product_{j=1}^m (exp(2pi i aj/N)+exp(-2pi i aj/N)).

Let g=gcd(a,N), d=N/g and z a primitive dth root (a=0 gives d=1). The m labels break into (g-1)/2 complete d-cycles and a final half-cycle of size (d-1)/2. The complete cycle product is exactly 2, because the factor at zero is 2 and the other product is

    product_{j=1}^{d-1} z^(-j)(1+z^(2j))=1.

The phase is 1 since d is odd, and the second factor equals the cyclotomic geometric-sum polynomial at -1. The half-cycle pairs each nonzero residue with its negative. Its real product has square 1, unaffected by permutation of pairs induced by changing the primitive root. At z=exp(2pi i/d) its sign is determined by the number of j in 1,...,(d-1)/2 exceeding d/4; counting gives chi_8(d). Thus F(a)=2^((g-1)/2)chi_8(d). Grouping characters of exact order d in inversion gives the formula.

**Prime specialization.** For N=p odd prime,

    C_p(0)=(2^m+(p-1)chi_8(p))/p,
    C_p(r!=0)=(2^m-chi_8(p))/p.

The difference between the zero and every nonzero fiber is exactly +1 or -1, read by the supplementary quadratic reciprocity rule for 2. For p=3,5 the zero fiber is empty and every nonzero fiber has size one. At p=7 the zero fiber is two, all others one. For p=11 zero two, nonzero three. At p=17 zero 16, nonzero 15.

**Exact first availability.** For every odd N, all integer subset sums of 1,...,m fill 0,...,m(m+1)/2 without gaps, by induction. The signed sums form the reflected arithmetic progression with step 2; reducing modulo odd N makes its size min(N,m(m+1)/2+1). Consequently every residue is attained iff m>=3. The first full signed lift range is therefore N=7, whereas at 3 and 5 exactly one residue (zero) is missing. After just k coordinates in the natural order the same range-size formula uses k instead of m, even if the alternating signs are kept: they are absorbed by relabeling. It charges precisely when the intermediate residue register first becomes full.

**The 7,21,27 contrasts.** At N=21, C_N(r) depends on gcd(r,N): units give 49, gcd 3 gives 48, gcd 7 gives 50, zero gives 48. Thus arithmetic strata 3 and 21 really share one output count but remain distinguishable by the character register. At N=27 the units give 304, valuation-one 302, valuation-two 303, and zero 302. More generally at N=p^a let C_v be the common count for v_p(r)=v (v=a for zero). Writing B_j=chi_8(p^j)2^((p^(a-j)-1)/2) for 1<=j<=a and B_(a+1)=0,

    N(C_j-C_(j-1))=p^j(B_j-B_(j+1)), 1<=j<=a.

This follows from the elementary three-value Ramanujan formula at a prime power. Neighboring valuation levels never have equal counts, even when nonadjacent levels collide (as at 27). The sign of every successive increment is chi_8(p^j), since |B_j|>|B_(j+1)|. This is an exact alternating or monotone arithmetic lift law, preserving the same physical signed coordinates.

**Audit.** All 2,600 residue fibers for odd N=3,...,101 checked by integer convolution, independently compared with the integer identity c_d(r)=sum_{e|gcd(d,r)} e mu(d/e), zero failures. The proof does not depend on finite verification.

## Historical roots

- [Folded cycle divisor polynomial and integral torsion](https://github.com/eliottcassidy2000/math/commit/2deeb61d59c9b5924b7855ba961948a3087d94da).
- [Named degree parity cut clock](https://github.com/eliottcassidy2000/math/commit/6aa166899c14476d22a44a4ddddaeb10e8721c1b): exact Fourier residue counts instead of unsigned orientation counts.
- [Prime-local Jordan and Smith depth](https://github.com/eliottcassidy2000/math/commit/97e0e7bc419ac2d66d9184671560453b2d3fb279): distinction between actual local chain depth and equal rank.
- [Littlewood's odd/even canonical switch-class Burnside census](https://github.com/eliottcassidy2000/math/commit/31e31468115c80ee790ab91c775ee849550d292d) has a first split at 9, whereas this independent signed charge bank first becomes full at 7 and already has a nontrivial composite split at 9.

This does not identify signed charge fibers with Hamiltonian path counts or prove either Chan–Pak exception. The exact 7 and 21 relationships are results for a distinct graph-lattice model.