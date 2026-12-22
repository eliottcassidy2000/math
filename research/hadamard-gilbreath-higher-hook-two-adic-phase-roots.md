# Higher hooks: exact stationary transport and the first two multi-root phase laws

Extend [Weil's single rank-two exponent root](https://github.com/eliottcassidy2000/math/blob/d9b3a0201de6aef9793f68920480c5b1ae3cd84b/research/weil-gilbreath-hook-cubic-fingerprint-unique-two-adic-exponent-root.md) and the [four-bit hook filter](https://github.com/eliottcassidy2000/math/blob/c3fb6d29561432356f0931e0e883814c44bb0b68/research/hadamard-gilbreath-cubic-defect-hook-parity-and-prime-residue-census.md). Write Q=C_(2^a)×C2^b, and T_b(a) for the normalized odd count, V_b(a)=T_b(a)(1−p(Q))/2^b. The number of delayed bits is v2(V_b(a)).

## Uniform fixed-rank transport

Put d_j=2^j−1, T_0=V_0=1. For j≥1 the exact hook recurrences are
    T_j(a)=T_j(a−1)^2+2d_j T_(j−1)(a)^2,
    V_j(a)=T_j(a−1)V_j(a−1)+d_j T_(j−1)(a)V_(j−1)(a).
The initial T_j(1) is the elementary rank j+1 normalized count, V_j(1)=0. There is a unique odd fixed unit τ_j satisfying
    τ_j=τ_j²+2d_j τ_(j−1)², τ_0=1.
The odd fixed point exists by the 2-adic contraction x→x²+c on odd integers: x²−y²=(x−y)(x+y). Moreover v2(τ_j+1)=j+1. Evaluate the fixed-point polynomial at −1; the factor (−1−τ_j)(τ_j−2) has the same valuation as the first factor. Its other expression is 2+2d_j τ_(j−1)², where 2+2d_j=2^(j+1) and the correction is divisible by 2^(j+2) inductively (the base τ_0=1).

Every T_j(a) satisfies T_j(a)≡τ_j mod 2^(a+2). For a=1 use T_j(1)≡2^(j+1)−1 mod8 (odd child squares equal 1 mod8), matching τ_j. The induction subtracts the two fixed recurrences; each same-j difference gains one bit from the sum of two odds, and the j−1 difference gains at least two bits including the even multiplier.

For a fixed b, let v_a=(V_0(a),...,V_b(a))^t. The transition B_a is (I−L_a)^−1 D_(a−1), with L_a lower bidiagonal and subdiagonal d_j T_(j−1)(a), D diagonal T_j(a−1). Both B_a and its limit B are integrally invertible; B_a−B is divisible by 2^(a+1). Hence C=lim B^(-a)v_a exists in Z2^(b+1), since differences of consecutive transported vectors are divisible by 2^(a+1). Precisely
    v_a ≡ B^a C mod 2^(a+2).
This yields an all-precision stationary model for *every hook rank*. The matrix mod2 is a single unipotent block; B^(2^ceil(log2(b+1)))≡I mod2. Thus for a≥max(2,k−2), the residues of V_b(a) mod2^k are periodic in a, with period dividing 2^(k−1+ceil(log2(b+1))). The early nonstationary steps have not been discarded: they are stored in C.

## Exact two- and four-root laws

For rank three (b=2) there are exactly two stabilized 2-adic roots, one each in a=0 and 1 mod4. For k≥1 the zero classes are exactly two modulo 2^(k+1).

For rank four (b=3) there are exactly four roots: one each in a=0 and 4 mod8, and one each in a=1 and 3 mod4. For k≥3, the even roots each specify a single class modulo 2^k; the odd roots each specify one class modulo 2^(k+1). Thus there are exactly six classes modulo 2^(k+1). All statements concern a≥max(2,k−2).

Here is a short verification without extrapolation. In dimension four the limiting B mod16 and M=B^4−I mod16 are
    B = [[1,0,0,0],[1,11,0,0],[1,11,7,0],[1,11,7,15]]
    M = [[0,0,0,0],[8,0,0,0],[14,12,0,0],[6,10,4,0]].
M² is divisible by 8, with only bottom-left entry 8 mod16. In dimension three truncate the matrices, and M² is divisible by 16. The finite recurrence at a=32..39 gives the following exact V rows mod16, which are already stable:
    32  1 13  0  0
    33  1  0  0  0
    34  1  1  1  1
    35  1 12  3  2
    36  1  5 10  8
    37  1  8 14  6
    38  1  9 11  5
    39  1  4  1 12

For b=2, the last row of M pairs to exactly 2 mod4 on every one of the four base classes. The parity-zero classes are 0,1 mod4. For a shift of 4·2^t, the first term 2^t M in the binomial expansion changes the last coordinate with valuation t+1. Every higher term has strictly higher valuation because M² is divisible by 16 and M is even; specifically v2(binomial(2^t,l))≥t−v2(l). The derivative bit is invariant throughout each class, as multiplication by I+M changes M v by M² v. Successive binary lifting therefore yields precisely one root on each parity-zero class.

For b=3, the odd classes 1,3 mod4 have even values and the same derivative valuation 1: the bottom row of M gives 2 mod4 there. The class 2 mod4 is persistently odd. For a=0 or 4 mod8 the value is divisible by 8 and N=B^8−I=2M+M² has bottom-row evaluation 8 mod16 on both base vectors. N is divisible by 4 and N² by 32 (expand (2M+M²)^2, using M² divisible by 8). Consequently an 8·2^t shift changes the last coordinate with valuation exactly t+3, higher binomial terms being of valuation at least t+4. The derivative bit remains constant under N-translations. Each even class thus has exactly one root by bit lifting, with the claimed two extra residue copies at the common modulus.

For example at k=12 the two b=2 roots are a=5888 and 2785 mod8192; the two even b=3 roots are a=1872 and 3724 mod4096, and the odd roots are 7105 and 607 mod8192. At b=2,3 the lifting law was also checked through 25 bits using the stationary matrix. These are exponent roots, not zeros of an analytic number-theory L-function.

## Archive connections

- [S223 exact local factors](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session223_root_changes_and_local_factors_20261107/README.md) distinguishes a true local law at every precision from a finite mean; here the exact binomial matrix derivative controls all further bits.
- [Pell's exact prime-power clocks](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/collatz-pell-square-clock-prime-powers-and-delayed-lifts.md) supplies the idea of a delayed lift whose clock grows only after its valuation is paid.
- [Rule30 reciprocal screw stabilizer](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/fermat_rule30_trit_screw_stabilizer_reciprocity_20261211.md) distinguishes an actual phase mark from the period alone. The two even b=3 roots have a different local precision scale from the two odd ones.

Abstract recursive signed-extinction trees only; no prime adjacency or Collatz proof claimed.
