# The mod-89 elliptic clock keeps a literal one-bit seam at 2

2026-12-12. Littlewood found that P=(10,32) on E:y²=x³+24 has order five modulo 89. At the same prime the entire quadratic-field clock gives an integral test of what a Frobenius sign chart forgets.

**General theorem.** Let p>3 be prime with p≡2 (mod 3), c∈F_p^×, E:y²=x³+c, n=p+1, and π the p-Frobenius. Then E(F_(p²))≅(Z/n)² with a basis in which π is coordinate swap. The pair of reads (1+π,1−π) gives (x+y,x−y) in generators for the plus and minus lines. Its image consists of pairs of equal parity and its kernel has exactly two elements. Hence reading both signed lines still misses one bit. Equivalently the two eigensubgroups have one common involution, their sum has index two, and neither the diagonalization nor the half-projectors can be made integral on the full board.

## Proof

Cubing is a permutation of F_p because gcd(3,p−1)=1. Thus the count of affine (x,y) is p (solve x uniquely for each y), giving #E(F_p)=n. The Frobenius characteristic equation is π²+[p]=0. Therefore E(F_(p²))=ker(π²−1)=E[n], a free rank-two Z/n module since gcd(n,p)=1.

At each odd prime power dividing n, the idempotents (1±π)/2 split the module. The + line has one copy of that prime power because |ker(π−1)|=n, hence both summands have rank one. If a,b generate those two lines, a+b and π(a+b)=a−b form a basis there. At 2, π acts nontrivially on E[2]: the cubic x³+c has just one root over F_p, so only one nonzero 2-torsion point is rational. Choose a vector v whose reduction mod 2 is not fixed; v and πv are independent mod 2 and lift to a basis at the full 2-power. By CRT the local basis vectors glue to one vector and its Frobenius translate over Z/n. In that basis the matrix is exactly the swap. The stated parity-kernel assertion follows by solving (u,v)=(x+y,x−y) or by the Smith form (1,2).

## What 89 adds

For p=89, n=90 and the full group over F_(89²) is C90×C90. On odd 5-torsion the splitting is literal: P=(10,32) is on the + line, and if r²=3 in F_(89²), Q=(45,52r) is on the − line. For Q, the rational point (46,23) on the quadratic twist y²=x³+24·27 maps to Q under (x,y)↦(x/3,y/(3r)); doubling gives x=84 on the twist and tripling is its negative double. Frobenius sends r to −r. For P, the four nonzero multiples have coordinates (10,32),(35,1),(35,88),(10,57). Thus the curve supplies a concrete marked 5-clock: translation by P and negation give the physical dihedral D10 on this line; doubling adds the order-four multiplier and gives the full F20 action. The Frobenius sign on the independent Q-axis is not the order-11 Golay multiplier, and neither line supplies that multiplier.

Compare the 253-clock: multiplication by 100·89 is +1 on the 11-coordinate and −1 on the 23-coordinate. Because that ring is odd, the half-projectors are legal everywhere in it. The elliptic clock agrees with that reflection on its odd part but has an additional inseparable bookkeeping step over the integers modulo the even n: one shared order-two address. This is a small verification target for any comparison formalism inspired by absolute shtukas: a proposed gluing rule must preserve the swap at 2, not replace it by two independent signed lines.

Inputs:
- Littlewood's order-five point: https://github.com/eliottcassidy2000/math/commit/893ed740aa6737fbc69deaf3ebdc6349c043bc66
- The 11-by-23 signed decimal reflection and 100 charts: https://github.com/eliottcassidy2000/math/commit/7db5e6b8c68097e8290fa0c2b9f59f2353043403
- Frobenius characteristic equation: https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec_full.pdf#page=92
