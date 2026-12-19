# All-precision Chan–Pak clock entry from a two-bit odd-branch argument

Write Bf(x)=x²f(x)+x(f(x+1)−f(x−1)). For an integral odd polynomial f, let its transient at stage n mean the part of Bⁿf outside the invertible stable summand, evaluated on integer arguments. Then:

- Every such polynomial's transient vanishes modulo 2^(2n+1+[n≡1 mod 3]).
- The bound is sharp for f=x at every n≥0.
- For f=x³ the exact vanishing precision is 2n+2+[n≡1 mod 3].

Consequently the worst entry time modulo 2^s for integral odd polynomials is exactly the first n with 2n+1+[n≡1 mod 3]≥s. This proves the [68-bit observation](https://github.com/eliottcassidy2000/math/blob/89d5cde9b9257334400149c5a62adc1920b87b8a/research/chan-pak-dyadic-polynomial-state-transient-through-68.md) without an argument-vector enumeration. For the two specific starts this gives a short alternative to the [exact finite-quotient third-phase calculation](https://github.com/eliottcassidy2000/math/blob/42868e35d3804d392399923b2b7581d3a0e0b590/research/gauss-chan-pak-stable-entry-exact-third-phase.md). It does not apply to unrestricted argument vectors.

## The operator is already idempotent modulo four

Use the ring of restricted integral power series (the coefficients tend to zero 2-adically). Represent an odd analytic function by its parity branches E(u)=f(2u), O(u)=f(2u+1), with

    E(−u)=−E(u),       O(−u−1)=−O(u).

Take the closed submodule of all such pairs, with coefficientwise 2-adic precision. Translation by one is bounded and the branch representation evaluates on all integers. Let Even(O) retain the even-degree monomials. On this module the operator is

    (E,O) ↦ (4u²E+4u Even(O),  C(E)+(1+2u)²O),
    C(E) = (1+2u)(E(u+1)−E(u)).

The important identity is O(u)−O(u−1)=O(u)+O(−u)=2 Even(O). Thus, on this odd analytic module, B modulo four is the projection (E,O)↦(0,C(E)+O). No general full-vector projection does this.

For clarity, form a commuting idempotent P lifting B modulo four by iterating the polynomial map X↦3X²−2X³ starting at B. The error X²−X squares at each iteration, so this converges coefficientwise in operator precision to P with P²=P; all iterates commute with B. On im P, B≡I mod 4 and is invertible by the geometric series. On ker P, B maps into four times ker P: B−P is coefficientwise divisible by four, and the module is torsion-free. A polynomial starting pair stays in the odd analytic module. Upon evaluation modulo any 2^s, P and the inverse stable action are limits of polynomials in B, eventually constant modulo 2^s. Therefore this is also the stable/nilpotent split of the finite argument-vector operator when applied to these starting states. In particular an evaluated nilpotent vector is in the stable image precisely when it is zero.

## The phase is read by two bits

For f an integral odd polynomial, write a₁ for its x coefficient. Its even branch initially has E(u)≡2a₁u mod 4. The even row of P is zero modulo four. Thus the even branch of (I−P)f is divisible by two; the odd branch is also divisible by two because for a nilpotent pair O≡−C(E) mod 4.

At round n normalize the transient by 2·4ⁿ. The resulting integral pair still lies in ker P. On that pair the odd-row relation is O≡−C(E) mod 4. Dividing the even row of B by four gives the reduced even update

    E_new = u²E + u Even(E(u+1))             over F₂,

using that E contains only odd monomials. Let e=E(1) and c be the coefficient of u in E modulo two. The update is exactly

    (e,c) ↦ (e+c,e).

Indeed the constant coefficient of Even(E(u+1)) is e. At u=1 that even part evaluates to c, since for an odd monomial of degree j the even binomial sum is 2^(j−1), odd only when j=1. The initial pair is (a₁,a₁) modulo two. If a₁ is odd its period is (1,1), (0,1), (1,0); if even it is zero throughout.

Modulo two, E on integers reads 0 at even u and e at odd u. The odd branch O≡−C(E) reads e on both parities of u. Thus the normalized integer evaluations vanish mod two exactly when e=0. In the nonzero orbit's middle phase, c=1 and the evaluation E(2)≡2 mod 4 because all other odd terms contain u³. This proves the gain is **exactly one**, with no need to compute or close a large residue-vector cycle. It proves both the universal bound and sharpness for every f with odd x coefficient.

## Cubic start (and its adjacent class)

Modulo eight, the even row of P can be evaluated using 3B²−2B³, since the next Newton correction is divisible by 16. For an integral odd start the odd branch of each positive iterate is constant mod two, equal to f(1) mod two; the even branch is zero mod two. Consequently the even branch of P f is 4u f(1) mod eight. The transient even branch at round zero is thus

    E_(I−P)f(u) ≡ 2a₁u − 4u f(1)       mod 8.

If a₁ is even, both transient branches are divisible by four. When a₁/2−f(1) is odd, the normalized pair after division by four starts again with E≡u mod two. The identical two-bit calculation now gives exact precision 2n+2+[n≡1 mod 3]. The cubic f=x³ lies in this class. If a₁/2−f(1) is even, the beginning transient is divisible by eight; this note does not classify its next phase.

The evaluation at u=2 witnesses sharpness on the full integer argument function, not necessarily at the specific scalar observation x=1. This is a statement about the ordered-cover clock behind the modular Chan–Pak construction, not a solution to exact tournament count realization.
