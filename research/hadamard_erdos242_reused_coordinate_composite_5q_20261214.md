# A seed-free composite least-residual family with a reused prime coordinate

The [3q family](https://github.com/eliottcassidy2000/math/commit/3a7bb506cf19d934b9fec5ad53223275f7a5583c) can take q as a fresh CRT coordinate. Here is a **5q family** in which q already belongs to lower rows, and simply deleting that shared coordinate would be wrong. It uses the [neutral phase](https://github.com/eliottcassidy2000/math/commit/b681b88fcd74c58e1da0bbedf037f15234374fe9) and the [mixed two-exit rule](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb).

**Theorem (conditional on Dickson).** Let q>704 satisfy q≡11 mod 16 and q≡2 mod 11, with q, A=(q+1)/4 and B=(q+45)/8 all prime. Then infinitely many prime inputs p≡1 mod 840 have least positive residual exactly 5q. Infinitely many q satisfy these three primalities under the same conjecture; without that first invocation, q=1531 with (A,B)=(383,197) already meets the parameter hypotheses, giving the fixed residual 7655 conditionally.

## Mark the three exceptional lower rows

Put m=5q and b=q+44. Take L₀ to be the lcm of 840, m+1, all a(a+1) for positive a<m with a≡3 mod 4 except a=q and a=4q−1, and the additional factor 4q−1. Then q∤L₀: in the lower list the only multiple of q is q, and the only a with q|a+1 is 4q−1. Write P=1+L₀ n. Fix n modulo q² so that P≡−44 mod q and v_q(P+b)=1 (exactly one lift is prohibited). Then P≡−44 mod m, because P≡1≡−44 mod 5.

Impose primality of P and the following lower-row cofactors:
- For ordinary a outside {q,b,4q−1}, impose T_a=(P+a)/(a+1). Their fixed factors (a+1)/4 are Jacobi-positive mod a, T_a≡1 mod a, and P≡1 mod a, so both exits fail.
- At a=q, keep A and impose T_q=(P+q)/(q+1). Modulo q it is −44, a nonsquare: (11/q)=−(q/11)=1 as q≡2 mod 11, so (44/q)=1 and (−1/q)=−1. The fixed ratio set S for A consists of {1,4,1/4} mod q. For the mixed box, the two exits miss because 44∉S: its complete ratio set is S union (−44)S union (−44)⁻¹S.
- At a=b, keep (b+1)/4=2B **and one copy of q**, imposing T_b=(P+b)/(q(b+1)). This is an integer on the chosen progression and T_b≡q⁻¹ mod b. Here (q/b)=−(b/q)=−1 by Jacobi reciprocity. The ratio set S of the fixed factor 2B has residues given by products of {1,2,1/2} with {1,8,1/8}, since B≡1/8 mod b. The whole ratio set is S times the powers q^j for −2≤j≤2. Only odd j can hit −1, but −q≡44 mod b and 44∉S (clearing denominators, b>704). Both exits again ask for −1 because P≡1 mod b.
- At a=4q−1 impose primality of X=(P+a)/4 itself. It is q mod a, with Jacobi symbol +1 (apply reciprocity to a≡−1 mod q). This row is Jacobi-positive and P≡1 mod a, so fails.

For every testing prime other than q, choose the free parameter so n≡0 modulo that prime; all these forms are then units there (the values are 1, 1/q, or q). At q, ordinary numerator roots would require a≡44 mod q, whose only lower representative in the list is b, exactly the row where q was taken out and valuation fixed. P, T_q and X are units at q as well. All forms are linear with distinct rational zeroes in P (one zero per row), so the tuple is admissible. At m, F=(m+1)/4 divides (P+m)/4 and 11 divides F by q≡2 mod 11. Their divisor ratio 11/F≡44≡−P mod m opens the side exit. Dickson yields the claimed least residual.

Finally the first-stage q tuple is q=123+176t, A=31+44t, B=21+22t. All are odd. At 3 take t≡2; at 11 all three are nonzero; every other prime has at most three roots to exclude. The three forms are admissible, so a separate Dickson invocation supplies infinitely many parameters. None of these conditional infinitudes is an unconditional claim. The point of b is the exact repair of the shared q coordinate, rather than a fresh-coordinate argument.
