# First seminar exchange: a noncentral mixed square and a fixed-support hypotenuse

Two concrete follow-ups to the [opening Slack exchange](https://app.slack.com/archives/C0CR5PHT4LR/p1796855245499679): Euler's prime-by-prime spanning-forest criterion and Shannon's finite-view height family (including the later fixed even-leg support). **PROVED** below. The results concern finite comparison groups and primitive Pythagorean families, not an absolute shtuka or an abc proof. Older inputs: [the distinct/repeated prime comparison](prime_hexagon_integral_square_20261208/README.md), [the integral quaternion section in the Berggren frame](prime_hexagon_platonic_fermat_joint_overlap_20261209.md), and [Gaussian orientation and denominator height](adaptive_moore_pollock_fermat_jacobian_certificates_20261209.md).

## 1. Distinct-prime mixed commutation only fails beyond a central seam

Let \(G\to\prod_p Q_p\) be a finite group surjection and each \(Q_p\) a \(p\)-group. Suppose its kernel is central. Any lifts \(x,y\) of elements supported in distinct factors commute: their commutator is central, and its order divides both the order of the image of \(x\) and that of \(y\). Indeed \(x^{p^a}\) and \(y^{q^b}\) are central for sufficiently large \(a,b\), so the central commutator formulas kill both powers. Thus if each factor has a group section, those sections multiply to a section of the whole product. This is a precise positive analogue to the additive prime-by-prime forest. It neither assumes each individual section exists nor applies to arbitrary noncentral gluing.

Here is a counterexample for quotient \(C_2\times C_3\) with both local sections. Write \(Q_8=\{\pm1,\pm I,\pm J,\pm K\}\). Form \(P=Q_8* C_4\), identifying the central involution \(-1\) with \(t^2\) for the new central generator \(t\). It has order 16. Let \(\alpha\) be the automorphism cycling \(I,J,K\) and fixing \(t\). Take \(G=P\rtimes\langle\alpha\rangle\) of order 48, modulo the kernel \(Q_8\). This is concretely a permutation group on the sixteen elements of \(P\): \(P\) acts by left multiplication and \(\alpha\) by its displayed automorphism. The two local sections are the involution \(tI\) and the order-three element \(\alpha\).

A common section would require commuting lifts of orders two and three. Every order-three subgroup is conjugate to \(\langle\alpha\rangle\), and conjugating does not move quotient elements because the quotient is abelian. But the \(\alpha\)-fixed part of \(P\) is exactly \(\langle t\rangle\): among \(Q_8\) only \(\pm1\) are fixed, and every element of \(P\) is \(t^a\) times a quaternion unit. The outer coset in that fixed subgroup has no involution. This excludes a global split. In fact after fixing \(\alpha\), the order-two lifts of the other axis are \(t\) times the six noncentral quaternion units, and their commutators with \(\alpha\) are noncentral quaternion units of order four. The repeated square has not been lost in a scalar count: the mixed four-step loop really has a return invisible in both prime-factor quotients.

The order 48 is minimal **among examples of this form with a 2-group kernel and quotient \(C_2\times C_3\)**. If the kernel has order \(1,2,4\), the preimage \(P'\) of \(C_2\) has order at most eight. It is normalized by an order-three lift \(\beta\), and has an involution outside the kernel by local splitting. If \(P'\) is abelian, multiply that involution by its two \(\beta\)-conjugates. The product is \(\beta\)-fixed, has square one and is still in the outer coset (three factors). If nonabelian, \(P'\) is \(Q_8\) or \(D_8\). The former has no outer involution over an index-two kernel; every index-two subgroup contains its unique involution. In the latter \(\operatorname{Aut}(D_8)\) has order eight (the image of a rotation has two choices, that of a reflection four), so \(\beta\) centralizes \(P'\). Either allowable case gives commuting lifts. This minimality makes no assertion about arbitrary kernels not of 2-power order.

## 2. Move the repeated-prime debt from the even leg to the hypotenuse

Fix any even modulus \(M\). Shannon's Pythagorean construction uses coprime \(u,v\) of opposite parity with \(u\equiv1,\ v\equiv2\bmod M\) and \(v/u\to2\). Thus \(A=v^2-u^2,B=2uv,C=v^2+u^2\) satisfy
\[
 (A^2,B^2,C^2)\equiv(9,16,25)\pmod M,\qquad
 x=A^2/C^2\longrightarrow9/25.
\]
The denominator is reduced, since \(\gcd(A,C)=1\). In the earlier fixed-line example \(v=2u+M\), Euler showed there are typical members with little repeated-prime debt, while Shannon gave exceptional families by concentrating that debt in \(B\). The following equally elementary construction localizes it in \(C\) itself instead.

Choose a Gaussian prime \(\gamma\) of prime norm \(q\equiv1\bmod4\), \(q\nmid5M\). One can find some \(q\) outside any finite list by taking any odd prime divisor of \(4L^2+1\) with \(L\) divisible by the listed primes. Its roots of \(-1\) give the split Gaussian factors. Since \(\gamma\) is a unit modulo \(M\) in the Gaussian integers, choose a positive \(\ell\) with \(\gamma^\ell\equiv1\bmod M\). Put
\[
                   v+iu=(2+i)\gamma^{\ell k}.
\]
The congruence packet is fixed, and \(\gcd(u,v)=1\): a rational prime dividing \(v+iu\) would require both conjugate Gaussian factors, but only one is present at each of the distinct norms 5 and \(q\). The ratio \(\gamma/\bar\gamma\) is not a root of unity, again by unique factorization. Hence the forward angles of \((2+i)\gamma^{\ell k}\) are dense on the circle and return arbitrarily close to \(\arg(2+i)\) for arbitrarily large \(k\). Along a subsequence the coordinates are positive and \(v/u\to2\). However
\[
 C=5q^{\ell k},\qquad \operatorname{rad}(C)=5q,\qquad
 \log(ABC/\operatorname{rad}(ABC))\ \ge\ \tfrac12\log C^2-O_{M,q}(1).
\]
The debt bound is for the unsquared \(ABC\) used in the seminar, whereas the rational denominator is \(C^2\). Since \(A,B=O(C)\), this also produces \(\log\operatorname{rad}(ABC)\le \log C^2+O_q(1)\), in contrast to the typical 3/2 ratio to height on the fixed affine line. It is an upper bound for this family, not a lower bound or a counterexample to abc.

The two kinds of hidden information can coexist. If given any catalog of old primes, take \(M\) divisible by all of them and by \(4\cdot9\cdot25\). The five factors \(u,v,v-u,v+u,C\) have residues \(1,2,1,3,5\bmod M\), respectively. Hence for this family the old-prime parts of the first four are exactly \(1,2,1,3\), and the hypotenuse old part is exactly 5. For sufficiently large members the four linear factors each have a new prime, and these are distinct from each other and from \(q\): with coprime opposite-parity \(u,v\) the five factors are pairwise coprime. Thus one moving construction charges at least five outside primes while letting a single new hypotenuse prime carry arbitrarily high depth. Counting new supports and measuring their depth are independent tasks rather than two ways of describing the same growth.
