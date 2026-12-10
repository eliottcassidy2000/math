# Exactly which valuation profiles can give the same dyadic scalar law?

December 10, 2026. Euler's [five-weight collision](https://app.slack.com/archives/C0CR5PHT4LR/p1796904256408849) shows the entire distribution can forget the valuation multiplicities. This gives a complete finite criterion for two *specified valuation profiles* to admit any common law, and an example requiring twice the smallest multiplicity move suggested by amplitudes alone. As before each weighted copy of \(X^2+YZ\) uses independent Haar inputs.

For a profile \(m=(m_b)_{b\ge0}\) with finite nonempty support, put \(B=\{b:m_b>0\}\). At a conductor level \(j\ge1\) with \(j-1\notin B\), define the active counts and moment
\[
 C_j=\sum_{b<j-1}m_b,\qquad A_j=\sum_{b<j-1}b\,m_b,\qquad
 O_j=\sum_{\substack{b<j-1\\j-b\ {\rm odd}}}m_b .
\]
Profiles \(m,m'\) admit positive integer weights with the same law **if and only if**:
1. Their occupied levels \(B\) agree.
2. For every visible \(j\) (those with \(j-1\notin B\)), the three readings
\[
 (1-3j)C_j+3A_j,\qquad C_j\bmod2,\qquad O_j\bmod2
\]
agree.

It suffices to test through \(\max B+3\), since by \(\max B+2\) all slots are active, the magnitude exponent is affine in \(j\), and the parity readings repeat every two conductors. In the sufficiency direction it is enough to choose every odd part from \(\{1,7\}\). This is an existence criterion for weights realizing a profile collision, not a claim that all choices of odd parts give the same law.

## Proof and construction

Use the [exact primitive coefficient](paley_legendre_arbitrary_weight_dyadic_register_criterion_20261210.md). Its zeros give precisely the occupied levels via \(j=b+1\), and at a visible level the squared magnitude is \(2^{(1-3j)C_j+3A_j}\). Let \(U_j\) be the mod-8 sum of odd parts over active odd reduced conductors \(j-b\), and let \(V_j\) be the mod-8 sum of their \(\chi_4(u)\) signs over active even reduced conductors, using the even subset for \(V_j\). The unit phase is \(e_8(aU_j+\chi_4(a)V_j)\). Two phase functions agree iff
\[
 U_j+V_j\equiv U'_j+V'_j\pmod8,\qquad U_j\equiv U'_j\pmod2.
\]
For necessity test \(a=1,5\); for sufficiency, \(a-\chi_4(a)\) is always a multiple of four, which reduces any other phase comparison to these two. Reducing the first invariant mod 2 gives \(C_j\bmod2\), and the second is \(O_j\bmod2\).

For the constructive reverse implication, break the occupied levels into maximal consecutive runs. At every visible level the active multiset consists of *whole* runs: an intermediate probe inside a run would be at a forbidden conductor. Every run has a visible level immediately after it becomes active. Hence the parity of total multiplicity in each run agrees for the two profiles, by subtracting successive \(C_j\bmod2\) at these cuts. Assign \(+1\) and \(-1\) as odd-part labels at will inside each run, with common sum 0 if its total size is even and 1 if odd. Use positive odd part 7 to realize label \(-1\). Here both the unit mod 8 and its \(\chi_4\) sign equal the assigned label. Thus \(U_j+V_j\) is the sum of those same run readings, not just the parity, at every visible conductor. The prescribed \(O_j\bmod2\) gives the other phase invariant. All primitive coefficients now agree, proving equality of laws.

## A gap can force a phase toll: 13 by energy, 22 by law

Take the four occupied levels \(0,1,3,4\), or any common translate. Write the profile difference as \((a,b,c,d)\). The one intervening visible conductor \(j=3\) requires \(-8a-5b=0\). The terminal two magnitude readings require \(a+b+c+d=0\) and \(b+3c+4d=0\). Thus the magnitude-invisible lattice is
\[
 (a,b,c,d)=k(5,-8,4,-1),\qquad k\in\mathbf Z.
\]
The smallest distinct energy-equivalent profiles have 13 entries per list: four occupied slots plus nine moved entries. For example \((6,1,5,1)\) and \((1,9,1,2)\) work. But \(O_3\) reads the parity of the level-zero multiplicity, so an odd \(k\) cannot be hidden by *any* odd parts. An even \(k\) satisfies both parity tests at every visible level and hence can be hidden. The smallest genuine law collision on this support has \(4+18=22\) weights per list:
\[
 (11,1,9,1)\quad\text{versus}\quad(1,17,1,3).
\]
To construct them explicitly, at each occupied level take one unit 1 and balance all remaining units in pairs \((1,7)\). The squared-magnitude exponents at \(j=3,6,7,8\) are \(-93,-278,-344,-410\), with the two phase readouts also equal, as checked by direct integer packet evaluation. All higher conductors follow the affine magnitude and parity recurrence. If the two length-two runs are separated by two or more holes instead, two visible readings after the first run determine both its count and its valuation sum, so no ambiguity on those four occupied levels survives.

The five-weight minimum has a stronger support restriction as well. With five weights a magnitude collision must redistribute two extra slots over exactly three occupied levels (the other occupancy sizes recover the multiplicities from count and sum). The only moment collision is a pair of extras on the ends versus two on the middle of an arithmetic progression. If the low and middle levels are separated by a hole, the first one is read alone as it becomes active. If they are consecutive but there is a hole before the high level, the intervening magnitude probe for the first two changes by \(-8+2\cdot5=2\). Hence the occupied progression must consist of three consecutive levels, as in Euler's example.
