# A golden Pell family forces a quadratic reconstruction budget with one sign layer

2026-12-12. Extends [Euler's distinction between identity testing and reconstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797060466428449). A finite squarefree example already beats the fully signed threshold by an order of magnitude. An infinite family is unconditional when prime-power layers are allowed; no squarefree Pell theorem is assumed.

Put φ=(1+sqrt(5))/2 and Y=((1,2),(2,−1)), so Y²=5I. For even k not divisible by 3, let A=F_k and C=L_k be the Fibonacci and Lucas numbers. They are odd and coprime: any common divisor has square dividing C²−5A²=4, so it is 1. The matrices

    M=(C I+A Y)/2,         N=(C I−A Y)/2

are distinct integral matrices of determinant 1, of entry height exactly B=(C+A)/2. They obey M=N mod A and M=−N mod C. Thus a bank with locally signed layers among factors of A and merely projective layers at factors of C cannot distinguish them. Since C/A→sqrt(5),

    A C / B² → sqrt(5)/φ² = (3 sqrt(5)−5)/2.

For every k=4 or 8 mod 12 one has 3|A (periodicity of the Fibonacci recurrence mod 3), so one can take the single signed layer over the power of the prime 3 dividing A and keep all other layers projective. At a power of an odd prime, use the projective lines defined as free rank-one direct summands of (Z/p^a)^2. The scalar sign comes from reducing the line coefficient mod p and taking its quadratic character when p=3 mod 4. Congruences by +I and −I imply the displayed collisions on these layers, regardless of the other frames. The projective kernel is scalar over these rings: preserving the two coordinate lines forces a diagonal matrix, and preserving their sum line makes the two diagonal entries equal.

For ordinary prime banks, k=4 gives A=3,C=7,B=5,P=21. At k=8, A=21,C=47,B=34,P=987; the signed prime 3 and unsigned primes 7 and 47 read the two matrices identically. Here the matrices are ((34,21),(21,13)) and ((13,−21),(−21,34)). These squarefree examples require no asymptotic assertion. In contrast, a full locally signed bank reconstructs once P>2B. A bank with at least one sign layer always reconstructs if P>2B²: apply the identity test to M^(-1)N, whose entries are bounded by 2B². Thus the quadratic exponent is sharp for mixed-sign banks in the prime-power architecture, up to constants.

**What the trace retains.** If M,N are candidates of common known nonzero trace h, at each odd prime-power layer where M=−N the modulus must divide h (traces are negatives mod that layer). At a signed layer allowing no −I only the plus sign is possible. Hence the mixed bank uniquely reconstructs with P>2B times the odd part of |h|; indeed the product of plus layers then exceeds 2B, and all entry differences vanish. A sharper check uses only the product of selected layer moduli dividing h. At trace ±1, a single sign layer plus projective reconstruction has the same 2B entry threshold as full local signs. This identifies directly which arithmetic mark the projective-only compression can lose.
