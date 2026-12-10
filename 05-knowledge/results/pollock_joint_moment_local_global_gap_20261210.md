# Almost every locally possible Pollock moment pair lacks an integral realization

Write \(A=\sum y_i^2/2\), \(B=\sum y_i^3/6\) on the five-coordinate sum-zero lattice. The full local image was computed at [odd primes](https://github.com/eliottcassidy2000/math/commit/b757a5c238203b0c91adb24fc1b1a3b4467ec6bb) and [at 2](https://github.com/eliottcassidy2000/math/commit/37213d8afca1f97fe9e12978aa388ca76621d58a). The **joint** moment map fails a local-to-global principle even strictly inside its real image. Among locally admissible pairs with \(0<A\le X\), at most an \(O(X^{-1/2})\) fraction are realized by integer offsets. None of this is a counterexample to [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral), which only prescribes the scalar projection.

## A concrete everywhere-local failure and infinitely many dilates

The pair \((16,9)\) occurs over the reals and over every \(\mathbb Z_p\), but not over the integers.

- At 2, \(A=0\bmod4\) and \(B\) is odd, a regular chart. At 3, \(A=1\bmod3,\ B=0\bmod3\) is regular.
- At 5 and 13, \(A\ne0\bmod p\). At 7, \(B=2\bmod7\) but \(A=2\) is a square modulo 7. At 11, \(A=5, B=9\) and \(B^2=4\ne1=3A^3\bmod11\). At 19, 23, and 47, \(A\ne0\bmod p\). All other primes are unrestricted.
- For fixed positive \(A\) the real image is the complete interval \(|B|\le A^{3/2}/\sqrt{10}\). Indeed the sum-zero sphere is connected and sign reversal changes the sign of \(B\). At an extremum the Lagrange multiplier equation makes each offset solve one fixed quadratic. For multiplicities \(m,n=5-m\) of its two values, the ratio \(B^2/A^3\) is \(2(n-m)^2/(45mn)\), maximized by \(m,n=1,4\). Thus \(900<16^3\) puts the test pair strictly in the real interval.
- For \(A=16\), the absolute value of every integer offset is at most 5. Up to coordinate permutations and global sign, the sum-zero tuples with square sum 32 are \((-5,1,1,1,2)\), \((-4,-2,2,2,2)\), \((-4,0,0,0,4)\), \((-3,-3,1,2,3)\). Their \(B\) values up to sign are \(19,8,0,3\); none is 9. For a direct replay, loop over \(-5\le a\le b\le c\le d\le5\), set \(e=-a-b-c-d\), and keep \(d\le e\le5\) and square sum 32.

In fact every pair \((16n^2,9n^3)\) with \(n\) supported on the primes \(7,19,23,47\) is an everywhere-local integer failure. Scaling the witnesses proves local existence. If an integer tuple realized the scaled pair, any prime \(p\) dividing \(n\) would divide all offsets, by the anisotropic zero-fiber test at that prime. Dividing the offsets by \(p\) and iterating would yield an integer realization of \((16,9)\), impossible. This gives infinitely many joint counterexamples, not just a small-box artifact.

## The dimension gap

The entire residue class \((A,B)\equiv(16,9)\pmod L\), \(L=4\cdot3\cdot5\cdot7\cdot11\cdot13\cdot19\cdot23\cdot47\), satisfies the same regular local tests just given. In \(X/2\le A\le X\) and \(0\le B\le (X/2)^{3/2}/(2\sqrt{10})\), that class contributes \(\gg X^{5/2}\) real and prime-adically admissible pairs. On the other hand, every integer representation with \(A\le X\) has four free coordinates of size at most \(\sqrt{2X}\); the fifth is their negative sum. There are only \(O(X^2)\) tuples, hence at most that many distinct represented pairs. The fraction bound follows.

In particular, a sufficient global argument cannot first promote an arbitrary locally admissible pair to an integer tuple. It must allow freedom in the \(O(\sqrt M)\) candidate quadratic values available from the critical Pollock band, or use a different parameterization. This argument does not estimate how the exceptional joint fibers align along any one line \(B=K-3MA\); that alignment, not the per-prime support alone, controls the next step.

## Distant archive bridges

- [Session 35c11 on pointwise universality](https://github.com/eliottcassidy2000/math/commit/7076099468d2ff8aaee8a0b08db35d5b4ccdf4e3) prompted a pointwise local-image test rather than aggregate support.
- [The August pole-partition Hasse obstruction](https://github.com/eliottcassidy2000/math/commit/7b80f65cc73e82b7eec8ddd1488496ab69ae7d4c) checks a projected positive condition against a separate lift requirement. Here the exact lift implication fails even when every local condition is satisfied; the old theorem itself does not imply this.
- [The September joint-moment circuit audit](https://github.com/eliottcassidy2000/math/commit/e291fcc945a2f4fa3a48729ca4cab43b463a2185) suggested pricing the actual fiber rather than the two marginals.
- [The October Wronskian/Frobenius depth classification](https://github.com/eliottcassidy2000/math/commit/23a92d7e98d7cff63804fe17c699f9c255ca9439) isolates when divisibility of support differences controls lifting precision. The scaling examples here similarly depend on exact weighted divisibility, but the certificate is an anisotropic moment fiber instead of a Frobenius lift.
