# The Collatz residue clock has no hidden Jordan terms

December 10, 2026. [Sawon Pratiher's residue-automaton theorem](https://arxiv.org/html/1608.03600v8) computes the characteristic polynomial of the fair-branch shortcut Collatz chain modulo \(3^a\). It does not by itself determine whether the repeated roots carry Jordan blocks. An exact Fourier cancellation shows they do not, and identifies the precise obstruction in related affine clocks. This complements the repo's [negative-cycle and blind-residue study](https://github.com/eliottcassidy2000/math/commit/473fe9f67b2a121c4cf0e8aa8a1a832c60e7c205) and refers to the fixed-window random residue chain, not to a stationary law along every deterministic positive Collatz orbit.

## Exact time clock at \(3^a\)

Let \(P_a\) act on functions on \(\mathbb Z/3^a\) by the average of precomposition with \(x\mapsto x/2\) and \(x\mapsto(3x+1)/2\), and put \(L_a=2\cdot3^{a-1}\). Let \(\Pi_a f=\pi_a(f)\mathbf1\) be the stationary projection (the stationary measure is the reduction of [Tao's Syracuse law](https://arxiv.org/abs/1909.03562)). Then
\[
 \boxed{\displaystyle
 2^{L_a}P_a^{L_a}= I+(2^{L_a}-1)\Pi_a,\qquad
 2^{k+L_a}(P_a^{k+L_a}-\Pi_a)=2^k(P_a^k-\Pi_a).}
\]
The second identity holds from \(k=0\). The least operator period is \(L_a\), since a primitive \(L_a\)-th phase occurs. In particular all stationary probabilities have denominator dividing the **single** number \(2^{L_a}-1\), not the product of the earlier level denominators. This need not assert that every individual probability has that exact reduced denominator.

Any fixed residue readout, including the blind residue \(-1/2\) in the repo's signed probe model, has transient a bounded periodic term times \(2^{-k}\) at this fixed modulus. More explicitly \(R_a=(I-P_a+\Pi_a)^{-1}(I-\Pi_a)\) gives \(\sum_{j<k}P_a^j=k\Pi_a+R_a-P_a^kR_a\). Thus the cumulative blind count is a linear stationary term plus a fixed start-dependent offset and an exactly clocked exponentially decaying remainder.

## General prime-power statement

Let \(p\) be an odd prime, let the integer \(b\) be prime to \(p\) with \(|b|>1\), and let \(c\) be prime to \(p\). Use the two affine branches \(x/b\) and \((px+c)/b\) modulo \(p^a\) and again average them. Write \(d=\operatorname{ord}_p(b)\), \(w=v_p(b^d-1)\), and \(L_j=\operatorname{ord}_{p^j}(b)\). The order is \(d\) through level \(w\), after which it is multiplied by \(p\) at each level: this follows by expanding \((1+p^w u)^p\) with \(u\) a unit, and by the corresponding unchanged valuation for exponents prime to \(p\).

The only possible nontrivial Jordan chains occur in the initial plateau \(1,\ldots,w\), at the frequencies with phase \(\omega^d=1\). For each such phase its Jordan structure there, through \(t=\min(a,w)\), has
\[
 \text{number of chains of length at least }k
   = \frac{(p-1)p^{\,t-k}}d,\qquad 1\le k\le t .
\]
Above the plateau every further contribution is semisimple, including repetitions of these plateau phases. In particular the affine clock is diagonalizable at all depths iff \(w=1\). (The eigenvalues for the averaged chain are the phases divided by 2, together with stationary eigenvalue 1.) The Collatz case is \(p=3,b=2,c=1\), where \(d=2,w=1\). As an example of the other behavior, \(p=3,b=8,c=1\) has \(w=2\); at modulus 9 each of the two phases \(+1,-1\) has one length-two chain and two length-one chains.

## Proof on Fourier layers

Work first with the unaveraged operator \(U+V=2P_a\), where \(U\) and \(V\) are the even and affine branches. Filter the space by which modulus \(p^j\) a function factors through. A primitive character \(e_k(x)=\exp(2\pi i kx/p^j)\) at level \(j\) goes under \(U\) to \(e_{k/b}\), and under \(V\) to
\[
 \exp(2\pi i\,kc/(bp^j))\, e_{k/b}\quad\text{at level }j-1.
\]
Here the phase uses inverse \(b\) modulo \(p^j\), and the lower character reduces its frequency modulo \(p^{j-1}\). The action on the level quotient is a permutation of the primitive frequencies, with \(\varphi(p^j)/L_j\) orbits of length \(L_j\).

**When the order grows by \(p\).** In one primitive orbit write \(k_i=k_0b^{-i}\). An eigenvector of \(U\) with phase \(\omega\) is the sum of its characters weighted by \(\omega^{-i}\). If \(\omega\) is already present at the preceding level, group its terms into packets with indices \(i+hL_{j-1}\), \(0\le h<p\). Their coefficients agree, and their \(V\)-images have the same lower character. Their phases differ by consecutive powers of a nontrivial \(p\)-th root of unity, because \(b^{-L_{j-1}}\equiv 1+u p^{j-1}\pmod{p^j}\) with \(u\) a unit. They cancel exactly. So this repeated eigenvector is already a literal eigenvector of \(U+V\). If the phase is new, it is absent from the entire lower filtered space; the error \(Vf\) can be removed by solving \((U+V-\omega)g=-Vf\) there. This proves the semisimple additions.

**On the initial constant-order plateau.** Between levels \(j\) and \(j-1\) with \(2\le j\le w\), each frequency orbit projects bijectively onto a lower orbit. For any shared phase, the map from its upper \(U\)-eigenline to the matching lower eigenline, after applying \(V\) and projecting, is a nonzero scalar times the lower line. The scalar, apart from a nonzero normalization and phase, is a sum of the \(d\) roots with primitive exponents \(c k_i/b\bmod p^j\). Those exponents are distinct modulo \(p\). The sum cannot vanish: a polynomial of degree \(<p^j\) vanishing at a primitive root is divisible by \(1+X^{p^{j-1}}+\cdots+X^{(p-1)p^{j-1}}\); its coefficients must then be constant across each coset modulo \(p^{j-1}\), whereas this sum has at most one exponent in each coset. Every lower orbit receives some upper orbit, so the projected map on each common phase is surjective.

For clarity, on the generalized eigenspace of \(\omega\), the adjacent associated-graded map of \(U+V-\omega\) is exactly that projection of \(V\): altering a lift by a lower-level vector adds an element in the image of \(U-\omega\) on the adjacent quotient, killed by the spectral projection. Thus on the plateau the nilpotent operator lowers the filtration and has surjective adjacent graded maps. If \(m_j=\varphi(p^j)/d\), the rank of its \(k\)-th power is \(\sum_{j\le t-k}m_j\), by surjectivity on each successive quotient and the upper bound from lowering the filtration. Taking rank differences proves the chain claim. Constants form a separate simple eigenline with eigenvalue 2. The growth-stage argument above then splits off all higher contributions.

At \(p=3,b=2\) the only plateau level is the first, and no collision yields a nilpotent term. Raising to \(L_a\) gives eigenvalue \(2^{L_a}\) on constants and 1 on their stationary complement, proving the exact matrix identity. Since \(2P_a\) is an integer matrix, the single-denominator statement follows.

This resolves an exact modular clock question and provides a repeated-prime resonance test. The period grows with depth and the constants in fixed-depth mixing may grow with it. Nothing here supplies the uniform cross-scale control needed to prove Collatz descent for every positive integer.
