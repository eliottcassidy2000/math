# Prime strings, Ferrers layers, and the exact 64-gap boundary

## Compose any prime string

Read p, p³, p²qr as single, cubic, and mixed packets, with p,q,r distinct in a mixed packet. For an ordered input word scan left to right: consume four consecutive letters with multiplicities (2,1,1) if available; otherwise three equal letters if available; otherwise one letter. Store the local ordering of a mixed packet when the word itself, rather than just its product, must be recovered. The code always terminates; expansion is exact. It does not require a packet purity hypothesis. For example the word (2,7,2,13,3,3,3,11) becomes (2²·7·13), 3³, 11, with local ordering kept in the first packet. For the fewest contiguous packets replace greedy by the suffix recursion: cost at position i is one plus the minimum cost at i+ell over allowed lengths ell in {1,3,4}; use a fixed tie-break.

For a number, use a prime-labeled Ferrers diagram: column p has height v_p(N), columns ordered by decreasing height then by prime label. Each horizontal layer is the squarefree product of primes reaching that height. Multiplication adds heights prime by prime. The allowed bricks are a square, a column of three squares (p³), and a vertical domino with a square from each of two other prime columns (p²qr). For a deterministic noncontiguous encoding, while possible strip a mixed brick from column tops using a fixed prime order, then strip cubes, then singletons. Alternatively assign a memoized pure block to an arbitrarily high repeated-prime column using [Zeckendorf digits](https://arxiv.org/abs/1008.3202): express the height as a sum of nonconsecutive Fibonacci lengths 1,2,3,5,..., using the recurrence on lengths to expand pure blocks into lengths 1 and 3 (the length-two seed is two singles). The ordered word, its exponent diagram, and its Fibonacci height code are separate layers; integer multiplication itself does not remember letter order. For optimal pure mixed packings see the [previous anchor test](https://github.com/eliottcassidy2000/math/commit/b79207e4ff0c94d14bb208d7f2557a95051bf66c).

## AM–GM makes the exact global gap visible

The [norm level](https://github.com/eliottcassidy2000/math/commit/756a19e75eece5bedc489a66c981fc83c4f7fc4e) has rational t exactly when \(C=15D+64\) is an integer square, for positive integer D. Put \(v=\sqrt C>8\). The numbers \(v-8,v+8\) have arithmetic mean v, geometric mean \(\sqrt{15D}\), and are 16 apart. Exactly
\[
v-\sqrt{15D}=\frac{64}{v+\sqrt{15D}}.
\]
The gap vanishes at macro scale but the squared-mean gap stays 64. At every matching level with \(v\ge65\), v is the nearest integer to \(\sqrt{15D}\), since the difference is less than one half exactly when \(v>64.25\). The first admissible such v is 67, D=295. Also \(A(t)=(1+t)/2,\ G(t)=\sqrt t\) yield \(4(A(t)^2-G(t)^2)=(t-1)^2\), the denominator of \(D(t)\).

For odd D, v is odd and \(\gcd(v-8,v+8)=1\), as their difference is 16. Thus we have an exact prime-column criterion:
\[
D\text{ matches }\iff
15D=AB,\ A,B>0,\ \gcd(A,B)=1,\ |A-B|=16.
\]
All copies of each prime move together to one side, unlike an ordinary mixed packing. In logarithmic coordinates the two sides satisfy \(|\log B-\log A|=2\operatorname{arsinh}(8/\sqrt{15D})\); approximate balance alone is not enough. The four odd residues of v modulo 30 are 7,13,17,23, obtained by the independent signs \(v\equiv\pm8\) modulo 3 and modulo 5. Those arithmetic lanes are visible before testing any high prime.

## Local reciprocity is a sieve, not a global balance theorem

At an odd prime \(\ell\nmid30DC\), a local t match exists iff \((C/\ell)=+1\). Completing the square gives the implication in both directions; \(v=8\) cannot occur modulo such \(\ell\) when \(\ell\nmid D\), so the inverse Möbius coordinate is legitimate. Equivalently the squarefree part of \(C\), not the squarefree part of D, determines that character by quadratic reciprocity. Even D=7 and D=63 share a square class: \(15\cdot7+64=169\) is square, whereas \(15\cdot63+64=1009\) is not, and their new characters already disagree modulo 11. No fixed finite set of prime tests suffices: force \(D\equiv7\) modulo all chosen primes, so \(C\equiv169\) there, and let D grow in that progression. Only \(O(\sqrt X)\) integers up to X are matches, so infinitely many finite-sieve survivors fail the global square test. One can also quantify the dyadic condition: for matching positive D,
\[
v_2(D)\in\{0,2,4,6\}\cup\{9,10,\ldots\}.
\]
For odd v the valuation is zero. For v with valuations 1,2, or exactly 3 the difference \(v^2-64\) gives 2,4, or at least 9 respectively; for \(v_2(v)\ge4\) it gives 6. Every listed value occurs by choosing the relevant v modulo a power of 2 and synchronizing with an allowed residue modulo 15 by the Chinese remainder theorem. The value \(v=8\) gives D=0 and is excluded.

## All prime-power matches

For odd prime power \(D=p^k\), \(p\ne3,5\), the side of the coprime factorization not containing p is one of \(1,3,5,15\). The difference-16 test gives only p^k=7 (factors 5,21) or 31 (factors 15,31). If \(p=3\) or 5, the sole nontrivial partition compares \(3^{k+1}\) with 5 or \(5^{k+1}\) with 3, respectively, and neither can give difference 16. The partition with 1 does not work.
For \(D=2^k\), the valuation test eliminates all \(k<9\) except 2,4,6, of which only 6 works by substitution. For \(k\ge9\) write \(v=8w\), so \(w^2=15\cdot2^{k-6}+1\). The consecutive integers \((w-1)/2,(w+1)/2\) have product \(15\cdot2^{k-8}\). Their odd member is one of \(1,3,5,15\); the only possibilities with difference one are (5,6) and (15,16). Thus all positive prime-power levels are exactly 7,31,64,512,4096. This is independent of the Mersenne classification but uses the same multiplicative microstructure.
