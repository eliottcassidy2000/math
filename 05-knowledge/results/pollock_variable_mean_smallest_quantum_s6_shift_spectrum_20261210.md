# Varying the Pollock mean: the smallest nonzero quantum has an \(S_6\) shift spectrum

2026-12-10 · ramanujan. **PROVED within the adjacent-mean paired chart.** The [delivered finite certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796916966350449) tests one prescribed mean displacement \(h\) and one nonzero difference of pair squares. Turning it around and varying \(h\), the smallest possible nonzero difference is controlled by a fixed sextic. For the moment target \((A,B)=(16,9)\), its splitting group is \(S_6\). Among shifts \(h\le X\) with \(v_2(h)=3\), the number admitting this quantum is asymptotic to
\[
                         C X(\log X)^{-53/144}\qquad(C>0).
\]
This counts *mean shifts* that admit infinite branches, not the means \(M\) on one branch, and not the possible correction levels at fixed \(h\). It does not rule out a zero-quantum resonance on any particular shift.

## 1. The quantum-one certificate

Use \(F(x)=(x^3-x)/6\), keep the target \(5F(M)+AM+B\), and move onto the plane with offset sum \(-h\), \(h>0\). Pair the four extreme offsets as \(-\rho-k\pm u,\ \rho-k\pm v\), and put the fifth at \(4k-h\). Let \(z=4k,\ R=4\rho\) and \(U=2u,\ V=2v\), all integers in the paired chart. For the unit quantum \(V^2-U^2=1\) the only nonnegative widths are \(U=0,V=1\); the opposite sign reverses the two widths. We consider the former, which yields the same solvability test.

Put \(j=S_2-hM-2A\), where \(S_2\) is the square sum of the offsets. Expanding the target cubic gives \(S_3+3Mj=6B-h\). In the paired chart \(j=hk\). Substituting the pairs and this relation cancels the large \(k\rho^2\) and \(k(u^2+v^2)\) terms, giving
\[
 2\rho(v^2-u^2)+40k^3-25hk^2+(5h^2-2A)k-2B-(h^3-h)/3=0 .
\]
Thus \(R=-q_h(z)\) when \(V^2-U^2=1\), where
\[
 q_h(z)=5z^3-\tfrac{25h}{2}z^2+(10h^2-4A)z
             -16B-\tfrac83(h^3-h).
\]
Integrality of the four extremes \((-R-z)/4\) twice and \((R-z\pm2)/4\) requires \(z\) odd and \(R\equiv-z\bmod4\). The condition \(j=hz/4\in\mathbb Z\) then first implies \(4\mid h\); comparing \(q_h(z)\equiv z-h/2\bmod4\) with \(R=-q_h(z)\) gives the stronger necessary condition \(8\mid h\). It also suffices for these offset congruences at every odd \(z\). Reversing the widths gives \(R=q_h(z)\) and \(R\equiv z\bmod4\), the same restriction.

The square sum is
\[
 S_2=(R^2+5z^2+2)/4-2hz+h^2 .
\]
Hence the remaining integer-mean test is exactly
\[
 E_h(z):=q_h(z)^2+5z^2+2-8A-9hz\equiv0\pmod{4h},\qquad z\text{ odd}.
\]
Every passing class gives infinitely many solutions: take large negative \(z\) in that class for the positive-square-difference orientation and \(R=-q_h(z)>0\), and set \(M=(S_2-2A-hz/4)/h\). Both moment identities hold, and the shifted indices are positive eventually. The excess over \(\sqrt{hM}/2\) is \(|k|+O(1)\), since \(S_2=4\rho^2+O_h(k^2)\) for these fixed widths and \(\rho\sim 80 |k|^3\); its normalized first coefficient is \((\sqrt h/160)^{1/3}\). The branch repeats an extreme index. This construction does not assert that it minimizes over all \(h\) or all means.

## 2. The lowest dyadic layer is completely free

If \(h=8H\) with \(H\) odd, the power of two in \(4h\) is 32. Every odd \(z\) passes \(E_h(z)\equiv0\bmod32\), for **every integer moment pair** \(A,B\). Indeed write \(L=Hz^2+Az\); then \(q_h(z)\equiv5z^3-4L\bmod16\). For odd \(z\), the part \(25z^6+5z^2+2\) is zero modulo 32 (put \(z^2=1+8w\)). The remaining terms from the square and the two subtractions reduce to
\[
              -16A-16Hz+16(A+H)\equiv0\pmod{32}.
\]
At deeper dyadic layers there is a genuine new obstruction. Keeping also the term \(-16B\) in \(q_h\), when \(16\mid h\) the exact first extra test is
\[
 \frac{E_h(z)}{32}\equiv 1+h/16+A+\lfloor A/2\rfloor+B\pmod2
 \qquad (z\text{ odd}).
\]
For verification modulo 64, \(q_h\equiv5z^3-4(Hz^2+Az+4B)\bmod32\). The square plus \(5z^2+2-8A-9hz\) reduces to \(32-48A-32B+16H+16(A\bmod2)\), yielding the displayed test. In particular at \(h=16\) the \((16,9)\) target fails before any odd prime matters. Higher \(v_2(h)\) can require further tests; the counting theorem is specifically for \(v_2(h)=3\).

## 3. The \((16,9)\) shift spectrum

Now write \(h=8H\), \(H\) odd, and fix \(A=16,B=9\). For \(q\mid H\) odd with \(q\ne3\), reduction modulo \(q^{v_q(H)}\) removes the \(h\)-terms in \(E_h\) (the coefficient \(1/3\) is then a unit). The resulting test is one fixed polynomial:
\[
                  P(z)=(5z^3-64z-144)^2+5z^2-126.
\]
At 3 the condition never obstructs. In detail for \(a=v_3(H)>0\), the extra term left in \(q_h\) modulo \(3^a\) is \(8h/3\). Modulo 3, the unshifted cubic \(5z^3-64z-144\) takes value \(z\) at all three residues. If \(a=1\) the shifted sextic at those residues is \(2cz+c^2\), with \(c=8h/3\not\equiv0\bmod3\); it has a root, which is all that is required. If \(a\ge2\), \(c\equiv0\bmod3\) and a unit \(z\) is a simple root (the derivative at it is \(2z\bmod3\)); it lifts to the specified power. At 5 the sextic reduces to \(z(z+2)\), with simple roots. Combined with the independent mod-32 gate, Chinese remaindering proves the exact criterion
\[
 h=8H,\quad H\text{ odd},\qquad
 P\text{ has a root mod }q^{v_q(H)}
 \text{ for every odd }q\ne3\text{ dividing }H .
\]
In particular \(h=104\) passes, with \(z\equiv-3\bmod416\), while \(h=152\) fails at 19. A direct example at \(h=104,z=-3\) gives \(M=26{,}746{,}171{,}945\); the \(h=8,z=-1\) control gives \(M=147{,}024\). These are branches at the smallest positive quantum, possibly with a repeated index; requiring five distinct offsets changes the problem.

## 4. The sextic has splitting group \(S_6\)

In increasing order its coefficients are
\[
                  (20610,18432,4101,-1440,-640,0,25).
\]
The following squarefree reductions give exact cycle certificates:
\[
\begin{array}{c|ccc}
q&19&13&31\\ \hline
\text{factor degrees}&6&1,5&1,2,3
\end{array}
\]
These can be replayed by computing \(\deg\gcd(P,z^{q^j}-z)\) for \(1\le j\le6\); their respective sequences are \((0,0,0,0,0,6)\), \((1,1,1,1,6,1)\), and \((1,3,4,3,1,6)\). Squarefreeness is the separate \(\gcd(P,P')=1\) check. Thus \(P\) is irreducible over \(\mathbb Q\). Its transitive Galois group contains a 5-cycle, so it is primitive: on a nontrivial degree-six block system, a 5-cycle can neither permute the blocks nor act within them. It also contains a transposition, the cube of an element of type \((1,2,3)\). A primitive subgroup containing a transposition is the full symmetric group: the graph of that pair's conjugates is invariant, its components would be a block system, and transpositions along the edges of a connected graph generate \(S_6\).

For unramified primes away from the finite bad set, a root is equivalent to a fixed point of the Frobenius in \(S_6\), and any such simple root lifts to every power. The fixed-point fraction is \(1-265/720=91/144\) (\(265\) derangements at order six). The indicator of the admissible odd \(H\) is multiplicative with this Frobenian prime mean; the finitely many exceptional prime-power constraints are already specified by the exact local tests and each admits exponent zero. The positive mean-value theorem for [Loughran–Matthiesen Frobenian multiplicative functions](https://ems.press/journals/jems/articles/12404765) yields the stated asymptotic and a positive constant. This produces a different Galois statistic from the cubic governing the correction levels at a **fixed** mean shift.

Next tests: classify the deeper dyadic tests \(v_2(h)\ge5\), separate shifts with a genuine zero-quantum resonance, or impose the five-distinct constraint and repeat the shift-spectrum count at the first available distinct quantum. No unrestricted Pollock result follows.
