# Level 11, the 31-clock, and five actual lifts from 55

## 1. What the triangular Fibonacci row measures

[Luo Ming's theorem](https://www.fq.math.ca/Scanned/27-2/ming.pdf) selects precisely
\[
1=\binom22,\quad 3=\binom32,\quad 21=\binom72,\quad55=\binom{11}2
\]
among the positive Fibonacci numbers. Thus their *tournament orders*, if the readout is the number of arcs, are \(2,3,7,11\). Their Fibonacci indices can be taken as \(2,4,8,10\). Do not mix the arc count with the Hamiltonian-path count: 21 is the arc budget of every seven-vertex tournament but is a path-count gap in the [Chan–Pak spectrum problem](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf). Also \(55=F_{10}=F_5 L_5=5\cdot11\), so the exact factorization naturally proposes two independent tournament blocks.

## 2. A literal induced tower, not just successive numbers

The [old marked two-contact board](../source_sink_fano_seven_divisors_20261201/README.md) really contains a 385-path subtournament in the 2695-path board. But exhaustive subset enumeration gives eight 385-path subsets of that old twelve-vertex board; **none** contains any of its fifteen 55-path subsets. Thus that particular realization cannot be retrofitted into a nested 55→385→2695 chain. This is an actual restriction of the chart, not an assertion that 55 is absent.

There is nevertheless a different nested construction, extending through **five** consecutive sevenfold lifts. For an ordered join \(A\Rightarrow B\), orient every cross arc \(A\to B\). Every Hamiltonian path goes through all of \(A\) and then all of \(B\), so the counts multiply. Independent induced extensions can be applied in any order. Here are two exact local rails; an integer row mask lists the vertices that row beats, with bit \(i\) for vertex \(i\).

| Board | Row masks of final board | Nested subset masks | Exact path counts |
|---|---|---|---|
| \(A\) | \(18,244,121,115,224,193,1,77\) | \(15,127,255\) | \(5,35,245\) |
| \(B\) | \(554,468,377,1010,609,66,1,373,625,230\) | \(55,127,511,1023\) | \(11,77,539,3773\) |

Choose the A, B, A, B, B order of lifts. The **same induced tower** then has

| Order | H |
|---:|---:|
| 9 | 55 |
| 12 | 385 |
| 14 | 2,695 |
| 15 | 18,865 |
| 17 | 132,055 |
| 18 | 924,385 |

The cell-wise replay is \(D(\{v\},v)=1\), \(D(S,v)=\sum_{u\in S-\{v\},\,u\to v}D(S-\{v\},u)\), \(H(S)=\sum_v D(S,v)\); the seven local counts above were also checked against the final masks after the search. For the earlier 12-board the 385 subset masks are \(4083,4071,4055,4023,3959,3831,3575,3063\) with vertex labels \(0,1,2,3,4,5_1,\ldots,5_6,6\); deletion checks use the same recurrence. No minimality of the new board orders is claimed. The final A and B boards have no *one-contact* extension for their respective next targets \(1715,26411\) (256 and 1024 masks checked by the one-contact cut formula); shortness does not automatically re-enter the needed signature.

Independent repetition gives a scalable but honest theorem. From any seed \(5^a11^b\) with \(a,b\ge0\) not both zero, join \(a\) copies of A's seed and \(b\) copies of B's seed. Then one induced chain visits every \(5^a11^b7^j\) for \(0\le j\le2a+3b\). In particular one can see a full period 30 of the joint clock by joining six copies of the complete 55 tower. Unbounded length here needs a varying seed. It is not an infinite tower with seed 55, nor a selector at every odd height.

## 3. Frobenius: the same cubing yields a fixed line and a doubling line

Use \(E:y^2+y=x^3-x^2\), [LMFDB 11.a3](https://www.lmfdb.org/EllipticCurve/Q/11/a/3), with rational 5-torsion and the [level-11 newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/). Its coefficients are \(a_3=-1,\ a_7=-2,\ a_{11}=+1\). Counting the reduced curve gives 5 points at 3 and 10 at 7. At 11 the node is \((8,5)\), with tangent lines \(Y=\pm X\); the split nodal curve has 11 projective points including the node and 10 smooth points. Thus \(55=T_{10}\) comes from the same index 10 at 7 and at bad reduction 11, with the readout specified. The earlier \(2\cdot3-a_3=7\), \(2\cdot11-a_{11}=21\) identity can be seen uniformly as \(p-1+\#\widetilde E(\mathbb F_p)\), **including** the node at 11. It yields the two numerical gap labels, not their exclusion. At the good prime 7 the same operation yields \(16\).

Let \(\pi=\mathrm{Frob}_7\) and use arithmetic Frobenius on the torsion. Its characteristic polynomial is \(z^2+2z+7\), so
\[
\pi^3=14-3\pi,\qquad \mathrm{tr}(\pi^3)=34,\qquad \det(\pi^3)=343.
\]
The trace 34 fills the literal Fibonacci interval \(21,34,55\); it is not the Hecke coefficient \(a_{7^3}=20\). The point counts in the first two extensions are \(\#E(\mathbb F_{49})=60\) and \(\#E(\mathbb F_{343})=310\). In particular
\[
\frac{\#E(\mathbb F_{343})}{\#E(\mathbb F_7)}
  =N(1+\pi+\pi^2)=N(-6-\pi)=31.
\]
For general \(p\) and trace \(a\) this cubic extension factor is \(p^2-p+1+(p+1)a+a^2\). At \(p=7\), asking for 31 leaves \(a=-2,-6\); Hasse rules out \(-6\). Thus the 31 factor *selects the correct trace* at 7 rather than following for every curve of that characteristic. At 3 the same formula gives 4, so the 5 points become 20 over \(\mathbb F_{27}\). The \(5\to20\) and \(10\to310\) ladders are group point counts, not moves of the quadratic clock.

Exact splitting is more informative than the norm. The two eigenvalues are distinct at both primes:
\[
\begin{array}{c|c|c|c}
\ell&\pi\text{ eigenvalues on }E[\ell]&\pi^3\text{ eigenvalues}&
\text{order of }\pi\\ \hline
31&4,\ 25&2,\ 1&15\\
11&3,\ 6&5,\ 7&10
\end{array}
\]
At 31, \(4\) has order five and \(25\) has order three. Thus cubing **kills the order-three motion and doubles on the complementary line**. Precisely one line of 31-torsion appears at the cubic extension. At 11 the determinant still doubles, but neither line is fixed or doubled. This matches the arithmetic identity \(343-2=11\cdot31\); only the 31-coordinate has a genuine fixed-line explanation. The determinant clock is exactly the normalized count \(H_j/55=7^j\) modulo \(341\). Normalization matters: every raw count on the tower is zero modulo 11.

Two further checks: since \(\#E(\mathbb F_{343})=310=2\cdot5\cdot31\) is squarefree the point group is cyclic, and modulo 31 the nonzero \(\pi\)-orbits have lengths 3, 5, 15, in counts 10, 6, 60. The prime 31 comes both from the cubic cyclotomic norm and from \(343-2\). In fact \(310-(343-2)=-31\), now a count difference distinct from, but equal to, the [quadratic clock's \(5\mapsto-31\)](20-31-341-AND-TWIN-CENTER-COLLATZ.md).

## 4. The quadratic-character split that obstructs a clock-only selector

The relation between the two Chan–Pak gaps is multiplication by 3. Modulo 11 it is a step of the seven-clock: \(3=7^4\bmod11\). Modulo 31, however, \(7=10^2\) and \(2=8^2\), but 3 is a nonsquare. Since \(7\) has order 15, its subgroup is the whole square subgroup and the gaps \(7,21\) lie on **opposite** rails. Doubling or multiplication by seven cannot carry one to the other. This gives an exact restriction on the clock model even though it is not a global Hamilton-path obstruction. The recurrence suggests keeping independent block state and genuine entrance data rather than trying to force the two gaps into a single return orbit.