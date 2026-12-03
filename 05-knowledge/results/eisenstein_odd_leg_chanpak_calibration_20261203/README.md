# Two odd-leg readings, one Eisenstein step, and no third gap at fifteen

## 1. What the root actually contains

The primitive consecutive-leg ladder is \(\mathcal T(t)=(t,(t^2-1)/2,(t^2+1)/2)\) for odd \(t\ge3\), from \(t^2=(c-b)(c+b)\). On the spectral reading for diameter-two Moore graphs, \(D(t)=(t^2+3)/4\). Thus \((3,4,5)\) means degree 3, Petersen, and \((5,12,13)\) means degree 7, Hoffman–Singleton. The degree-two graph sits on the separate **diameter** axis: \(C_{2r+1}\) is degree-two Moore at diameter \(r\); at radius two it is \(C_5\), not an extra integer first leg in the spectral ladder. Its pentagon nevertheless survives graphically in the Petersen construction (two pentagon copies with different cyclic orders, joined by spokes) and Hoffman–Singleton's pentagons and pentagrams. [Original Moore classification](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf) · [Berggren frame model](../moore_berggren_fusion_frames_63_20261202/README.md).

There is an exact local pentagon readout of the even leg. Fix an ordered two-edge path \(u-v-w\) in a diameter-two Moore graph. Each neighbor \(x\ne v\) of \(w\) is nonadjacent to \(u\) by girth five. The unique common neighbor \(y\) of \(x,u\) supplies the pentagon \(u,v,w,x,y,u\); \(y\ne v,w\) by the same girth restriction. These choices exhaust the extensions. Thus a two-edge path has \(d-1\) pentagon completions, or \(2(d-1)\) after allowing the path's two orientations. On the integral spectral ladder this latter count is the **even leg**. Equivalently each edge lies in \((d-1)^2\) pentagons, by first choosing the following adjacent edge, so total pentagons number \((d^2+1)d(d-1)^2/10\). That gives 1, 12, 1260, and conditionally 58,094,400 at degrees 2,3,7,57. This is about marked undirected cycles with an orientation of traversal, not unrestricted tournament paths. It complements the [perfect-matching contraction's even-degree interpretation](../berggren_sixth_moore_deletions_20261202/README.md).

The trace equation gives \(t(m_+-m_-)=d(d-2)\). For \(d>2\) the two irrational eigenvalues would have equal multiplicities, a contradiction, so \(t\) must be integral. From \(16d(d-2)=(t^2+3)(t^2-5)\) we obtain \(t\mid15\), leaving \(3,5,15\). At the last row \((15,112,113)\), the eigenvalue multiplicities are integral, but the graph itself remains open.

## 2. Why 7 to 21 is exactly one step on one readout

The two natural height calibrations are evaluations of the same norm:
\[
 \Phi_3(x)=x^2+x+1=N(x-\omega),\quad \omega^2+\omega+1=0,\qquad
 D(t)=\Phi_3((t-1)/2),\quad P(t)=\Phi_3(t-1).
\]
The degree calibration \(D\) gives \(7,13,21\) at \(t=5,7,9\). On that lane \(7\to21\) is \(t=5\to9\), skipping the realized count 13 at \(t=7\). The projective calibration \(P\) gives \(7\to21\) at \(t=3\to5\), the single add-two step. Both go from the underlying norm address \(x=2\) to \(x=4\). The exact multiplication is
\[
 (1-\omega)(2-\bar\omega)=4-\omega,\qquad N(1-\omega)=3.
\]
In general \((1-\omega)(x-\bar\omega)=(x+2)+(1-x)\omega\). It lands back on the fixed \(-1\) coefficient line exactly at \(x=2\). Equivalently \(\Phi_3(x+2)=3\Phi_3(x)\) for positive \(x\) iff \(x=2\). Starting instead from \(4-\bar\omega\) gives \(6-3\omega\), norm 63, which is already off the fixed-width line. In fact \(\Phi_3(x)\equiv0\bmod3\) iff \(x\equiv1\bmod3\), and then \(v_3(\Phi_3(x))=1\). Thus **no** norm address, not just the next one, gives 63, even though 63 is an actual Hamilton-path count. This is why the multiply-by-three chain cannot be iterated as a fixed-gap triple model.

## 3. The proposed 15 row fails in both meanings of height

| Reading | First leg at 7 | First leg at 21 | Height at \(t=15\) |
|---|---:|---:|---:|
| Degree \(D(t)\) | 5 | 9 | 57 |
| Projective \(P(t)\) | 3 | 5 | 211 |

**Both 57 and 211 are attained** as ordinary Hamiltonian-path totals, independently of Moore graph existence. For 57 one can multiply 3 and 19 by the ordered join, or use the seven-site board reversing just \(04,06,13\) from increasing order. For 211 reverse \(05,06,07,36,57\) on eight sites. In the [older restricted calculation](../moore_chanpak_inverse_20261129/SPECTRAL.md), 211 really is unavailable when all directed odd cycles meet in pairs. That restriction cannot be carried silently into the [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf), which counts all paths. The checker also verifies the 13 and 63 witnesses.

Here is a stronger obstruction to any proof by the arithmetic ladder alone. Since an ordered join multiplies Hamilton counts, the monoid \(\mathbb N_{\rm odd}\) minus 7 and 21 has as atoms the odd primes other than 7, the \(7p\) with \(p\ge5\) prime other than 7, and 49,63,343. The last three are already realized. Indeed prime factors other than 7 can be peeled where they do not leave 7 or 21; for a factor of 7 left unpaired with an ordinary prime, distribute remaining powers of 7 in blocks of two or three and use 63 if the only partner is a factor 3. Equivalently, with 7-adic exponent 1 the non-allowed partner numbers are precisely 1 and 3; with exponent at least 2 one may peel ordinary prime factors and write pure powers of 7 as products of 49 and 343. Thus a least new gap must be \(p\) or \(7p\) in the two remaining lanes. In particular it cannot be a multiple of 3 (the already-realized carry exceptions do not count).

**Both ladder readings are confined to heights 0 or 1 modulo 3.** In contrast, every odd prime \(p\equiv2\bmod3\) and its septuple are congruent to 2; they are in neither ladder, no matter how far it is extended. There are infinitely many such primes by Dirichlet. The abstract odd spectrum with only \(\{7,21,p\}\) removed is closed under multiplication (21 cannot be produced without its missing factor 7), contains the three known carry atoms, and still occupies every odd-compatible residue in every fixed modulus. This is not a counterexample tournament: it is a logical obstruction to inferring the proposed location from multiplicativity and residue coverage. A valid positive transfer would need to prove that real tournament realizers eliminate both lanes outside the norm strip, and also explain why a marked restriction becomes a statement about every path. That is not supplied by the surviving spectral row.

Run [check.js](check.js) in Node.js.
