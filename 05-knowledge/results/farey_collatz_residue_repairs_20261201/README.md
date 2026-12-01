# Farey loop residues: exact repair, not just balanced clocks

**Status, 2026-12-01.** All-order numerator inverse, adjacent-transfer law and Farey gcd law; finite-exact cycle and repair charts at the supplied small rungs; tournament witnesses for the small residuals. No claimed solution of Collatz, Pollock or Chan–Pak.

The continued fraction of \(\log_2 3\) identifies where the **multiplicative** clock \(3^q/2^p\) nearly closes. The exact additive closure still depends on which of the \(q\) odd steps receives each halving. This gives a concrete version of “one residue, different hidden states” and a finite example where two individually solvable prime charts have no common solution.

## 1. The hidden state and its exact inverse

Work on positive odd integers with the map \(x\mapsto (3x+d)/2^{v_2(3x+d)}\), with odd \(d\), allowing \(d<0\) on a positive cycle. Let \(a=(a_0,\ldots,a_{q-1})\) record the positive halving counts after the odd updates. Write \(p=\sum a_i\), \(S_j=\sum_{i<j}a_i\), and
\[
 D=2^p-3^q,\qquad C(a)=\sum_{j=0}^{q-1}3^{q-1-j}2^{S_j}.
\]
The affine updates give \(Dx=dC(a)\). For the left rotation \(\rho\), \(2^{a_0}C(\rho a)=3C(a)+D\); in particular \(\gcd(D,C(a))\) is rotation invariant since \(D\) is coprime to six. This specializes the classical [Böhm–Sontacchi/Lagarias formula](https://www.math.ch/norbert.hungerbuehler/publications/Optimal_bounds_for_the_length_of_rational_Collatz_cycles.pdf).

The word closes as a positive integer orbit exactly when \(\operatorname{sgn}(d)=\operatorname{sgn}(D)\) and \(D\mid dC(a)\). Indeed all the rotated numerators are odd; divisibility at one position implies it at all positions by the rotation identity. The quantities \(x_i=dC(\rho^ia)/D\) are positive odd integers and satisfy \(3x_i+d=2^{a_i}x_{i+1}\) with \(x_{i+1}\) odd, so each valuation is exact. The least possible \(|d|\) for the class is \(|D|/\gcd(D,C(a))\). If \(p,q\) are coprime the word cannot repeat, and the odd-step orbit then has primitive period \(q\), because a shorter state period would also repeat its valuation word.

There is no search to invert an exact numerator for fixed \((p,q)\). For \(q\ge2\), subtract \(3^{q-1}\), then read off \(a_0=v_2(C-3^{q-1})\); the odd quotient is \(C(a_1,\ldots,a_{q-1})\). Repeat until the last numerator must be 1, then use the remaining halving budget for the final exponent. Reject a nonpositive residual, a zero valuation, a wrong last numerator or an insufficient remaining budget. For a prescribed \(x\) and \(d\) this gives the absolute target test: invert \(Dx/d\), not a phase. If two different rooted words first differ at cumulative exponent \(S_i\), then
\[
 v_2(C(a)-C(b))=\min(S_i(a),S_i(b)),
\]
since all later terms are divisible by a strictly higher power on both sides.

## 2. One-contact repair and the Farey gcd law

A unit transfer from \(a_i\) to \(a_{i-1}\) (\(1\le i<q\), donor at least 2) raises just \(S_i\) by one and changes
\[
 C\longmapsto C+3^{q-1-i}2^{S_i}.
\]
The reverse move has the corresponding negative increment from the lower prefix level. A move across the cyclic cut is read after rotation. Thus a repair flips exactly one term, and its increment is a unit at **every** prime dividing \(D\). In particular, a legal one-unit transfer destroys all currently solved nontrivial prime divisibility conditions on \(C\) at once. Two distinct words sharing one zero chart cannot be nearest neighbors in this repair graph. For disjoint internal adjacent swaps, the prefixes affected are distinct and fixed by the other swaps; the total shift is an exact subset sum of their individual power-product weights. On the absolute integer line, even the smallest positive shift measured from the minimum of such a cube is at least \(2^{q-1}\): at any internal index \(i\), the smaller \(S_i\ge i\) and \(3^{q-1-i}2^i\ge2^{q-1}\). This sharply separates modular freedom from unit-height repair. At the same time, \(r\) such independently selectable unit increments hit at least \(\min(m,r+1)\) residues mod any \(m\mid |D|\): a proper nonempty residue set strictly grows on taking its union with its translate by a generator of \(\mathbb Z/m\mathbb Z\).

There is a separate **between-clock** rigidity. If \(u=(p,q),v=(r,s)\) are positive exponent pairs of determinant \(\Delta=ps-qr\), any common divisor \(m\) of \(2^p-3^q\) and \(2^r-3^s\) is coprime to six and satisfies \(2^\Delta=3^\Delta=1\pmod m\). Raise and divide the two equations to eliminate the other generator. In particular Farey neighbors (\(|\Delta|=1\)) have coprime loop residues, and each parent is coprime to its mediant. This explains why prime constraints can change completely when stepping between adjacent clock slopes; it does **not** guarantee a successful word at either slope.

More exactly, put \(g=\gcd(p,r)\) and choose \(A,B\in\mathbb Z\) with \(Ap+Br=g\). In the unit group mod \(m\), the two equalities are equivalent to
\[
 2^g=3^{Aq+Bs},\qquad 3^{\Delta/g}=1\pmod m;
\]
the combinations \(Au+Bv\) and \((-r/g)u+(p/g)v\) change the exponent basis by a determinant-one integer matrix. Negative exponents here mean inverses. It is the *exponent lattice*, not closeness of the two powers, that controls common primes.

## 3. Four exact charts from the attachment

For each rung the verifier enumerates positive compositions of \(p\) into \(q\) slots, quotients by cyclic rotation, and computes the least \(|d|\). It also builds the graph of cyclic nearest-neighbor unit transfers and BFSes from the balanced necklace, the cyclic gaps of the mechanical word. The established extremality of Christoffel words concerns sizes of rational cycles, not their integrality; see [Fernández–Ibáñez](https://arxiv.org/abs/2607.24844). Here the balanced word is just a canonical initial clock from which to count actual repairs.

| \(p/q\) | Signed \(D\) | Number of necklaces by least \(|d|\) | Shortest distance from balanced to divisibility chart |
|---|---:|---|---|
| \(5/3\) | \(5\) | \(5:2\) | no repair mod 5 |
| \(8/5\) | \(13\) | \(13:7\) | no repair mod 13 |
| \(11/7\) | \(-139\) | \(1:1,\ 139:29\) | 3 transfers mod 139 |
| \(19/12\) | \(-7153=-23\cdot311\) | \(23:8,\ 311:117,\ 7153:2527\) | 2 mod 23; 1 mod 311; no joint repair |

The unique repaired \(11/7\) orbit is the familiar positive \(3x-1\) odd-step cycle
\[
 17\to25\to37\to55\to41\to61\to91\to17
\]
(the negative counterpart for \(3x+1\)). Its valuation word is \((1,1,1,2,1,1,4)\); it is three transfers from the balanced word. Thus a prime denominator does **not** by itself seal off integer cycles. The next **principal** \(19/12\) provides the clean local-versus-global test: 117 necklaces solve the 23 chart, eight solve the 311 chart, and not one solves both. At \(8/5\) the double 13, \(p+q=2^p-3^q=13\), is real, but all seven necklaces require the parameter to be a multiple of 13. The balanced \(3x+13\) state is \(319\to485\to367\to557\to421\to319\). For the following principal \(65/41\), the exact residue is \(420491770248316829\); large by itself does not prove any divisibility obstruction. Approximation type matters: \(5/3\) and \(11/7\) are intermediate convergents, and the \(11/7\) repair already breaks a blanket prime-threshold interpretation.

## 4. What transfers to the tournament inverse

The tabulated small absolute residues \(5,13,139,7153\) are all Hamiltonian-path counts; explicit adjacency rows are in the verifier. The \(7153\) witness is available on ten vertices, and alternatively exact \(23\)- and \(311\)-boards multiply by ordered join. The \(13\)- and \(139\)-boards each have two physical single-arc reversals to both neighboring odd targets. The corresponding \(5\)-board cannot have its upper reversal land on \(7\), one of the excluded values. Thus having a repaired Collatz clock does not force a tournament neighbor, and a tournament straddle says nothing by itself about the integer-cycle chart.

The transferable mechanism is *compare realizable exact increments and keep their shared state*. The prior [shared-pivot Chan–Pak work](https://github.com/eliottcassidy2000/math/commit/ec9c60a1272da1f24c94ec673abe73e32145450a) finds that \(3h+2\) and \(3h+4\) read the precise exit count after deleting the pivot. In the new \(19/12\) chart, certifying each prime separately would produce a false positive; in the tournament problem the analogous failure is accepting each contact or each residue at a different witness. A candidate multi-switch tournament construction must prove both (i) that all switches coexist on one board, and (ii) that their *absolute* shift set contains the desired small digits. Even exact offset addition and full modular coverage give neither a unit-height selector nor induction on \(h\).

This also separates the role of the existing [19–20–21 geometric bridge](https://github.com/eliottcassidy2000/math/commit/97a596b39d38bf3f8f041e175e7ed3ac3cbd4f53): the numerical coincidences cue which examples to compare, while the proofs are the unit-transfer identity, invariant gcd, and common-word test. They imply no equivalence among the Platonic/Pollock bounds and Chan–Pak gaps.

Run `node replay.js` for independent exact integer checks of the finite charts, numerator recovery, transfers, admissible valuation cycles and witness boards. The numerical chart does not assume any bound on a starting value to exclude other words with the same exponents.
