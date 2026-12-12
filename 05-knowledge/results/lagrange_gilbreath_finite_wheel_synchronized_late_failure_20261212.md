# One finite multiplication table can hide arbitrarily late Gilbreath failure

**Proved obstruction for a surrogate model.** For any fixed finite prime wheel there are two increasing sequences, each starting with an even integer followed by an odd integer one larger, with the same residues term by term on the wheel and bounded gaps depending only on the wheel. All their odd terms pass the wheel sieve. One sequence has Gilbreath edge 1 forever; the other has a first failure at any sufficiently late prescribed row. Their unweighted comparison tournaments, their entire parity triangles, and all initial unit-ratio multiplication tables on the wheel agree. The even starting integer is not required to be 2 and the other terms are not asserted prime. Thus this refutes a specific sufficiency claim about *unaugmented* modular tables, not Gilbreath's prime conjecture.

This gives an explicit paired deterministic control for the [absolute-difference and tournament archive](forest_20260926_gilbreath.md), alongside the prime-specific obstructions isolated by [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1). In particular the missing integer information is not forced back by waiting longer with the same fixed wheel.

## A wheel-compatible binary-safe ramp

Let \(W\) be the product of the wheel's odd primes, taking \(W=1\) for an empty odd wheel. For every \(p\mid W\) choose \(A\bmod p\) for which \(1-4A\) is a nonsquare. Such choices exist, \(A\ne0\bmod p\), and CRT makes them simultaneous; require \(A\) odd and positive as well. Then \(A+j(j+1)\) is a unit modulo every wheel prime for every integer \(j\), since a zero would give \((2j+1)^2=1-4A\). It is also odd.

Start the sequence at \(A-1,A\). After that choose normalized gaps
\[
 g_i=\min(i+1,W),\quad i=0,1,\ldots ,
\]
so the physical gaps are \(2g_i\). The ramp visits \(A+j(j+1)\) through \(j=W\), and the subsequent plateau of gap \(2W\) stays in a single reduced residue class. Both sequences will share this ramp and all but one gap of the plateau. For a wheel with prime powers the same construction works by replacing \(W\) by the odd modulus itself; only the nonsquare condition at each prime factor is needed to pass the unit sieve.

In first-gap-row coordinates the left entry is 1 and the remaining row is \(2g_i\). The normalized tail \(g\) has first entry 1 and \(Dg\in\{0,1\}^{\mathbb N}\), where \(D\) is adjacent absolute difference. The binary alphabet is closed under \(D\); thus the first normalized tail value never exceeds 1. The leading 1 in the unnormalized triangle remains 1 under an adjacent value 0 or 2. This proves the first sequence is safe forever.

## A late defect with all the same modular labels

Choose the first altered normalized gap after an arbitrarily long part of the plateau, and replace that one \(W\) by \(3W\). All subsequent original entries are shifted forward by \(4W\); take subsequent gaps again equal to \(2W\). All gaps are at most \(6W\), and termwise values agree modulo \(2W\). To include a larger prescribed dyadic precision in the initial labels, one can take \(W\) a multiple of that dyadic precision as well as the odd moduli: the proof of the ramp and wall still works, while every odd term remains a unit at 2.

Let \(w\) be the finite word of normalized gaps preceding the alteration, of length \(n\ge W\). Write \(c_i\) for the rightmost entry of \(D^i w\), \(0\le i<n\). Appending a value \(x\) leaves exactly one new entry in each successive row; it starts at \(x\), then is updated by \(z\mapsto |z-c_i|\). Here \(c_0=W\), all \(c_i\) with \(i\ge1\) are binary, and a suffix of at least \(n-W+1\) equal plateau letters makes \(c_i=0\) for \(1\le i\le n-W\). Therefore \(\sum_i c_i\le 2W-1\). For \(x=3W\) no reflection occurs along this new right edge: even the final entry is at least \(W+1\). The new normalized apex is therefore at least 2.

All earlier left entries depend only on the common prefix and are safe. Precisely, if the first-gap row is indexed by time 0, then the changed normalized tail apex is \(D^n(w\,3W)_0\), and the original leading entry first fails at time \(n+1\), with value at least \(2W+1\). Since \(n\) can be arbitrarily large, the first-failure time can be delayed arbitrarily without increasing the gap bound at a fixed wheel.

Because the sequences are increasing, their scalar comparison orientations are the same transitive tournaments on every prefix. Because the inputs agree modulo an even wheel, the entire binary parity triangles agree. All positionwise products and quotients of unit classes agree on the wheel as well. What differs is the discarded integer lift at one gap: the marked folded dynamics can turn it into a large odd edge after a long plateau. This does not rule out using actual consecutiveness of the primes, a growing modulus, uniformly bounded lifts, or tournament marks that retain such lift information.

**Audit.** Checked the full finite difference rows, the exact time of first failure, and the wheel exclusions on 72 safe/defect fixtures, over six wheels and plateau delays through 128.
