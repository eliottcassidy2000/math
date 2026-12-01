# A reversible tournament branch code and its Collatz limit

**Status, 2026-12-01.** An exact code for a restricted spine of the prime-quotient tree, a finite-state failure on real tournaments, and an all-target sparsity obstruction for that spine. This is not a Collatz or Chan–Pak equivalence.

## 1. Extract a unary branch from the decomposition tree

Use two operations on a nonempty tournament \(B\).
* \(S(B)=B\to K_1\) is the linear step, appending a sink.
* \(W(B)=C_3[B,K_1,K_1]\) puts \(B\) at one vertex of a prime triangle quotient.

Retain \(P_B(q)\), the number of ways to cover all vertices by \(q\) ordered path slots with empties allowed. This is a polynomial: first select the \(j\) occupied slots, then an ordered cover by \(j\) nonempty paths. It has degree \(|B|\) and \(P_B(0)=0\), \(P_B(1)=H(B)\). The [preceding factor-tree construction](../tournament_prime_factor_classification_20261201/README.md) interprets each such coefficient as a reusable interface. The two exact operators here are
\[
 S(P)(q)=qP(q), \qquad
 W(P)(q)=q[P(q+1)+qP(q)-P(q-1)].
\]
The second is the repo's [double-cone operator](../chanpak_generic_lines_llt_20261115/README.md). To see its branches, write \(B\to x\to y\to B\). If \(x,y\) are in different slots, they leave \(q\) optional \(B\) slots and contribute \(q(q-1)P(q)\). In a common slot they can be consecutive \(x,y\) (giving \(q+1\) optional slots) or occur as \(y\to B\to x\) (forcing one formerly optional slot to be occupied). These give the two remaining contributions \(qP(q+1)\) and \(q(P(q)-P(q-1))\).

This is a small but fully specified class of Gallai trees. There is one long child at each triangle, not all possible ways to fill its three children. Linear runs of singleton padding also flatten in the canonical tree, so by a word we mean chronological use of the operations, starting at \(K_1\).

## 2. One fresh bit decodes the last branch of the polynomial tree

Starting with \(P=q\), every attainable polynomial has nonnegative integer coefficients, all of the same exponent parity, and odd \(P(1)\). This follows directly from \(S\) and
\[
 W(q^d)=q^{d+2}+2\sum_{\substack{j\le d\\ j\ {\rm odd}}}\binom d j q^{d-j+1}.
\]
In particular \(W\) adds a nonleading term and preserves exponent parity; oddness follows from \(W(P)(1)=P(1)+P(2)\).

Write the last stage of a nonmonomial word as \(S^s W(P)\), in operator order. The lowest nonzero term of \(W(P)\) supplies an exact bit:
* Odd exponents in \(P\): the lowest degree is 1 and its coefficient is \(2P(1)\equiv2\bmod4\).
* Even exponents in \(P\): the lowest degree is 2 and its coefficient is \(2P'(1)\equiv0\bmod4\).

Thus if the current lowest degree is \(d\), the coefficient mod four tells whether to strip \(q^{d-1}\) or \(q^{d-2}\). Now invert \(W\): its leading term on a monomial \(q^i\) is \(q^{i+2}\), so peel off the leading coefficient, subtract its known image, and recurse down the degrees. Terminate at a monomial, which is the initial chain. This is a deterministic inverse for the **full polynomial**. In particular the words are distinct even as unlabeled tournaments, since this invariant distinguishes them. There are exactly \(F_n\) such boards of order \(n\) (with \(F_1=F_2=1\)), because \(S\) adds one vertex and \(W\) adds two.

This is an exact analogue of the role of a fresh bit in [the Collatz parity coding](https://cecm-wayback.dcr.sfu.ca/organics/papers/lagarias/index.html), not the same map: a Collatz parity prefix is read from low residue bits of the integer; here the deciding bit is the lowest *nonzero polynomial coefficient* mod four. The tournament inverse does not exist on the value \(P(1)\) alone.

## 3. Future wraps recover the hidden state one slot at a time

For any nonempty core, the count after \(r\) pure wraps is
\[
 H(W^r(B))=r!\,P_B(r+1)+\sum_{j=1}^r a_{rj}P_B(j)
\]
for fixed integers \(a_{rj}\). To reach the top evaluation \(r+1\) starting at \(q=1\), every one of the \(r\) operators must take its \(q+1\) term; its coefficient is \(1\cdot2\cdots r\). All other terms read lower slots. Thus the sequence of heights at depths \(0,\ldots,r\) is an invertible triangular test of \(P_B(1),\ldots,P_B(r+1)\). Two cores agree under every future wrap iff they have the same cover polynomial. The full signature also gives equality under every mixed \(S,W\) word by substitution. This recovers exactly the invariant accessible to these contexts, not the whole tournament.

Concrete witness: two eight-vertex cores have slot signatures \((345,5640,45225)\) and \((345,5640,44505)\) at \(q=1,2,3\). They both give **5985** after one wrap, but after two give **118305** and **116865**. The masks and literal DP are in the replay. The hidden third slot shows up as a difference of \(2(45225-44505)=1440\). In the other direction the [two five-vertex nines](../metagraph_nines_thirteen_fibres_20261201/README.md) agree in their entire cover polynomial (degree five, with equal values for \(q=0,\ldots,5\)). This whole grammar cannot distinguish them, even at unbounded depth; a marked nonuniform contact is genuinely new information.

## 4. This reversible tree is too sparse to prove Chan–Pak by itself

Remove final \(S\)'s, which do not change \(H\). The remaining word with \(r\) wraps consists of \(r\) blocks of \(a_i\ge0\) sink steps, each followed by a wrap. Then:
* At \(q=1\), a wrap after \(a_i\) sinks grows the current \(H\) by a factor at least \(2^{a_i+1}\), since \(P(2)\ge2P(1)\) (place one whole Hamiltonian path in either slot). Thus \(\sum a_i+r\le L=\lfloor\log_2 X\rfloor\) when the final height is \(\le X\).
* At any \(q\ge1\), \(W(P)(q)\ge q P(q+1)\). The other contribution is \(q[qP(q)-P(q-1)]\ge0\), since adding an empty slot injects the smaller cover count. Iterating through the wraps gives \(H\ge r!\), with sink factors only improving this bound. In particular \(r=O(L/\log L)\).

For fixed \(r\) the possible padding vectors of total at most \(L-r\) number \(\binom Lr\). Summing for \(r=O(L/\log L)\) gives at most \(\exp(O(L\log\log L/\log L))=X^{o(1)}\) distinct heights below \(X\). This is an obstruction to a specific infinite grammar, not to broader prime-quotient constructions. Even a completely reversible address tree need not be dense in its integer readout. The next lever is to allow truly branching quotients or nonuniform marked contacts, rather than merely adding more depth to this particular spine.

Run `node replay.js` for literal small covers, exact inversion through order 12, the eight-vertex collision and the two nines.
