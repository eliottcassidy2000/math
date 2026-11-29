# One extra bit: tournament covers, matrices, machines, and Collatz returns

**Proved.** The size-six black metagraph triangle can be read as a six-state matrix, local cellular update, or four-fraction arithmetic machine, with an exact state-by-state correspondence. The same arithmetic language implements the actual shortcut \(3n+1\) map as a return on a marked section. But its parity-complement analogue of the sheet exchange admits **no nontrivial positive integral Collatz cycle**. The useful common object is the state graph with its transition labels and selected return section, not the unlabeled graph alone.

This builds on the repo's [tournament/Turing/CA dictionary](../lenses_tm_ca_fractran_tournaments_20261101.md), [functional-graph and de Bruijn carrier](../graph_theory_as_common_carrier_20261013.md), and [signed black metagraph hexagon](../metagraph_directed_triads_20261129/ALL_EVEN.md).

## 1. A small dictionary with exact inverses

| What is retained | Exact encoding | What cannot be forgotten |
| --- | --- | --- |
| A labeled tournament | A Boolean adjacency matrix \(A\) with zero diagonal and \(A+A^{\mathsf T}=J-I\) over the integers | Isomorphism means simultaneous row/column permutation, not arbitrary similarity. |
| Any labeled directed graph, even with loops | Two indexed ports \(L_i,R_i\) per state. Orient \(L_i\to R_j\) iff the transition bit \(i\to j\) is 1; use a fixed linear orientation inside each side. Read just cross arcs in the designated direction. | The ports and pairing are part of the encoding. An arbitrary unmarked graph's automorphism group cannot always be reproduced by a tournament: a tournament admits no nonidentity involution and hence has odd automorphism order. |
| A finite group | Its Cayley diagram marked at 1, with one directed edge of color \(g\) out of \(x\) going to \(xg\), for **every** \(g\) | This recovers the multiplication table by identifying each color with its destination from 1. Forget all colors and labels and the graph is simply complete with loops. |
| A deterministic machine | Configuration graph with one outgoing edge where a step exists; an equivalent matrix for finite state sets has one 1 per live row | A finite transition table is not necessarily a finite configuration graph: tape, counters, or visited sets may be unbounded. |
| An ordinary single-tape machine | A radius-one CA on one-head configurations: store the current tape symbol and an optional head/control state in each cell. Old head writes locally and offers the new control state to its one destination. The destination reads that offer from one of its three old cells. | This is an exact one-step conjugacy on the legal configurations. Claim nothing about multiple-head or illegal starts; assign their rule arbitrarily. |

For a tournament Hamiltonian path, the adjacency matrix on vertices alone counts walks and forgets whether a vertex has been used. Retain a visited-set register. The state graph \((S,v)\to(S\cup\{w\},w)\) is allowed if \(w\notin S\) and \(v\to w\); initialize all singleton states and accept at \(|S|=n\). Accepting runs and directed Hamiltonian paths are in literal bijection. Its adjacency is nilpotent because every transition adds one vertex. The counting algorithm is the resulting transfer on the Boolean subset lattice, not an assertion that ordinary matrix powers count simple paths. A Turing machine can enumerate this finite certificate set, and the CA above can reproduce its run.

## 2. Work one actual loop through every representation

In the [order-six census](../metagraph_directed_triads_20261129/ALL_EVEN.md) the black triangle on paired classes has one-side masses \(15\to31\to19\to15\), with sheet signs \((+,-,+)\) for a choice of labels. Rename the sheets at the third node to move the exchange to the final seam, giving \((+,+,-)\). The mark is the same physical double cover; only the coordinates change.

For a directed graph with two kinds of transitions, let \(A_0,A_1\) count arcs preserving and exchanging a sheet. The lifted matrix and its splitting over characteristic zero are
\[
    \widetilde A=\begin{pmatrix}A_0&A_1\\ A_1&A_0\end{pmatrix}
      \sim(A_0+A_1)\oplus(A_0-A_1).
\]
These are the equal-sheet and opposite-sheet subspaces, the two characters of \(C_2\). This is the directed walk version of the [signed 2-lift calculation](https://doi.org/10.1017/S0963548304006509). It gives \(\mathrm{tr}(\widetilde A^k)=\mathrm{tr}((A_0+A_1)^k)+\mathrm{tr}((A_0-A_1)^k)\), with traces taken after taking the matrix powers. If the base is functional, a cyclic orbit of length \(k\) lifts to two length-\(k\) cycles for positive sign product and one length-\(2k\) cycle for negative product. On the marked triangle the ordinary determinant factor is \(1-z^3\), the signed one \(1+z^3\), so the lift has \(\det(I-z\widetilde A)=1-z^6\). Dropping the signed factor would not predict the true first return.

A radius-one cyclic CA writes this in three cells. Give each cell two token channels and a static seam bit. At the next step each cell copies the channels of the cell on its left, swapping them if that source's seam bit is 1. The rule is local and homogeneous on the enlarged alphabet. With exactly one token, the update is the six-state lift. A finite tape controller can store the position and channel directly.

In arithmetic, use source-position primes \(5,7,11\) and sheet primes \(2,3\), with exactly one of each. The first-applicable fraction list is
\[
                    7/5,\quad 11/7,\quad 15/22,\quad 10/33 .
\]
The invariant six-state set runs
\[
                  10\to14\to22\to15\to21\to33\to10.
\]
Here the two channel states are distinguished by unique factorization. Even the generalized Collatz-like rule on the entire domain agrees with the fraction program: the first reduced denominator dividing the current integer is determined by its residue modulo 2310, the denominator LCM. This is a residue-selected affine map (in this case with zero offset); a residue with no eligible fraction is a halt. This does not identify it with the ordinary \(3x+1\) problem.

## 3. Actual Collatz as a marked FRACTRAN return

For the shortcut \(T(n)=n/2\) when even and \(T(n)=(3n+1)/2\) when odd, a particularly small machine uses states \(A,B,E_0,E_1,O_0,O_1\). Encode \((s,n,k)\) as \(p_s 2^n3^k\), with state primes \(5,7,11,13,17,19\) in that order. The marked section is \(p_A2^n\) for \(n\ge1\), i.e. no scratch factor 3.

* At \(A\), consume one unit of the \(2\)-exponent and go to \(B\) if possible, else go to \(E_0\).
* At \(B\), consume one more unit if possible, add one to the \(3\)-exponent and return to \(A\). If the counter is empty, put two units into the \(2\)-exponent and go to \(O_0\).
* In the even phases \(E_i\) consume a scratch unit and restore one unit of the \(2\)-exponent; in the odd phases \(O_i\) consume a scratch unit and restore three. Alternate the two phase labels so that the state prime cannot cancel out of the fraction's denominator. When the scratch is zero, jump to \(A\).

The first four fractions are \(p_B/(2p_A),p_{E_0}/p_A,3p_A/(2p_B),4p_{O_0}/p_B\). For each \(E_i\) use \(2p_{E_{1-i}}/(3p_{E_i})\) before \(p_A/p_{E_i}\); for each \(O_i\) use \(8p_{O_{1-i}}/(3p_{O_i})\) before \(p_A/p_{O_i}\). All denominators are shown reduced. State primes ensure that only the two rules of the present state can apply. There are **12 fractions**.

After \(\lfloor n/2\rfloor\) pairs the scratch remembers that quotient; consuming a remaining single unit distinguishes odd from even. Thus the first return to the marked section is exactly \(p_A 2^{T(n)}\), in \(3\lfloor n/2\rfloor+2\) elementary steps when even and \(3\lfloor n/2\rfloor+3\) when odd. Previous visits to \(A\) have nonzero scratch. This is a conjugacy of the return map, not a one-step speed equality. It refines the earlier [PRIMEGAME/Collatz programming comparisons](../machines_automata_fractran_tournaments_dictionary_20261101/README.md) without asserting universality of the usual Collatz rule.

## 4. Where the sheet analogy really meets a Collatz obstruction

The word of the first \(m\) parities of the shortcut \(T\) is a bijection with residues mod \(2^m\), by the [Bernstein–Lagarias parity conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf). A direct check is to compose the matrices
\[
         M_0=\begin{pmatrix}1&0\\0&2\end{pmatrix},\quad
         M_1=\begin{pmatrix}3&1\\0&2\end{pmatrix},
      \quad M_{w_{m-1}}\cdots M_{w_0}
           =\begin{pmatrix}3^s&C\\0&2^m\end{pmatrix}.
\]
Here \(s=\sum w_i\). The product is exact on the word's cylinder, and the residue solving \(3^sx+C\equiv0\bmod2^m\) is unique; backwards the branch inverses in \(\mathbb Z_2\) are \(2y\) and \((2y-1)/3\). For the \(m\) free tiles of a fixed Hamiltonian frame, this is a literal image of every tiling as a distinct parity cylinder. Tile complement becomes parity-bit complement. But at finite precision the shift-appending successor is a **de Bruijn graph with two choices**, not a deterministic map on residues. The appended bit and eventual integrality are missing. This is the [repo's de Bruijn lens](../graph_theory_as_common_carrier_20261013.md) with a concrete return test.

Suppose a symbolic return of length \(k\) exchanges the two parity sheets, so the infinite period is \(w\bar w\), where \(\bar w\) complements all bits of \(w\). Its candidate starting value is the unique rational 2-adic value \(C/(4^k-3^k)\); the matrix fixed point does realize that parity word, since the denominator is odd and the inverse branches are valid. But **no such symbolic sheet-exchanging cycle can produce a positive integral cycle other than \(1\leftrightarrow2\)**. Indeed in a positive cycle of length \(2k\) the \(k\) odd inputs would have to satisfy
\[
                     \prod_{\text{odd }x\text{ on the cycle}}(3+1/x)=2^{2k}=4^k .
\]
Each factor is at most 4, with equality only at \(x=1\). Thus at every odd position the input is 1, forcing the ordinary cycle. There are consequently exactly two positive-integer lifts among the \(2^k\) choices of \(w\) for odd \(k\) (the alternating words), and none for even \(k\). More generally any nontrivial positive Collatz cycle must have **more than half odd positions**, by the same product inequality. This puts an exact integer obstruction on copying the metagraph's sheet exchange into ordinary Collatz.

## 5. A legitimate halting comparison with Chan–Pak

The [repo's Chan–Pak counterexample machine](../chanpak_cofactor_contradiction_20261123/README.md) works because a fixed putative count \(H\) really has a finite decision bound. An elementary version: split a tournament into its ordered strongly connected components and remove singleton blocks, which contribute a multiplicative 1. Each remaining block's size is at most its path count, by cutting a Hamiltonian cycle in every position; the product of these counts is \(H\), and for counts at least 3 the product bounds their sum. Thus any \(H>1\) that occurs has a witness on at most \(H\) vertices. Stronger repo bounds are available, but even this suffices. Enumerate allowed targets and exhaust the bounded tournament search at each: the machine halts iff an additional hole exists. A search for a counterexample to termination of ordinary Collatz does not have a comparable finite test for an arbitrary given starting value. Encoding both in the same machine language does not make the two quantifier problems equivalent.

**Replay**: `python3 -B replay.py` checks the six-state diagram and CA update, 12-fraction returns through \(n=256\), the exact rational parity lifts through \(k=10\), and the tournament's visited-mask counting machine.
