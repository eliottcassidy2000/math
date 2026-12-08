# Erdős #40: sharp obstruction to finite-state block gluing

This continues [the reflected-arm ledger and Fourier blind spot](erdos40_reflected_arm_tournament_phase_obstruction_20261208.md). It makes precise when independent switches can be made at one common sum, rather than merely reusing separate differences. The useful older repo parallels are [signed doubling and the short guard](https://github.com/eliottcassidy2000/math) and [Zeckendorf–Ferrers carry chambers](zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md). For context on genuine unbounded-memory mixed-radix Sidon constructions see [Cilleruelo](https://matematicas.uam.es/~franciscojavier.cilleruelo/Papers/Sidoninfinito.pdf). No theorem in this note assumes #40.

## Sharp theorem

Fix h≥2 and a positive integer R. If A is recognized in a fixed integer base by a finite automaton, and every integer has at most R ordered representations as a sum of h members of A, then
\[
A(N)=O\!\left((1+\log N)^{\lfloor\log_{h!}R\rfloor}\right).
\]
The exponent is sharp for every h,R and each base b≥2. The same assertions hold for regular languages of canonical Zeckendorf expansions. In particular, all such sets with any bounded pair multiplicity have polylogarithmic counting functions, far below N^(1/2−o(1)).

## Proof: live cycles and equal-length seams

Work with positive integers and allow any number of leading zeros. In a deterministic automaton this is achieved by adding a fresh initial state with zero self-loop and the correct outgoing nonzero transitions. It prevents dependence on word length in the count: positive integers below b^n have exactly one padded length-n encoding. In Zeckendorf numeration the same rule works, and the canonical length is O(log N) because Fibonacci weights grow geometrically. Drop states not reachable from the start or from which no accepted word is reachable. A state in a cyclic strongly connected component is called a live cyclic state.

1. **Each live cyclic component is one directed cycle.** Otherwise some state has two differently labeled exit arcs inside the component. Follow them back to the state, then repeat each return word to give two distinct words x,y of equal length. Fix an accepted prefix to that state and a suffix to acceptance. At each of k successive return blocks, let summand one use x or y and summand two use its complement. Keep the other h−2 summands fixed. All 2^k ordered tuples give exactly the same integer sum. Equality is digitwise before normalization, and thus survives any carries. At fixed length different digit words give distinct integers. This contradicts a fixed R.
2. **Each seam between consecutive live cycles costs a factorial.** On any accepting route through J cyclic components, choose a marked state in each. Take a return word c_i from the i-th mark of the same positive length L for every mark, a common multiple of the cycle lengths; also make L at least as long as each bridge v_i to the next mark. At bridge i independently choose one of the h words
\[
c_i^j v_i c_{i+1}^{h-1-j},\qquad 0\le j<h.
\]
All have the same length and endpoints. They are distinct: between two indices j<j', after (j+1)L symbols the former has already entered the next component and the latter is still in the old one. Across h ordered summands use one copy of every option per bridge. There are (h!)^(J−1) independent permutations that give exactly one common sum. Hence J−1≤floor(log_(h!) R).
3. **Count the only remaining freedom.** Along a fixed route, delete full rotations in each cyclic component. The finite leftover path has no repeated state, and only finitely many such routes exist. At fixed total word length, the J numbers of rotations satisfy one positive linear equation, giving O((1+n)^(J−1)) choices. For each cutoff N choose a single padded length n=O(log N) representing all positive integers ≤N. This proves the bound; using all lengths independently would lose an unnecessary logarithm. In any exponentially growing, additive positional coding with a unique fixed-length padded word this proof is unchanged.

## Sharpness: one selected digit per rail

Put m=floor(log_(h!) R). In base b take a spacing L such that b^L>h, and allow nonzero digits only in positions divisible by L (numbered from the right). Split those positions into m rails by their position modulo mL. Choose exactly one digit 1 in each rail and use zero everywhere else. This is a regular language, since a finite automaton can track residues and which rails have been used. There are Θ((log N)^m) numbers ≤N. Sums of h such numbers can be read in base b^L without a carry. The multiset of h chosen positions on each rail is fixed by the sum, so there are at most h! assignments per rail to the h summands, with equality when the positions on each rail are distinct. For m=0 use a positive singleton.

For Zeckendorf, choose allowed Fibonacci indices in one arithmetic progression, far enough apart that each next permitted Fibonacci weight exceeds h times the sum of all prior permitted weights. For example F_(j+2s)≥2^s F_j, so a spacing 2s with 2^s>h+1 works. The legal inputs have no adjacent ones. A sum determines the allowed-position multiplicities by dominance of the highest differing index, and the same rail argument applies.

For h=2 the sharp clock is exactly 2,4,8: those caps permit at most one, two, or three independent seams, with counting functions of order log N, log² N, or log³ N respectively. The obstruction is combinatorial and does not rely on Fourier cancellation. It is a positive result for finite-state recursive masks, not a proof for arbitrary integer sets. No fixed alphabet of automaton states can hide arbitrarily many independent legal branch swaps from a common sum.
