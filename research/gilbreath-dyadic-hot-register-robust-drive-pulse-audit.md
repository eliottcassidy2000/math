# A fault-tolerant pulse audit at dyadic binary-prefix length

The [weighted fold for a known drive](https://github.com/eliottcassidy2000/abstract-structures/blob/6bb58a082680be49e0cea393344ef6455c0a718c/abstract-concepts/pascal-coset-weighted-fold-and-cooling.md) minimizes cooling pulses over the unknown initial binary prefix. Here also allow up to e false drive bits, and keep the original first-hit question. With k a power of two binary predecessors (the hot register is at depth k+1), the robust minimum needs O(T(e+1)) operations for a T-step cutoff. This is a joint minimum over the initial state and true drives consistent with the received tape, not the minimum for a single repaired drive.

Index the pulse word y₀,…,y_(T−1) and the T−k drive constraints b₀,…,b_(T−k−1), assuming T>k. The recurrence Δ^k y=b becomes

    y_i + y_(i+k) = b_i

in F₂, since k is a power of two. Thus each residue lane modulo k is a path; the drive is an edge label and the pulses are vertex labels. For a putative true pulse word, the fewest necessary drive corrections is exactly the number of edges whose endpoint XOR differs from the recorded label. No additional constraint is imposed on the first vertex of any lane because the first k pulses are freely specifiable.

## Dynamic program

Process the lanes in succession, including each lane's vertices in order. Maintain the least total pulse cost for each exact error count 0,…,e and each value of the last vertex bit. At a lane start, minimize over the previous last bit and freely append either initial bit, adding its pulse cost and no error. At any other vertex, extend each previous bit by either new bit; add one error precisely when the observed edge label disagrees with their XOR, and add the cost of the new pulse. Keep the lower entry for matching new states. At the end minimize over all error counts at most e and both last bits. This takes O(T(e+1)) time and O(e+1) working memory for the value; backpointers recover a drive and upstream state witnessing sharpness. For the ordinary cooling question use unit pulse costs and compare the result with H−1. Arbitrary position-dependent pulse costs work as well.

There is a simple sharp warning against subtracting e from the known-drive guarantee. The minimum number of drive changes that makes **zero** pulses possible through T is exactly the number of observed ones in the T−k constraints: the zero pulse word forces a zero true right-hand side, and is feasible from a zero initialization. In a single lane of length 2m, observe exactly one drive-one on its middle edge and zeros on every other edge. The exact clean minimum is m pulses (the two halves must be opposite; either orientation works). One wrong drive bit reduces the guarantee to zero, for arbitrarily large m. This shows why the phase-and-error state in the dynamic program cannot be replaced by a fixed charge per false bit.

The path with unknown initial label is dual to the [one-fault cut audit](https://github.com/eliottcassidy2000/math/blob/7ccf22d23f8e2eb47bde349af33fd91cd955930f7/research/one-fault-cut-audits-lift-from-bits-to-all-binary-vector-groups.md): the graph tells where a defective edge label can change all later vertex bits. No assertion is made that actual consecutive primes have such forcing or that their upstream registers reach this one-hot regime.
