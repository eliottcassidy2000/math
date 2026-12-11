# The whole-triple Golay repair lattice has 34 additional ternary defects

**Finite exact, with a proof certificate.** Use the 220 four-triple repair partitions of the twelve coordinates of the extended ternary Golay code. Let \(A\) have rows indexed by the 220 triples, columns by the 220 partitions, and entry one when the partition contains that triple. Then the nonzero Smith factors of \(A\) are
\[
                1^{[175]},\qquad 3^{[18]},\qquad 15^{[16]}.
\]
There are 11 zero factors, precisely the rational equal-degree constraints. In particular the quotient relative to the full uniform matching lattice is \(C_3^{34}\oplus C_5^{16}\). Passing to the [pair co-attendance matrix](hadamard_golay_repair_coattendance_smith_20261211.md) loses **all** 34 ternary directions and preserves the sixteen quintic ones. The statement does not concern the separate integral price of an eleven-mark Frobenius comparison.

## 1. Construct the unsigned matrix on the actual 220 partitions

Use [the \(K_5\) Golay chart](petersen_norm_R10_golay_parity_20261211.md), where the ten edge entries are \(x_i+x_j+t s_{ij}\), \(s=+1\) on a fixed pentagon and \(-1\) off it, and the two appended entries are \(\sum_i x_i+t,\sum_i x_i-t\). Generate the 729 ternary words and keep the 132 distinct weight-six supports.

Join two disjoint triples if their union is a hexad. A hexad gives a pair of signed three-errors with the same syndrome by restricting and negating its codeword on the two triples. A three-error cannot share a syndrome with an error of weight at most two by distance six; there are \(3^6-(1+24+264)=440\) remaining syndromes. Distinct three-errors sharing one such syndrome must be disjoint, again by distance six, so at most four fit. The \(220\cdot2^3=1760=4\cdot440\) three-errors force exactly four for each syndrome. Passing to projective syndromes gives candidate four-triple partitions. Two disjoint triples with the same projective syndrome determine it uniquely: their three-column spans can meet in at most one dimension since every five check columns are independent. The exact replay also constructs the packets directly: for every edge its endpoints and their two common neighbors give a four-clique partition. To verify this identification without an assumption about common neighbors, take the four representatives of one projective syndrome. They already supply two common neighbors on the edge. The replay verifies that these are the only two and that the distinct lists number exactly 220. Thus the matrix used in the calculation is built from the actual support packets; no random representative or Gram-only proxy replaces it.

## 2. A small Gram polynomial makes the Smith calculation finite and complete

Write \(G=AA^T\). Every triple lies in four packets, and two different triples occur together exactly when joined as above. Thus \(G=4I+\) the unsigned triple adjacency. The [exact replay](../../04-computation/experiments/golay_repair_triple_incidence_smith_20261211.js) verifies the following annihilator on all 220 coordinate columns using sparse integer products:
\[
                        G(G-I)(G-5I)(G-9I)(G-16I)=0.
\]
The traces of \(G^j\), \(0\le j\le4\), are \(220,880,6160,51040,460240\). Since \(G\) is symmetric, this gives eigenvalue multiplicities \(11,99,54,55,1\) at \(0,1,5,9,16\), respectively. In particular the rank is 209, exactly that of the full 3-set partition family; each column has all twelve vertex degrees equal.

Set \(L=\operatorname{im}_{\mathbf Q}A\cap\mathbf Z^{220}\). The polynomial \(q(x)=(x-1)(x-5)(x-9)(x-16)\) annihilates \(G\) on \(L\), and \(q(0)=720\). Rearranging gives \(720 L\subseteq\operatorname{im}_{\mathbf Z}G\subseteq\operatorname{im}_{\mathbf Z}A\). Hence the only candidate primes are \(2,3,5\); the maximum possible \(3\)-power is \(9\), and the maximum possible \(5\)-power is \(5\). The replay obtains modular ranks \(209,175,193\) at \(2,3,5\). At 3 it then removes the 175 unit pivots **modulo 9**, divides the remaining block by 3, and finds rank 34 modulo 3. Thus every one of the 34 missing first-digit directions has valuation exactly one, not two. This excludes all other factors without an enormous unreduced integer elimination.

## 3. Which defect survives taking pairs?

The full saturation \(L\) is the integer equal-degree lattice on triples, by [the full uniform block result](uniform_matching_complement_smith_20261211.md). Map a triple coordinate to the sum of its three pair coordinates. This sends \(A\) to the pair co-attendance matrix. The full zero-degree triple kernel surjects onto the pair zero-degree kernel by the four-cycle switch, while common degree is scaled by two. The image of \(L\) is exactly the even-degree sublattice of the saturated equal-degree pair lattice. The pair result has quotient \(C_2\oplus C_5^{16}\); passing to this even-degree image removes \(C_2\). Consequently the induced map
\[
            C_3^{34}\oplus C_5^{16}\longrightarrow C_5^{16}
\]
is surjective, kills precisely the ternary summand and identifies the quintic one. It is therefore possible for pair co-attendance to see every rational pair direction and still miss a full prime-specific obstruction carried only by triples. The next repair test is to calculate how much of the \(C_3^{34}\) can be removed by single swaps from one actual partition, keeping the full triple sidecar.
