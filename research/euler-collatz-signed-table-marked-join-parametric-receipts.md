# Exact signed-table receipts for whole families of marked Collatz joins

This uses [literal signed-table merger crops](https://github.com/eliottcassidy2000/math/commit/994a9358ed58987dd54c83d22843649e0f8fcb0f) and [the odd-table overlap work](https://github.com/eliottcassidy2000/math/commit/88a43f09fa16d169f4a8b0ea4d62d0fe9e3bb064). It replaces a finite sample of table agreements by a classification for every admissible lift of two fixed shortcut itineraries.

Fix the rail sign s=±1; the step is x/2 on even x and (3x+s)/2 on odd x. A length L word gives a unique start residue a modulo 2^L: inductively the next parity is toggled by moving the start by 2^i after i lower bits have been fixed, since the prefix odd multiplier is odd. Write x=a+2^L k. At time i the exact value is U_i+2^(L−i)3^(o_i)k, with U_i the reference prefix value and o_i the number of odd steps so far. The formula works as an integer identity even if the representative is zero; actual positive starts are imposed by inequalities. Use V_j, M, b and ell for the second word and write its terminal odd count o'_M.

An exact endpoint join is
```
3^(o_L) k − 3^(o'_M) ell = V_M−U_L .
```
It exists in integer lifts iff the right side is divisible by 3^min(o_L,o'_M). If it exists, all pairs are
```
(k,ell)=(k0,ell0)+t·(3^(o'_M−min),3^(o_L−min)), t∈Z.
```
The endpoints then advance together. Positive starts, each desired ascent inequality relative to its own seed, and a designated strict first descent are all linear inequalities in t and restrict it to a single integer interval (possibly empty or unbounded).

Now compare all chosen earlier time pairs (i,j), excluding the terminal pair. Each equality becomes E_ij+F_ij t=0. If identically zero, that earlier contact is unavoidable; otherwise it rules out at most one integer parameter. Consequently the lifted pairs with no earlier cross-arm meeting are either absent or **one interval minus at most (L+1)(M+1)−1 explicit integer points**. For synchronous comparison use only i=j, and the bound is the number of earlier comparisons. This computes the stated marked window property, not global orbit descent; one can add same-arm repeated vertices to the exclusion list if a simple-window definition is wanted (and increase the bound accordingly).

The actual signed table page m_i=4x_i+s records this without conflating modular contact and equality. A product cell P decomposes as P=q_i m_i+r_i. If comparing two observations of the same cell, equal residues mean q_i m_i=q'_j m'_j, not m_i=m'_j. With a nonzero common wrap, a literal same-rail meeting is equivalent to equality of BOTH residue and quotient; it then forces the moduli (hence orbit values) to agree. There is no such conclusion for zero wrap. A fixed cell may be uninformative there, so the affine receipt retains the exact carry even when a particular table crop does not.

A more useful exact quotient shortcut: whenever both quotients are known to lie in [1,B], an equal-residue false join cannot have coprime moduli both larger than B, since m_i divides q'_j. For a given pair the sharp minimum possible positive common wrap bound is max(m_i,m'_j)/gcd(m_i,m'_j), by the least common multiple. This is a deterministic no-alias certificate, not a search for integer factors of arbitrary inputs.

## Worked merge from the archive

For the plus rail the cited histories (1,3,3) and (2,4,1) in odd-hop form start at x=51+256t and y=49+256t (t≥0), and have endpoint 11+54t. The shortcut lengths are seven in each case. Their prefix slopes in t are, respectively,
```
256,384,576,288,144,216,108,54
256,384,192,288,144,72,36,54.
```
The reference values are (51,77,116,58,29,44,22,11) and (49,74,37,56,28,14,7,11). For t≥0 the only cross-arm equality is the last 11+54t: whenever slopes differ, the sole rational intersection is nonintegral or negative; equal slopes at earlier times have unequal intercepts. Thus these finite windows give a whole ray of fresh joins. The first drops are time 4 and time 2, respectively, throughout the ray. This is a calibration case, not a new Collatz proof.

The dictionary isolates three older mechanisms: the 1/8 wedge's first crossing becomes the intersection of affine half-lines, the literal signed-table articulation banks retain which carry was read, and the ragged Smith seam [joint determinant cuts](https://github.com/eliottcassidy2000/math/commit/85b726fb73d1b5073041d9f3ec5485c015566f58) cautions against trusting separate projected agreements. The missing ingredient for all starts is still a family of itinerary pairs that covers every seed with a decreasing certificate.
