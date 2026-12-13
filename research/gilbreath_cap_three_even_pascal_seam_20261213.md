# The even sheet has an exact Pascal seam after a cap-three restart

Take \(D(a)_i=|a_{i+1}-a_i|\) and any finite cone whose starting integer row lies in \(\{0,1,2,3\}\). Write \(p_s(i)=D^s(a)_i\bmod2\), and \(h_s(i)=\lfloor D^s(a)_i/2\rfloor\). The [odd-strand theorem](https://github.com/eliottcassidy2000/math/commit/42bc26d62b1508e5b90c7a9a1b6106b70c8849bf) handles height 3 by tracing a unique odd strand and testing its even siblings. This note supplies an exact, different read for height 2: the even ancestry is a full Pascal cone down to **one flat parity seam**, not a set of competing routes.

## Find the seam from one edge of the parity triangle

For an even target \((t,i)\), let \(s\) be the largest level \(0\le s<t\) with \(p_s(i)=1\), or use \(s=0\) when there is no such level. Every ancestor row strictly above this seam, i.e. at levels \(s+1,\ldots,t\), is all even inside the cone. The seam at \(s\), of length \(t-s+1\), has constant parity: all odd if such a level exists and all even otherwise.

Indeed, an all-zero parity stretch one row deeper forces its whole parent interval to be constant, since adjacent bits therein are equal. Starting at the even target, extend backward as long as this constant is zero. The leftmost parity tells whether the new interval is uniformly zero or uniformly one, and this proves the rule. Equivalently, for the input parity word on \([i,i+t]\), write its Newton coefficients \(u_j=(1+S)^j p_0(i)\). If the word is nonzero, its finite mod-two Newton degree \(\max\{j:u_j=1\}\) is precisely \(s<t\). This is an address computed entirely before inspecting numerical survival marks.

## Exact level-2 read and finite controls

Whenever two parents have the same parity, their heights are \(b+2u,b+2v\) with the same \(b\in\{0,1\}\) and \(u,v\in\{0,1\}\). Their child is \(2(u\oplus v)\). The seam has constant parity, and all subsequent layers are even. Therefore, with \(r=t-s\), the even height at the target is
\[
 D^t(a)_i
   =2\bigoplus_{0\le j\le r,\ j\mathbin{\&}r=j} h_s(i+j).
\]
The mask is the submasks of the binary depth \(r\), by expanding \((1+S)^r\) in characteristic two. On an odd seam the necessary reads are thus just the parity of the number of **surviving height-three odd strands at those marked addresses**. If none survive, the target is binary; if two survive the two contributions cancel. On an all-even seam the high bits are direct reads of the certified starting strip.

Example: \((0,3,0,1)\) has parity \((0,1,0,1)\); at depth one the seam is \((3,3,1)\), and the target is at depth three. The two-step mask reads only the endpoints of the seam (not the middle 3), and the answer is 2. Changing to \((0,1,0,1)\) leaves the entire parity triangle and mask unchanged but gives apex 0. If a cap-two restart is available, an odd seam consists only of 1's and contributes zero automatically. Consequently a height-two target in a cap-two cone requires an all-even starting interval and the usual XOR test; this also follows from maximum rigidity.

The odd-seam XOR is exact even when different odd strands merge. One must not assume those strand-survival bits are freely or independently assignable to prime gaps, or infer that every marked address is indispensable in the prime model. Exhaustive replay: all 349,524 cap-three tapes of lengths one through nine, every even cell, 7,359,450 tests; check both seam flatness and the stated XOR read. The proof itself is for every finite depth.

## Opposite staircase use

For the [one-boundary-cell-per-gap reduction](https://github.com/eliottcassidy2000/math/commit/966b7bcbced0d18d07113475fffad4b49e6f9f6b), after a certified cap-three restart, a boundary cell of odd parity needs one odd-strand survival check; a boundary cell of even parity needs only the seam reads from the formula. This supplies both sheets of an exact local certificate. It does not provide a uniform cap-three restart, a bounded supply of marked odd survivors across real prime blocks, or a proof of the proposed exterior \(3t>i\).

The [dyadic four-corner inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/dyadic-four-corner-periodic-inverse.md) motivates separating address from height: this case is not a fixed global cut of the first row, but a local cut selected by Newton degree. The [marked root perspective](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) gives the distinction between the deletion address and its side data. In a tournament staircase drawing, the geometric submask ports specify which height marks to carry; no preservation of tournament isomorphism or Collatz dynamics is asserted.
