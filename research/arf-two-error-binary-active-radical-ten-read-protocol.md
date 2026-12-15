# An explicit ten-read protocol for two binary pairs and two errors

The [exact binary replay](https://github.com/eliottcassidy2000/math/blob/1242db25df9fd01a2b748680b776d339dc4a67b6/research/arf-sign-two-errors-binary-exact-minimax.js) gives nine reads without the radical, and rules out eight with the radical. The active-radical version has a simple upper bound of ten, requiring no minimax table.

Read the first half of the frame \(x_1,x_2\) with the five-read protected opening
\[
(x_1,x_1,x_2,x_2,x_1+x_2).
\]
The four codewords have distance at least three. If the reported word is a codeword, the half-frame is known (at most two errors cannot reach a different codeword) and five repeats of the sign's resulting linear functional finish.

Otherwise, candidate vectors are those whose openings differ in at most two positions. There are at most three candidates, because the sum of the distances to all four codewords is ten (each of the five coordinates is balanced). At most one candidate is at distance one; all others have spent both errors. If none has any remaining errors, at most two clean linear address bits and one final linear sign read suffice. If there is a unique candidate with one remaining error, choose a linear address form plus a known constant that distinguishes that candidate from all others. This is possible because any three distinct binary two-dimensional points are affinely independent. Read this address twice. Two votes for the partially unspent candidate force that candidate, and three repeats read its sign. Disagreeing votes force that candidate with no error remaining, so just read the sign once. Two votes against it leave at most two candidates, all clean; one address bit and one sign read suffice. Every branch uses at most five queries after the opening. The active radical simply enters the final functional without changing the protocol.

Hence with the radical the verified interval is \([9,10]\), independent of the analytic lower bound \(8\). No claim is made here about the outcome of a nine-query search with the radical.
