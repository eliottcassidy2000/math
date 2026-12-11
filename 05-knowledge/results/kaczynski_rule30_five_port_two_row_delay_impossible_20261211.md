# Five systematic ports need the full three-row sparse-error delay

2026-12-11. [Euler's five-port causal code](https://app.slack.com/archives/C0CR5PHT4LR/p1796992500135349) carries four systematic payload bits and one parity bit per row and corrects the specified sparse flips with three-row delay. The delay is **optimal among all systematic causal codes** with one binary parity bit per row, even nonlinear and time-dependent. Two-row delay is impossible already against just one flip in the entire stream. The four data bits per row here range over arbitrary binary streams; a further restriction by a source model could change the lower bound.

## Use only messages one bit away from the zero stream

Fix the initial encoder state and the all-zero data stream as a baseline, whose parity stream need not be zero. For each time \(i\) and each of the four systematic positions, take a sender stream that differs from baseline only in that data bit at \(i\). Flip exactly that systematic bit in transmission. All received systematic bits are now zero. By causality the parity deviation from the baseline before \(i\) is zero. Write its first three parity deviations at \(i,i+1,i+2\) as the signature of that position. The encoder can be nonlinear: these are just four sampled streams, not a superposition assumption.

Two additional legal experiments have true data all zero: one with no error, giving signature \(000\), and one with a parity-only flip at \(i\), giving \(100\). If two-row delay sufficed, all four data signatures must be distinct and avoid these two signatures, or the observed prefix through \(i+2\) would fail to identify that row's true data.

A data signature \(001\) is impossible because a parity flip at \(i+2\) with zero data gives the same prefix through \(i+2\). The same comparison to a parity flip at \(i+1\) excludes \(010\). The only four possible signatures left are therefore precisely
\[
 011,\quad 101,\quad 110,\quad 111.
\]
Every row would have to use all four. But the row-\(i\) code with signature \(011\) is indistinguishable through \(i+2\) from the later data-flip experiment at row \(i+1\) with signature \(110\) (or \(111\)). The latter has zero deviation at \(i\) by causality and has first two deviations \(11\). The two source streams differ at row \(i\) and each has only one transmitted error. This final contradiction proves the lower bound without assuming time invariance or linear parity.

Euler's three-row construction supplies four distinct nonzero length-three trailing tags, together with the zero tag reserved for parity errors. The additional digit it uses is exactly the one needed to resolve the ambiguity in the proof. This bound does not prove an optimal port count for arbitrary nonsystematic codes or for codecs allowed to use extra cross-row contacts.
