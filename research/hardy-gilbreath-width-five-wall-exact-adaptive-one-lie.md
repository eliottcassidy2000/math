# Width-5e shared-level recurrent wall: exact adaptive one-lie budget

Use [Lagrange's recurrent simplex stripe model](https://github.com/eliottcassidy2000/abstract-structures/blob/e45cf5f22418b110c01a1c380ddd570383a289ec/abstract-concepts/gilbreath-wall-width-five-dyadic-simplex-phase-reads.md), with e a power of two. In stripe i a phase read is c+ℓ(x_i) over F₂, where c is shared, x_i∈F₂⁴, and any nonzero linear form ℓ can be read at fresh physical times. Decide whether every x_i vanishes, allowing at most one wrong raw reading. The exact worst-case budget is **5e+1 for e≥2**, and **7 for e=1**, versus 7e+2 fixed. There is no deadline restriction on the next occurrence of a phase.

## Upper bound

For e≥2, in every stripe read the four basis forms plus their sum. For c=0 the local code is the even-parity length-five code; each nonzero x_i incurs at least two disagreements with the true constant. Compared to the opposite constant, each stripe has odd discrepancy and thus costs at least one, giving at least e≥2 across all stripes. Every bad state is therefore at distance at least two from both constants in the first bank.

For e=1, read the six forms with masks 1,2,4,8,3,12. The six corresponding affine rows (the coefficient of c is one in each) sum to zero; the first five span dimension five because 1 XOR 2 XOR 3 gives the constant coordinate. The image is the even-parity length-six code, so again every bad state is at distance at least two from either constant.

Accept if the first report matches a constant; reject if it is more than one away from both. Otherwise query a fresh occurrence of the minority phase, and accept iff the new value matches the closer constant. If the wall is constant the first reading of that phase already spent the lie. If it is bad then every true report within distance one of the observed report has the same minority value: changing that value would make the true report constant, which the code forbids. The bad wall already spent its lie elsewhere, because its true report cannot equal the observed report of distance one. Thus one new reading suffices without rereading a physical cell.

## Matching lower bound

Follow the branch of all-zero reports. Before accepting, every bad wall must differ in at least two of those reads, otherwise it can reach the same transcript with one lie. For e≥2, specializing to c=0 and one stripe at a time forces binary dimension four and distance two in each stripe, requiring at least five reads in each. If a strategy has budget 5e, each stripe on this branch uses exactly five. A binary [5,4,2] code is necessarily the even-parity code (its unique parity check has no zero column). The last query is in some stripe, where there is consequently a bad state differing at the last read and exactly one earlier read. Change only the last reported answer from zero to one: the good wall can spend its lie there, and the bad wall can spend its lie at the chosen earlier read. Since the question history agrees before the last answer, adaptivity cannot resolve the tie within budget.

For e=1 the zero branch first requires rank five of affine queries (a nonzero kernel would be bad; a pure nonzero constant cannot be invisible after one read). It also rules out distance-one nonconstant code words, so it needs at least six. At exactly six the affine image is the even-parity [6,5,2] code. The same last-answer fork proves that six cannot suffice.

Direct transcript replay over every recurrent state and every one-fault position, including the fresh final phase, checked 224, 5,632 and 2,752,512 branches for e=1,2,4. This is a finite-alphabet recurrent-wall test only; it says nothing about when a row of actual consecutive primes enters that wall.
