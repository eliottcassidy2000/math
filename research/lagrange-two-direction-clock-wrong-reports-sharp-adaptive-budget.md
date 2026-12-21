# Two clock-read directions: wrong reports cost exactly 3t+2 adaptive attempts

Take two independent parallel ordinary-Aut timers with an available valuation menu whose nonconstant rows occupy exactly **two nonproportional rational directions**. Assume rows are supplied by distinct channels and the adversary may corrupt at most t reports. If each direction offers at least 2t+1 channels, the exact worst-case adaptive budget is **3t+2**. The fixed budget is **4t+2**. If either direction has fewer than 2t+1 available channels, worst-case correction is impossible even using the whole menu. Providing both individual stopping times as side information does not improve these statements.

This is the wrong-report counterpart of [Hadamard's two-direction erasure balance](https://github.com/eliottcassidy2000/math/blob/5db82313281e49015641aa21ed6ebb62566b3ccb/research/hadamard-two-clock-fixed-erasure-bank-exact-parallel-class-budget.md). It does not assume auxiliary Sylow-2 nonlinear reads.

## Normalize the channels

Subtract the known constant offsets and divide each channel by its known nonzero proportionality factor. Each query then asks for one of exactly two coordinates x,y. Distinct channels in one direction measure the same coordinate. For lower bounds we may restrict to a two-by-two grid of possible coordinate values all sharing the same stopping times: the two rational directions have independent integer null vectors, and the four resulting inputs fit inside sufficiently long joint timing plateaus, by taking the plateaus large and putting the basepoint in their interior.

## Adaptive upper bound

Read channels in the first direction until one value has appeared t+1 times. It must be correct. If e₁ earlier answers disagreed with this certified value, those e₁ errors are now proven spent, and that direction used t+1+e₁ attempts, no more than 2t+1. In the second direction require t−e₁+1 agreeing copies of a value. If e₂ reports there are wrong before certification, the second direction uses t−e₁+1+e₂ attempts, again no more than 2t+1. The sum is 2t+2+e₂≤3t+2.

## Adaptive lower bound

Answer consistently in both directions until one direction first reaches t+1 replies. A decoder cannot stop before that, since both directions otherwise admit an alternative within the t-error budget. Keep answering consistently in that first direction permanently. Call the other direction unfinished; at this point it has at most t replies, all equal to its first candidate. If further replies are requested there, continue that candidate up through reply t, then use its second candidate through reply 2t. Until then both choices of the unfinished coordinate are feasible: their discrepancy counts are the two reply frequencies and each is at most t. The correct first coordinate and both stopping times are shared. The decoder must therefore ask for reply 2t+1 in the unfinished direction; the first direction already had t+1, giving at least 3t+2 total. This adversary is valid also if requests interleave, and if the decoder ceases to query the unfinished direction it cannot distinguish the two feasible inputs.

## Fixed bound and impossible menus

Two inputs differing in just one normalized coordinate differ on exactly the channels in that direction. With fewer than 2t+1 channels there, a transcript can split those disagreements across the two inputs and remain within t errors of each. Conversely t-majorities independently recover both coordinates from 2t+1 channels apiece. Hence the fixed optimum is 4t+2 and the necessary menu condition also applies to adaptive decoders.

For example, the preassigned [5–1499 parallel pair](https://github.com/eliottcassidy2000/abstract-structures/blob/dc4bb65cbdd211c5d0696c50378ac4c2ddcfe8c4/abstract-concepts/parallel-e2-shared-three-valuation-one-erasure-obstruction.md) has two channels in one direction and three in the other: it tolerates one erasure adaptively, but cannot correct one unknown wrong report from the odd valuation menu. The difference is the cost of verifying which answer was wrong, not evidence of a new tower transition.
