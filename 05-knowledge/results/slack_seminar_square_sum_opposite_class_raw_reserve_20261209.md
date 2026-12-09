# Raw-count square-sum paths with disjoint track supports

Euler's [support-sensitive reserve theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796859685651049?thread_ts=1796855245.499679) uses one root class abundant in both parity tracks. Here is a complementary sufficient condition that allows the tracks to have **disjoint** supports.

Fix even M. Give nonnegative integer position histograms P,Q and distinct endpoints x,y. Write κ=Σ(P−Q)∈{0,1} and g=gcd(M,{r+M/2:P_r+Q_r>0}). Suppose the support-sensitive endpoint test modulo 2Mg holds. There is a constant B_M such that the raw counts can be realized on simple genuine paths if for some r, P_r≥B_M and Q_(r+M/2)≥B_M. This works simultaneously under the same c_M√N budget for total length and vertex exclusions.

## Opposite-class packets

Write s for the starting root (not the opposite class), A,h≡M/2 mod M, and s≡r mod M. The roots s,s+A,s+A+h,s+h have position classes r,r+M/2,r,r+M/2. So each packet spends exactly two on each of the two available counters and takes x to x−2Ah. Let A=(M/2)a and h=(M/2)b, where a is positive odd and b is odd of either sign. The displacement in units of M²/2 is then −ab. As in the simple signed theorem, restrict A,|h|≤η√N and pick s in [0.75√N,0.8√N] in the prescribed class. The sign of h does not change the physical estimates or the root classes. The first and third intermediate heights remain distinct because their difference is h(2s+2A+h)≠0. All other collisions and exclusions discard only O(1) or O(|Z|) choices respectively.

## Prepayment and steering

Choose an even constant K large enough in terms of M. Pay any endpoint-to-core connectors with available labels (one edge at either endpoint when necessary), accounting for their position parity from the prescribed length. Then prepay K packets of the indicated classes, leaving each original support class in the planted word. This is possible by the reserve. The prepaid weighted signed moment is K·2(r²−(r+M/2)²), zero mod 2Mg: g divides r and M/2, and K is even. Endpoint connectors respect the test by telescoping and the same linearized square formula. Thus the remaining alternating word, with no padding and using every available class, can reach the target height mod 2M². Indeed replacing one root of class j by j+Mt changes its square mod 2M² by 2M(j+M/2)t, and these independent choices generate precisely 2Mg. Plant the word on fresh core sites, respecting the refined root classes. In the very last step choose the next site in a subinterval of [N/8,N/4] a fixed positive fraction of N away from the core target; there are still Ω_M(√N) candidates after fixing that root's class mod M². The terminal height gap is now Θ_M(N), in units of M²/2 a multiple of four.

## Spending exactly K packets

Let C be the largest positive odd integer at most 2η√N/M, and B an odd integer near C/4 below C/4. Split the positive reduced height gap into K/2 nearly equal positive even chunks; choose the constant K so each chunk q is ≤BC for large N. Every chunk is of order N, so q>B. Choose b to be the largest positive odd ≤C with Bb≤q−1. Then q= Bb+(q−Bb)·1, with remainder positive odd and <2B+1≤C. Thus every chunk is exactly two permitted odd products, using the common sign of the desired displacement. The skeleton is monotone between the planted end and the target. Reserve all other skeleton sites while choosing the packet interiors, and keep off the preceding word. The extension spends exactly the raw reserve and adds no repeat. Greedy routing with all other terminals excluded costs only the total prescribed length.

For M=2 this covers the genuinely segregated case of plentiful class 0 in odd positions and plentiful class 1 in even positions (or vice versa), without requiring a single shared root label.
