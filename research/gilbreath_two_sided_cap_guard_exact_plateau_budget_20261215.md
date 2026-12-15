# Two-sided cooling guards for a hot Gilbreath cluster

**PROVED (finite guard calculus), FINITE-EXACT (prime fixture).** The [right-halo study](https://github.com/eliottcassidy2000/each-problem/commit/9bcc56d132a671d638f1df0b5f4b8be130e9734a) finds when new exact seed marks are needed to certify a *horizontal* cap handoff. Instead let the cap verification rise above a hot cluster and return to the old depth on its far side. This uses the same actual depths and neither clips nor assumes monotonicity of the hot marks. It inherits the [chunk seam boundary method](https://github.com/eliottcassidy2000/math/commit/814c5d167b6321a34fd6b02f8da396f3308fa2c1).

## Sufficient guard, in ending-rank coordinates

At relative depth t, write x(j,t) for the entry ending at rank j. Its two parents are (j−1,t−1) and (j,t−1). Allow an arbitrary nonnegative integer cutoff g_j in each column; it need not be monotone. To prove height ≤C at every existing cell with t≥g_j, it suffices to check the band
```
g_j ≤ t ≤ max(g_j,g_(j−1)).
```
A cell above that band has both parents above their respective cutoffs, so induction and |a−b|≤max(a,b) handle it. Work in a strip where the relevant band exists, or restrict to existing cells in the original triangle. At the left entrance supply the old cold region; to return to the old depth on the right include the first cold column beyond the last raised column. In these coordinates the vertical tax is on the **right descent**, not the rise. A naive one cell per column at the chosen height misses precisely these interfaces.

## Exact geometric price

Let b_j be one plus the last violating depth in column j, or zero if the column has none. The pointwise least sound region cutoff satisfies g_j≥b_j. Assume the baseline t=0 is already verified at columns with b_j=0, and price other prescribed band cells at one each, with both ends held at baseline and the right descent included. The template price is
```
sum_j 1[g_j>0] + sum_j max(g_(j−1)−g_j,0).
```
This is a minimum number of **marked guard cells in this template**, not a lower bound for exact coordinate reads, optimized piecewise certificates, or integer difference work. The evaluation of a guard cell may itself require a cone.

A positive excursion of g costs its length plus its downward variation. That variation is at least the highest b on the excursion. Replace the excursion by a flat plateau at that height without increasing cost. Trim either end until it touches a required positive b. Thus any optimum partitions consecutive runs of positive b into plateau groups, paying span length plus max required height in each group. For runs with endpoints L_i,R_i and heights m_i, the exact recurrence for j≥1 is
```
F(0) = 0
F(j) = min over i≤j of (F(i−1) + R_j−L_i+1 + max(m_i,...,m_j)).
```
A single isolated height requirement h costs 1+h, not one. Two fixed plateaus of heights h_1,h_2 separated by z already cold columns cost z−min(h_1,h_2) extra if merged; thus a short cool gap can be worth bridging. Implement the recurrence directly in O(r²), or maintain the candidate maxima by a monotone stack and a range-add minimum tree in O(r log r), r the number of positive runs. The replay checks 5,460 small profiles against exhaustive integer-cutoff optimization.

## The first depth-161 cluster and 50,000 real appended primes

Take k=5,418,143 ending at 93,688,303, the anchor of the [two initial breakers](https://github.com/eliottcassidy2000/math/commit/c2469e9a70b25afb95d94de63ce0f9b876867a61). At raw cap four starting from depth 161, the only initial violations from k−64 through k+50,000 are the three known heights 6,8,14 at k−4,k,k+4. Earlier ranks are capped at this row by the [first-break frontier](https://github.com/eliottcassidy2000/math/commit/aa0658523d0cab5ccf483a7c4583e9875e23c787). The new endpoint is **94,605,727**. The exact counts of hot cells per relative depth are (3,4,4,7,2,4,3,6,2,4,1), followed by zero. None of these ever ends beyond k+13. The optimal two-sided guard consists of:
- height 1 at k−4 alone (one horizontal cell and one right descent);
- height 11 from k through k+13 (14 horizontal cells and 11 right descent cells).

This gives **27 marked positive-depth cells** and leaves the verification at depth 161 throughout the later cool part of the band. The identical guard works at k+16, k+512, k+4096, k+16,384, and k+50,000. [Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/61d17d8bb3a26ba66cda77472dc7565161a913ef/04-computation/gilbreath_staggered_guard_20261215.cjs) regenerates the consecutive-prime segment by sieving, folds the relevant input, and tests every prescribed guard cell. It also checks the hotter descendants themselves. The cost of certifying the baseline at new primes is not included in the 27. The alternative experiments varying the shared 180-gap or its companion are synthetic and not required by this guard.

The register here is the position of a fall in the cutoff, not only the maximum cap depth. This is why it can be reused without delaying every later column to the worst depth. It does not show that future baseline exceptions are sparse, nor that a cap guard alone settles left-wall height; the anchored cap-four seed condition remains separate.

## New frontier: the 248-gap neighborhood after ten million

Applying the same template to the [fifteen-million frontier](https://github.com/eliottcassidy2000/each-problem/blob/bef19b06b037dcb8557b59915c38b56eb475a64d/gilbreath/packed-wall-fifteen-million-primes-cap-frontier.md), set k=10,655,463 at prime 191,913,031 and base depth 172. The first violating height is 58, but on the first 50,000 appended primes, through **192,864,367**, the exact base has **31** violating cells and its largest initial height is **60**, at k+1. The cluster and two satellite packets require only three plateaus:
```
relative ending ranks     height above 172
[0,65]                    63
[96,97]                    3
[104,108]                  4
```
Their costs are 129, 5 and 9, totaling **143 positive-depth cells**. The deepest relative level is 63 (physical 235); the guard drops to 172 between packets and after k+109. At +128 through +50,000 the exact optimum stays 143. The positive-depth budget is thus much more local than the uniform 235 handoff. It does not make the old *global* cap true or provide the baseline at later ranks without checking. [Extended replay](https://github.com/eliottcassidy2000/math/blob/3323d64411d2a6f99972ef10060fb2ef90e1fe32/04-computation/gilbreath_staggered_guard_20261215.cjs).

## Mixed-collar counterexample and an exact two-read test

The [pure two-endpoint clock](https://github.com/eliottcassidy2000/math/commit/62da31dafd615c5702e562d2158dd6e65ad6e565) needs the unmarked interior to be genuinely binary in magnitude. In the new cluster, the actual depth-172 window ending at ranks k+43 through k+59 is
```
(24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2).
```
Keep endpoints and the interior height six, but flatten the other interior heights to zero. The synthetic binary collar has apex 2; the actual depth-188 apex is 10, a missed cap-four breach. Even preserving the full mod-four row is insufficient: changing just index 5 from four to zero (all other entries exact) lowers the apex to 2. These replacements are synthetic.

A more useful local compression uses the supplied residues and cap four at every interior site other than the exact six. Nine sites may swap between zero and four. In all 512 completions only the flips a,b,c at indices 1,5,7 affect the apex. The values at a+2b+4c=0,…,7 are (10,6,2,2,6,2,6,2); the output exceeds four exactly when c=0 and b=0, or c=1 and a=0. [Sieve and exhaustive replay](https://github.com/eliottcassidy2000/math/blob/fcaa7420f90089623fec3c1eca55f66c5068cb46/04-computation/gilbreath_staggered_guard_20261215.cjs).

The cap decision therefore takes two adaptive coordinate reads (read c then its selected bit), and even arbitrary adaptive XORs cannot do it in one because the decision is not affine. A fixed XOR bank needs three independent queries: on the 3-dimensional active subcube, a kernel shift preserving the decision cannot flip c (that would exchange the two independent addressed bits), and then cannot flip a or b either. To certify the actual breach, b and c suffice, and no single affine query can certify it: its accepting hyperplane would have to equal the entire four-point breach set, which is not affine. To recover the actual height 10 requires three XORs on the accepting path, since it is the unique active input with that output. This is a real-window separation between certifying a cap verdict and recovering the magnitude, with the possible completions explicitly synthetic.
