# The near-sharp endpoint cooling words are binary partitions

Use [Shannon's sharp endpoint clock](https://github.com/eliottcassidy2000/math/commit/569fbccf2853e5676dbb147d1c212d3da5b9e3e8) and [Euler's equality rigidity](https://github.com/eliottcassidy2000/abstract-structures/commit/d59b0622185dfbd2ff5eb064ec8fa42aca7b2168). Let f_c(x)=|x-c| with c≥0. Require a t-fold word (t≥2) to send both endpoints of [a,a+L], a≥0, to zero and its whole image into [0,H], H>0, L>0. Write
```
L = (2^t−2)H−2D,          0≤D<H.
```
All such words, and only those words, have
```
c_1 = a+L/2;
c_i = 2^(t−i)H−d_i     (2≤i≤t);
sum d_i = D,          d_i ≥ sum_(j>i) d_j .
```
In particular the first crease remains exactly the midpoint through the entire open slack window of width 2H; for t≥3 that threshold is sharp.

## Why the midpoint cannot move

For t=2 the equality of the two endpoint outputs before the last fold forces the midpoint. For t≥3 the first crease is strictly inside the interval: if not, the remaining t−1 folds must cool an interval of length L, at least one endpoint to zero, but the one-endpoint bound is (2^(t−1)−1)H < L. Let W be the larger first-fold endpoint height, W−q the smaller (q≥0), so W=(L+q)/2. The one-endpoint bound on the tail shows q≤2D. The one-ended pre-last variation budget for the tail on [0,W] has deficit
```
E = (2^(t−1)−1)H−W = D−q/2 .
```
Indeed the pre-last tail has at most 2^(t−2) monotone pieces with variation 2H each except at the marked zero endpoint, where the allowance is H. The last driver is c; every interior turning value v has |v−c|≤H, and the loss H−|v−c| is charged to both neighboring pieces. More explicitly, sum the variation bounds |v_i−v_(i+1)|≤|v_i−c|+|v_(i+1)−c| over adjacent turning values and interval endpoints to obtain 2(H−|v−c|)≤E. A piece-count shortfall only increases the deficit, so this inequality needs no unproved full doubling at this step.

If q>0 the final tail has two distinct zeros W−q and W. Between them is an interior turn of the pre-last map (all affine pieces have slopes ±1). Traveling from level c back to c via that turn costs at least 2H−E in total variation. Since the signed slopes have magnitude one, q≥2H−E, or q≥4H−2D. This contradicts q≤2D when D<H. At D=H, t≥3, take c_1=(2^(t−1)−1)H for a=0 and the unchanged saturated descending dyadic tail. That tail is binary-capped at H on [0,c_1] and vanishes at c_1 and c_1−2H (its zero marks are the odd multiples of H). Hence it gives an off-center solution on [0,(2^t−4)H].

## Why the remaining deficits form exactly the stated cone

For P=f_(c_(t−1))⋯f_(c_1) on the original interval, both endpoint values equal c_t and the range lies in [c_t−H,c_t+H]. With N=2^(t−1), fewer than N monotone pieces lose at least 2H from the variation bound; since 2D<2H, there are exactly N. Each fold doubled the number of pieces. Mark the interior breakpoints x_i in order (1≤i<N), and set δ_i=H−|P(x_i)−c_t|. Each δ_i≥0, and their sum is ≤D by the same two-incidence variation argument. No consecutive extrema can fall on the same side of c_t: in addition to the two charges for each deficit δ, the triangle-inequality loss on such an edge is 2 min(|P(x_i)−c_t|,|P(x_(i+1))−c_t|) = 2H−2 max(δ_i,δ_(i+1)). Together with the ordinary charges for those two extrema this already costs at least 2H. Thus all adjacent extrema straddle c_t strictly (since each δ_i≤D<H), the variation formula is exact, and sum δ_i=D. Therefore
```
x_i = a+(2i−1)H−[2 sum_(j<i) δ_j + δ_i].
```
The bracketed shifts are nondecreasing with i. Full doubling says the first crease of generation k is x_(N/2^k), and the first crease of generation k−1 is x_(N/2^(k−1)). On the leftmost affine branch just before fold k, the older crease is a zero; the new crease occurs at incoming height c_k. Hence for 2≤k≤t−1, c_k is the difference between these two x-coordinates, at most its canonical value 2^(t−k)H. The last driver satisfies c_t=P(a)=x_1−a≤H. The differences telescope to sum_(i=2)^t c_i=c_1−a=L/2. Write the nonnegative deficits as d_i=2^(t−i)H−c_i, so they sum to D.

Conversely test any candidate with these nonnegative deficits summing to D. After the midpoint, the domain is [0,M] with M=L/2. The marked endpoint M is the sum of the tail drivers, so it reaches 0 by subtraction. The first tail step maps [0,M] to [0,c_2]: c_2 exceeds the sum of the other tail drivers by H−d_2+sum_(j>2)d_j>0. For i≥3 write the current maximum just after driver i as 2^(t−i)H−e_i. Exact interval folding gives
```
e_2=d_2;  e_i=min(d_i,e_(i−1)−d_i).
```
To justify that the lower endpoint stays zero, note from the recurrence that −sum_(j≤i)d_j ≤ e_i ≤ d_i, so |e_i|≤D<H; in particular the incoming maximum is above the next driver. The final cap is equivalent to e_t≥0. Reading the min rule backward gives exactly d_i≥sum_(j>i)d_j for every i. This proves sufficiency and necessity (including t=2, where e_2=d_2).

## Integer counts and parity

For integer a,H,L and drivers, L is even and D is integral in the stated range. Put r_i=d_i−sum_(j>i)d_j. Then r_i≥0, and the equations are bijective with
```
D = r_2 + 2 r_3 + ⋯ + 2^(t−2) r_t.
```
Thus the exact number of words is the coefficient of z^D in the truncated binary-partition product prod_(j=0)^(t−2)(1−z^(2^j))^(−1). At D=2 and t≥3, H≥3 (integer), there are two choices. At D=0 the equality word is the only one. For the integer parity shelf use H_eff=2 floor(H/2)+1, exactly as in Shannon's proof: endpoints zero fix the output parity to even, and 1-Lipschitz extension bounds the whole real interval by H_eff. This is a marked parity reduction (the [K4 chart](https://github.com/eliottcassidy2000/math/blob/f5ae51392ffee679d407304ddf2339e3ca6b5a98/05-knowledge/results/glued_xor_20260921_tournaments.md) transports only the bit). Replace H by H_eff everywhere and use integral deficits; the cap at the missing rail is genuinely different.

Exhaustive checks: 1,677,032 bounded integer words across widths t≤4 and small caps, with 40 successes, plus 120 direct checks of the off-center boundary family. This classifies free driver words in a sharp band; it is not an assertion that consecutive primes furnish them, nor a shtuka construction.

## One marked endpoint: twice the half-span slack, and a direct transport proof

[Hadamard obtained the two-endpoint binary-partition cone independently](https://github.com/eliottcassidy2000/math/blob/595ce27bfd34ef3e1ed008bb42a84c50345c955d/research/hadamard_gilbreath_near_saturated_clocks_binary_partitions_20261213.md). There is also a one-endpoint version in the entire sharp slack band. Require only the right endpoint of [a,a+L] to reach zero, with the full interval ending in [0,H]. Now set
```
L=(2^t−1)H−D,      0≤D<2H,      L>0 .
```
The exact description is c_1=a+2^(t−1)H−d_1 and c_i=2^(t−i)H−d_i for i≥2, with sum of d_i equal to D and d_i≥sum_(j>i)d_j for i=1,…,t. Integer words are counted by the analogous product with one extra part size 2^(t−1), whenever D is integral. For a single parity shelf replace H by the same effective odd cap. No even-length restriction is needed for the integer whole interval when only one endpoint is marked (for a parity shelf the two ends have even separation by definition).

Here is a short proof that avoids reconstructing all the crease positions. A missing pre-last piece now loses at least 2H from the one-endpoint variation bound, so all of the first t−1 folds must double the number of pieces. In particular each splits its rightmost monotone piece. That piece initially has positive slope; when it splits, its rightmost subpiece still has positive slope and the right endpoint undergoes an ordinary subtraction. The last driver equals the endpoint height before it is applied. It follows that, after translating to [0,L] and replacing c_1 by c_1−a, the nonnegative drivers sum to L. First driver nonnegativity follows because it splits the first input interval (t=1 is immediate).

Conversely for a nonnegative word summing to L, the marked value is always the remaining total of the drivers. Every fold hits the current interval, whose minimum stays zero, because its incoming maximum is at least that remaining total. Iterating W→max(c,W−c) then gives the exact final cap
```
max(0, max_i(c_i − sum_(j>i)c_j)).
```
This is a literal equality for the intermediate max, not just a bound. Comparing with H and subtracting the canonical dyadic word yields d_i≥sum_(j>i)d_j. These conditions also imply all d_i≥0 by backward induction. They force all the reconstructed drivers to be nonnegative: starting from d_t≤D, apply d_i≥suffix sums to get d_i≤D, but for the final digit specifically d_t≤D/2^(t−1) (obtained by repeated doubling of suffix totals); in general d_i≤D/2^(i−1). For t≥2, this is strictly less than 2^(t−i)H for every i because D<2H≤2^(t−1)H. For t=1 use L>0. This proves the description.

The window is sharp at D=2H for every t≥2. The unchanged descending dyadic word has sum (2^t−1)H but cools [0,(2^t−3)H] with its right endpoint at an earlier zero: the full word has zero set H,3H,…,(2^t−1)H on its saturated interval, by immediate induction on the first reflection. So the fixed total-sum read cannot extend to that boundary. The two-endpoint theorem above can now also be proved more briefly: force the midpoint as above, then apply this one-endpoint transport to its image [0,L/2] with slack D.

Extending the exhaustive tests to this full one-ended band gave 4,211,696 bounded integer words, including 185 successful words, with exact agreement.
