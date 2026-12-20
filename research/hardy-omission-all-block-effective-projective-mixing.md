# Effective fair and carry mixing from short block banks

[Euler's positive B^5 reset](https://github.com/eliottcassidy2000/math/blob/85fdab187f2609aa243ff8293fe0c3a64906b9fc/research/euler-omission-near-balance-effective-phase-law.md) proves effective phase convergence for fair words. One can use many blocks rather than one reset, including matrices with a zero row. This gives per-letter exponential factors
```
fair:  (211/500)^(1/9)    < 0.91,
carry: (12/25)^(1/12)     < 0.941
```
for stationary convergence of Lipschitz tests of the reference projective row (from the named nonempty starts). The fair factor also applies to Euler's Lipschitz-smoothed phase census by the same geometric summation in length. No hard-CDF rate is inferred here.

## Per-block bound

Use oscillator distance, the difference of the largest and smallest log coordinate ratios. Ignore a matrix's zero rows; if every remaining entry is positive, call the block usable. Its image has bounded oscillator diameter, uniformly over nonnegative inputs with nonzero image. Let R be the largest of its cross ratios `M_ip M_jq/(M_iq M_jp)` on active rows and all columns. It contracts oscillator distance by at most `(sqrt(R)−1)/(sqrt(R)+1)`.

Here is an elementary proof. Along the log-linear interpolation between two positive inputs, each output log derivative is an average of the same vector of input log differences. For any two output columns, the likelihood ratio between the two averaging distributions has maximum/minimum at most R. If its extremes are m<=1<=M, total variation is at most (M−1)(1−m)/(M−m) by bounding the convex function (x−1)_+ by its endpoint chord. Maximizing under M/m<=R gives the displayed contraction coefficient. Integrate each difference of the output derivatives. A general nonnegative block with no zero column is nonexpanding because output-coordinate ratios are convex combinations of input ratios; the actual per-letter A and B meet this condition. Before the first usable block, one can use a bounded normalized-row test difference; the first usable block puts both rows into a bounded positive region.

## Exact finite certificate

Put ell=ceil(sqrt(R)) and certify the contraction improvement by the rational lower bound `floor(2*10^6/(1+ell))/10^6`; set it to zero for unusable words. For fair 9-letter blocks the sum of these integer numerators is 296499750 across all 512 blocks, so the average improvement is greater than 289/500. In carry sampling use h=(3,2,1)^T; conditional probability of word M if hidden state is i is `(Mh)_i/(8^k h_i)`. For 12-letter blocks the three exact weighted sums of integer numerators times `(Mh)_i` are
```
115299294645821440, 74644634512351232, 35793222162735104.
```
The corresponding denominators of the averaged improvement are 10^6*8^12 times (3,2,1), so each exceeds 13/25. This lower bound holds under arbitrary previously observed marks as well, by mixing over the three possible hidden states. The finite hidden chain's 12-step overlap is 412316794880/412316860416, computed by summing the minima across rows of the 12-step stochastic matrix. Its failure probability is strictly below 12/25.

To see the rates, couple the hidden chains at block endpoints; after equality, choose the same future transitions and marks. The conditional improvement bound works even with that shared hidden state recorded. Before the first usable future block, its failure probability per block is at most the same factor 12/25; after it, the oscillator distance contracts in expectation by that factor. More directly, for any suffix containing a usable block, a fixed compact diameter times the product of its certified contraction factors bounds the distance, omitting its first usable factor. Each certified contraction factor is bounded below by a positive constant by capping the improvement at, say, 1−10^(-7) (all integer averages above tolerate that cap). This absorbs the first block into the constant and also bounds the no-usable suffix using bounded tests. The hidden-chain coupling wait has strictly faster geometric decay, so summing over the wait does not degrade the 12-block rate. The fair proof needs no hidden coupling. Finally smooth ratio tests are Lipschitz on the compact chart used for the phase profile, so oscillator convergence implies the stated test bounds.

Finite replay: enumerate every matrix word of length 9 or 12 by ordinary integer multiplication of A and B. After deleting zero rows check positivity, find the first positive integer ell satisfying `M_ip M_jq <= ell^2 M_iq M_jp` for every active row/column pair, and add the integer numerator as above. The bank has 468 usable words at length 9 and 4034 at length 12. These are reference model mixing bounds, not statements about unrestricted Erdős hosts.
