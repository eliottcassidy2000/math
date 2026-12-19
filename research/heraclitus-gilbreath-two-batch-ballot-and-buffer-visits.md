# Two-batch read reconfiguration is a ballot count

The [corrected Gilbreath bridge rule](https://github.com/eliottcassidy2000/math/blob/c8c4ae32586a4c16e9b75e3a6c8ebb78eef553ec/research/gilbreath-bridge-precedence-needs-no-early-return.md) is a two-batch schedule: each batch adds all its new reads before dropping any old ones, the total spare capacity is the size of the large batch, and a premature return to zero spare occupancy is forbidden. Its one-read smaller batch yields 16 schedules in the concrete bridge. The general two-batch problem has an exact ballot formula and, when the batch sizes agree, an exact distribution of full-buffer visits. These are statements about the abstract schedule rules; using them for another tape still requires independently proving its legality is described by those rules.

## Any two sizes

Let r≥s≥1 be the sizes, with each batch labelled, and cap spare occupancy at r. A batch of size u has u distinct adds and u distinct drops. Define
```
B(r,s) = Σ_(a=0..r−s) binom(a+s−1,s−1)
          [binom(r−a+s,s) − binom(r−a+s,s−1)].
```
The number of schedules obeying precedence, cap and no early return is
```
2 (r! s!)² [B(r,s)−1].
```
Fix the internal order of labels in each of the four groups (large adds, large drops, small adds, small drops). The smaller batch's nonempty occupancy interval cannot contain the large peak r, so it lies entirely before or entirely after it; reversal exchanges these cases. Take the before case. At the smaller peak s there have been a large additions, with a≤r−s. Until the last small addition there are a large adds and s−1 small adds in arbitrary order, giving binom(a+s−1,s−1). After that peak and through the last large addition, merge r−a large adds with s small drops. A valid merge never raises their difference above r−a−s. Reversing the merge gives the ordinary nonnegative ballot walks with r−a up-steps and s down-steps. Reflection at the first forbidden step gives the bracketed binomial difference. The large drops are then forced to come last. The only premature zero is when the smaller batch has completed before the first large add, and there is exactly one such merge for the fixed label orders. This proves the formula.

At s=1 the sum is r(r+1)/2, so it recovers the previous (r!)²[r(r+1)−2]. For example (r,s)=(3,2) has B=9 and exactly 2,304 labelled schedules. For fixed s, B(r,s)∼r^(2s)/(2s)!: the leading summand is a^(s−1)(r−a)^s/[(s−1)!s!], and the normalized sum is its beta integral on [0,1].

## Equal batches and full-buffer visits

For r=s≥2 the count reduces to 2(r!)⁴(C_r−1), where C_r is the Catalan number. Indeed after the first r-sized peak the two batches interleave one batch's drops and the other's adds. The deficit below full capacity is a Dyck path of semilength r. Its one all-up-then-all-down word is the prohibited early-zero schedule. If k is the number of returns of this Dyck path to zero (count its endpoint), then the schedule visits the full buffer k+1 times: the first peak contributes one and each Dyck return contributes one. The number of schedules with exactly k+1 such visits is
```
2(r!)⁴ [ k/(2r−k) · binom(2r−k,r−k) − 1_(k=1) ],   1≤k≤r.
```
To obtain the bracket, decompose the Dyck path into k irreducible excursions. Their series is zC(z), where C=1+zC². The elementary coefficient formula [z^n] C(z)^k=k/(2n+k) binom(2n+k,n) follows by Lagrange inversion with C−1=z(1+(C−1))², and gives the result at n=r−k. The removed word has exactly one return. Consequently equal batches of size 2 need **three** visits to capacity, while equal batches of size r≥3 can attain two. This difference is invisible if one records only the peak capacity.

An independent unlabelled dynamic count over the two progress indices checked 401 pairs with r≤30 and r+s≤45.

This exact ballot translation complements [the concrete visit metric for the four Gilbreath islands](https://github.com/eliottcassidy2000/math/blob/d21e499b0d6ce3c808387eaf16216ee119685731/research/heraclitus-gilbreath-two-spare-slots-connect-optimal-banks.md). Neither model establishes prime adjacency.
