# Sharp separation threshold for the terminal Pascal row

Let N=k+l−2, a=k−1, b=l−1, p prime, and J the separation valuation of the two Hasse-read sites. This complements [Fermat's inverse-column formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a413b7e261efaa84d3253cfffed17c8122ba3363/research/fermat-project11-two-witt-jets-pascal-carry-precision.md), [Euclid's winning-digit rule](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5e08db8a3d1137ce83ae06f6c806a49c838e45f2/research/euclid-two-witt-jets-optimal-splits-at-all-separations.md), and [Neményi's near-radix solution](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f107c0a597ec8cc51a2c54e01454d99a563296de/research/nemenyi-project11-two-jet-near-radix-exact-any-separation.md). It prices supplied derivatives in the scalar model.

**Sharp threshold for every split.** Write N_i for the digits of N in base p. The terminal Pascal row gives the exact maximal loss for **every allocation** if and only if
```
J ≥ max_{i<j, N_i<p−1, N_j>0}
      (j−i)/(p^i + Σ_{h=i}^{j−1} N_h p^h).
```
Take an empty maximum as zero, then round up if an integer threshold is wanted. This is a scan of digit intervals, not of splits. For p=2 and N=45 the threshold is 1/2, so every positive separation suffices, versus the previous general sufficient J≥5. For N=517 the extremal ratio is 8/6; the maximizing run starts at digit 1 and ends at 9.

For the proof, compare row N−d to row N in the inverse-column formula. Its extra loss for an allowed column x (x≤N−d, with x=a or b) is
```
−dJ + v_p((N)_d) − v_p((N−x)_d),
```
where (n)_d is the falling factorial. Among allowed x, the last valuation is minimized by N−x=d, because (y)_d=d! binomial(y,d). Thus the largest extra loss over splits at distance d equals v_p binomial(N,d)−dJ, exactly. Subtract d from N in base p. Every uninterrupted borrow run from i to j−1 uses at least p^i+Σ_(i≤h<j) N_h p^h of d, with all other digits nonnegative. The ratio of total run lengths to d is at most the best single-run ratio. Conversely take just the forced minimum digits of an allowed single run: the borrow begins at i, continues through j−1, terminates at j, and nowhere else. Kummer's borrow count gives the displayed ratio, including its sharpness.

**Closed best split in the middle-separation range.** Let L=floor(log_p N). If 2J≥L, only d=0 and d=1 can lower the saving from the largest possible loss (N+1)J. Write v=v_p(N). For v>0 let w=max(0,v−J). Then the best saving is L−w. Set i=v_p(a). The complete winning list has i≤w and an uninterrupted borrow from i through L−1 in N−a. In particular its number of ordered splits is
```
(p^v−p^(v−1−w)) N_L ∏_(v≤h<L)(p−N_h).
```
For example N=24, p=2, J=2 gives saving 3 and a in {9,10,11,13,14,15}. To see the formula, row N−1 subtracts a penalty max(0,v−J−min(v_p(a),v_p(b))) from the terminal saving, by the exact one-step binomial identity. If i<v the row-N carry count is at most L−i, with equality exactly for the stated uninterrupted run; if i≥v the count is at most L−v, too small. Count the allowed digits at each first borrow i≤w and sum a geometric progression. The endpoint splits have zero saving and do not attain this positive maximum. For v=0 the one-step row cannot lower the saving at all; use Euclid's terminal winning rule unchanged. For N=p^L this specializes to Euclid's count in this separation range.

**Exact arbitrary J without enumerating split labels.** To test saving ≥s, ignore dJ≥s. For each d that remains, track the outgoing borrow and number of borrows, capped at s−dJ, in both (N−d)−a and (N−d)−b. Read the digits of a from low to high and compute b=N−a with one more subtraction register. At termination reject a>N; any other subtraction that ends with a borrow is out of its permitted column range, so impose no constraint from that branch. All other branches must reach their capped count. This finite digit DP gives the optimum, number of splits, and witnesses, also below the middle-separation regime. Its size is polynomial in digit length if the number of inspected rows is fixed; no small complexity claim for an unrestricted number of rows.

Checked the sharp threshold by testing all binomial valuations in 1,200 rows for p=2,3,5,7 and N≤300, and the middle-separation values and counts in 1,135 instances. The borrow-run threshold marks exactly when retaining only the terminal row is justified, not when a specific split first becomes optimal.
