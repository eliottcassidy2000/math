# A two-sided compensated 248-gap certificate with three guard cells

On the same actual 248-gap plate and stepped guard, allow **any number of earlier and later gaps to shrink by nonnegative even amounts**, and put their entire combined loss into the marked gap. Fix the left anchor at k−235, the right anchor at k+180, and the prefix outside this range. Thus the 234 earlier gaps end at k−234,…,k−1 and the 180 later gaps end at k+1,…,k+180. The endpoints of the **marked gap** itself may now both move. This extends the [arbitrary left-only compensation](https://github.com/eliottcassidy2000/math/blob/012557a8a67ef7b331af7dff5ff8367b853d06e1/research/gilbreath_248_monotone_compensation_wheel.md) across the marked gap.

**Certificate.** A uniform raw wheel through **31**, plus checks at
```
offset k−10: 41
offset k−5 : 37
offset k−3 : 37 and 43
offset k   : 457
```
leaves exactly **26 raw lifts**, including the reference. The three cap-four cells
```
(+98, depth 172),   (+66, depth 195),   (+160, depth 172)
```
exclude all 25 nonreference lifts. No two named cells from the supplied guard (including its in-strip baseline) suffice after exactly those wheel checks. This concerns the fixed supplied plate and monotone transfers within it; it is not a bound on arbitrary prime gaps.

## Independence only after keeping both accumulated spans

Starting from the fixed left anchor, track the amount l withdrawn so far. At each transition, the next prime label is the old p minus the new l. From the fixed right anchor, run the same program **backwards**, adding its cumulative amount r to each shifted label on that side. Positivity requires each single withdrawal to be a nonnegative even amount strictly smaller than the original gap. Each side needs just one state coordinate for the wheel and can be enumerated backwards from its terminal sums. Any left solution and any right solution can now be combined: the new marked gap is exactly 248+l+r. Taking independent ends **without** the relation 248+l+r would be wrong.

A uniform wheel through 41 leaves 17 left and 3 right words. On the left, using only uniform primes through 31 and the localized checks 41 at k−10 and 37 at k−5 and k−3 also leaves 17 words. They are the same words, since these conditions are weaker and the counts agree. On the right a uniform wheel through 31 already gives the three words with total shifts 0,6,10; the latter two each use only the first later gap. Thus the weaker uniform wheel and these three local prime checks give exactly the same 51 paired raw words as the stronger uniform wheel.

The five full guard passes among those 51, written as totals (l,r), are
```
(0,0), (0,6), (16,6), (22,0), (30,6).
```
The three r=6 passes all move p_k to the *same* composite 191913037 = 457·463·907. Its factor is 457, not 199 (199·964387 is 191913013). The left-only (22,0) pass moves p_(k−3) to 191912741 = 43·367·12161. After the two local vetoes at k and k−3 there are 13 left words and 2 right words. Testing the 25 genuine alternatives by the guard and covering their failed-cell sets gives the claimed three cells and rules out every pair. We do not claim that the named prime-check set is globally minimum.

A [standalone exact replay](https://github.com/eliottcassidy2000/math/blob/256ad5f46618620b5de53b67ab8e81abaa677da4/research/replays/gilbreath_248_two_sided_wheel_local_primes.cjs) uses the re-sieved original anchor, sparse integer DP, explicit enumeration of the surviving terminal states, and a bitmask test of every two-cell candidate.

## A separate check: two payers without imposing the wheel, in steps of 12

If exactly two distinct gaps shrink by positive multiples of 12 (so precisely three raw gaps are edited including the marked one), the guard admits **exactly three** repairs. Each uses one left and one right payer:
```
left offset   left loss   right offset   right loss   new marked gap
−43           12          +22            12           272
−9            12          +22            12           272
−9            12          +10            36           296
```
All three are rejected by just the old mod-five check at k−2, which becomes 191912755 in each. In particular there is no passing word with two left payers in the watched predecessor cone, and the old one-payer maximum 260 does not carry to three raw edits.

The full watched raw plate contains 228 positive transfer options inside the k-ending depth-235 cone and 175 outside it. Test all 25,678 distinct-gap inside/inside pairs and all 39,900 inside/outside pairs; 682 and 522 respectively survive the k-ending cell alone. Two outside payers cannot alter its predecessor toll 252 and adding at least 24 fails that cell. If a single payer is entirely outside the supplied raw plate, its amount still affects the marked gap but none of the guard's other raw inputs. For a given inside payer with new predecessor toll S, the marked gap must be at most S+4 or its boundary cell is too high. That gives a finite 14 additional amount tests, none passing. Thus the classification also excludes invisible outside payers, under this model with all other gap sizes frozen. The [second replay](https://github.com/eliottcassidy2000/math/blob/ba577970750db1f65ff2cc204fd8687451ddedd5/research/replays/gilbreath_248_two_payers_mod12.cjs) checks the direct finite census.

Archive connections: [210-wheel currents](https://github.com/eliottcassidy2000/math/commit/3672cd9004b3bfce8496096da0eb94e6fc1abf06) distinguish global residue screening from which transition is active; [998001 digit carries](https://github.com/eliottcassidy2000/math/commit/40aaa6ec4e78d541b0fec28366e03f4ca14facd0) retain the cumulative moved span instead of the full decomposition; [the exact two-exit cutoff](https://github.com/eliottcassidy2000/math/blob/d12b0d73b5b2d8850ce7ea5afb0713ceebfdcfda/research/gilbreath-shared-donor-monotone-two-exit-cap-threshold.md) likewise keeps the common comparison before projecting. Neither certificate covers arbitrary nonmonotone edits or supplies an infinite cap at the wall.
