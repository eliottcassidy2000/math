# A grammar for the fastest period births on the Rule 30 rim

In the [time-column rim transfer](https://github.com/eliottcassidy2000/math/commit/b3c3a4853120c8c93209361e9a26e4d2124dd39d), mark a step 1 if the joint period doubles, and 0 otherwise. As long as the current period stays at least four, the following substrings are forbidden in the period-growth record:
```
111,  11011,  1101011.
```
Consequently after L columns this part of the history can contain at most 4L/7+2 doubles. In particular, starting at the period-four activation, reaching period 2^k requires at least (7/4)(k−2)−O(1) further sites. This is a fastest-growth bound, not a bound on the latest failure at a fixed horizon.

## Folding across a newly doubled clock

For time columns a,b the next column c solves Δc=a OR b, with Δ forward difference over F₂. If the minimal joint period of (a,b) is d and a doubling occurs, c(t+d)=1−c(t). Fold the next OR over t and t+d: with old b repeated, the paired XOR equals 1−b(t). Thus two consecutive doubles require odd weight of that old b over d when d is even. A freshly doubled column has weight d on its 2d-cycle, which is even. Applied one step later this rules out 111.

Suppose two consecutive doubles start at d≥4 (a power of two), producing c of period 2d and e of period 4d. The next step is quiet and gives f with Δf=c OR e and period dividing 4d. In fact the sum of f over each of its two time-parity rails is even. To see this, on either rail pair its neighboring points in pairs spaced by two time steps. Their sum is two consecutive Δf entries, so the total is the sum of Δf over two residue classes mod four. Fold across t and t+2d: e flips, c repeats, and the pair reduces to 1−c. Since c flips across d, a multiple of four, the zeros of c in the selected two residue classes over 2d number exactly d/2, an even number.

In particular f has even total weight, so after one more double there cannot be an immediate follow-up double (it would require odd weight of f). This rules out 11011. To rule out 1101011, name the next newborn after f by g; it is anti-periodic across 4d. The following quiet step produces h with Δh=f OR g. Summing h is the sum of Δh on one time-parity rail. Folding across 4d gives the number of zeros of f on that rail over 4d, even by the preceding paragraph. Since h has even total weight, the would-be final two doubles cannot be consecutive.

## Counting and an independent earliest-birth replay

Treat each run of two ones as the start of a block until the next such run. If s isolated ones intervene, there are s+1 zero gaps, with one extra zero necessary for s=0 or 1 by the two longer forbidden words. The block's one-density is therefore at most 4/7: for s≥2 it is ≤(2+s)/(3+2s), maximized at s=2; the other cases are at most one half. The initial and terminal pieces contribute an additive at most two, giving the bound. If a path temporarily drops below period four, take the suffix after its last such visit before the target; it restarts at period four and has no more than the original length.

The exact earliest additional columns for first births from 2² through 2¹⁵ are
```
0,1,3,4,6,9,10,12,14,16,18,20,22,24.
```
Breadth-first search uses the initial pair (0xA,0xC) at period four and the local integral. On an even derivative retain both integration constants; on an odd derivative retain one, since rotating by the old period exchanges the two and preserves all future reachability. Re-minimize the joint period, merge identical pairs at their first visit, and stop when the target is reached. This checked 33,381 pair states through the last birth. Literal witness: with first repeat r=2, use low-site-first seed integer 0x1040401. Its first disagreement at time 16384 is exactly site 27, verified by the direct update, and its prefix through site 27 returns at time 32768. This establishes the fastest birth there, not an extremal-long-delay result.

## Archive draws

- [Two shortest gaps in the backward Rule 30 inverse](https://github.com/eliottcassidy2000/math/commit/09ac46ef98c377ed3ccc08aeb514955bad56f989): distinguish doubling in an inverse periodic-tail construction from the forward temporal column growth studied here.
- [Forbidden-word necklace certificates](https://github.com/eliottcassidy2000/math/commit/ea1779070784b0b22c962ea5629aa2320c6484e3): convert a local forbidden pattern into a global density bound.
- [Marked Jacobsthal ranks versus ordinary doubling](https://github.com/eliottcassidy2000/math/commit/eaa30c1340f9d178fa076326a6c3c9c0a99b5170): keep the index of period birth separate from the length of the later returning tail.
