# Parity-rounded suffixes recover the exact cap-only Gilbreath ledger

In [the suffix-charge ledger](https://github.com/eliottcassidy2000/math/blob/6a8e1f72a33a77bc7ed05dd497ce0ce74abd6ce0/research/gauss-gilbreath-suffix-charge-overlapping-height-ledger.md), a predecessor of height at most H can raise the current column as far as H. If the already-tracked predecessor parity disagrees with H, that reset height is impossible. The correction gives an exact local maximum and a strict gain in a valid Pascal restart coset, without reading a new bit. This is a local certificate, not a new claimed width on the prime anchor.

## Exact maximum for the cap-and-parity relaxation

Fix the predecessor parity word q(r), time-zero cap B≥1 on the current column, and predecessor caps H(r)≥q(r). Allow each predecessor magnitude independently to be any nonnegative integer of parity q(r) at most H(r); the actual triangular completions form a subset of this relaxation. Write H*(r)=H(r)−1[H(r) mod 2≠q(r)] and Q(s,t)=sum of q on the half-open interval [s,t). The largest possible current height at time t over the relaxed completions is exactly
```
max{ B−Q(0,t), max_{0≤r<t} [H*(r)−Q(r+1,t)] }.
```

To prove this, first fix initial current parity p(0). The current parity is then p(r+1)=p(r) xor q(r). Its least possible value is p(r) at every r: it is attainable initially and using the least possible input q(r) maps p(r) to the least possible child |p(r)−q(r)|. If its largest possible value is X(r), the exact next maximum is
```
max{X(r)−q(r), H*(r)−p(r)}.
```
The two cases of the absolute difference give the upper bound. Both endpoints are obtainable by independently choosing current and predecessor extremes in the appropriate order (if one signed difference is negative, the other is nonnegative and dominates). Unroll the recursion. For the initial term optimize by choosing p(0)=B mod 2. For each reset term optimize separately by choosing p(0) so that p(r)=0. Both initial parities are permitted because B≥1. The maximum over the choices and reset indices commutes; it does not require one completion to attain all terms at once.

## Compress an entire cap plateau to one charge

If H is constant on r∈[l,u], the minimum penalty to pay against H is
```
H even: Q(u,t).
H odd:  Q(u+1,t) + 1[Q(l,u+1)=0].
```
For an even cap, the disagreement penalty is q(r) and so its sum with the reset suffix is Q(r,t), minimized at the last tick u. For an odd cap, if a 1 appears in the plateau, take its last occurrence; that attains the bare post-plateau suffix Q(u+1,t). If the plateau contains no 1, every candidate reset loses one extra unit since the odd cap itself is impossible. This is exact and gives a one-extra-tick extension on even seams, and a zero-run bonus on odd seams.

For an uncertain Pascal source word, keep the same minimization over *complete words* in each of these formulas. On an odd plateau, one may also take the smaller of (i) one plus the minimum suffix charge conditional on the plateau identically zero and (ii) the minimum suffix charge with at least one plateau bit one. The latter is a union of affine slices obtained by pinning one plateau bit at a time. This description is optional for well-behaved charge solvers; it shows precisely what extra information is needed.

### Strict local example without a new bit

Start at B=2. Let the predecessor cap be 2 at tick 0 and permanently 1 from tick 1. The legitimate distance-one restarted parity coset with local differences 11 is {010,101}. At time 2 the initial term is at most 1 since the first two ticks contain one odd. The even reset plateau at tick 0 also gets one charge across those two ticks, and the other reset is at most 1 already. Thus height 1 is certified at tick 2 and stays certified. The old ledger cannot certify it at tick 2: it ignores tick 0 on that reset, and the tick-1 suffix can be zero. It first certifies at tick 3. 

I checked the plateau formulas against all 24,552 choices of binary words through length 6, subintervals and caps through 11, and the exact relaxation by explicit magnitude enumeration on 1,240 constant-cap cases through length 5. The analytic proof does not depend on those checks.
