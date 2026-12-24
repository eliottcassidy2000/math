# Optimal date side information for noisy Collatz count decoding

This extends [the exact consecutive-date spacing test](https://github.com/eliottcassidy2000/each-problem/commit/85a8a6731280569199f964d605774bdf72be6575) of Heraclitus. What is the minimum number of messages needed about the date if a message can name *any subset* of a date window, rather than a consecutive interval? The answer for long windows is an exact integer capacity, with an explicit optimal partition.

Use the same clock P and phase stride ω, with ω/P irrational. For target y, write w=ωN−Pk for the reference log-height of the count pair (N,k) in its determinant-one integer chart. Let ℓ bound the correction log-width and δ bound absolute log-measurement error. Set r=ℓ+2δ and assume 0<r<P. In the abstract band model (all integral counts and every correction in the allowed interval), let
```
   K = ceil(P/r)−1 .
```
For every sufficiently large W, the smallest number of date menus that partition any W consecutive dates and guarantee count-pair decoding is **ceil(W/K)**. Thus the exact fixed-length side-information budget is ceil(log₂ ceil(W/K)) bits. A best menu has K dates in sufficiently long windows. These are sharp observer capacities, not claims that actual visitor paths realize every ambiguous band.

## Circular packing and the partition

The date's phase is z_N=ωN mod P. Different counts of the same date are at least P apart in log-height, so they can be separated under r<P. For different dates, the minimum over the integer lifts k is exactly the circular distance of their phases. A menu is therefore valid if and only if every two different phases in it have circular distance strictly larger than r. This is also the sharp obstruction for unrestricted abstract bands; equality can give a shared measurement. This necessity is for the abstract chart; positivity of counts or actual trajectories may remove some failing candidates. For any fixed W and sufficiently large window start, all differences under discussion can also be realized by nonnegative count pairs before imposing trajectory constraints: take both underlying operation counts large, and use coprimality to realize the starting date.

Each valid menu has at most K dates: for two or more, all adjacent circular gaps exceed r, so their sum P exceeds the menu size times r. Singletons also obey the bound. Thus ceil(W/K) menus are necessary.

For construction sort the W phases circularly, index them 0,...,W−1, and assign each phase its sorted index modulo m=ceil(W/K). All forward index gaps in a nonsingleton menu are at least W/K−(K−1): ordinary gaps equal m, and the wrap gap is at least W−(K−1)m. Normalize phases by P and let D_W be their maximum discrepancy from Lebesgue probability on circular arcs. An arc between consecutive members of one menu with index gap h contains h phase points with consistent half-open endpoints. Its length is at least P(h/W−D_W). Hence this construction works whenever
```
   P(1/K − (K−1)/W − D_W) > r.
```
Irrational rotation has D_W→0, uniformly in window start because translating the entire phase set does not change circular discrepancy. Since P/K>r, the condition holds for every sufficiently large W. This yields exactly m menus, not only an asymptotic proportion. One can also test finite menu partitions directly by sorting actual phases and measuring their circular gaps, without waiting for the displayed sufficient inequality.

## Nonterminating-target shortcut example

Use the shortcut clock P=log₂3, ω=1. For a target not reaching 1, any first-visit path to it lies in a nonterminating orbit. It has distinct departures before the first visit; the [Nikzad–Frinkle–Bagherzadeh Corollary 3.20](https://hexagonmath.org/pdf/2611.00033#page=52) once-counted residue bound gives ℓ<=0.06/ln2. With exact log-height measurements the abstract menu capacity is **18 dates** because ln(3)/0.06 lies strictly between 18 and 19. Consecutive menus can use only 8 dates under this bound: the first obstructing phase difference is date lag 8, ratio 256/243, whose logarithm is <0.06. For lags 1–7 the minimum ratio is 9/8, with logarithm >0.06.

Already within the first 17 dates, the nonconsecutive offsets {0,1,2,3,4,5,6,7,16} give a valid nine-date menu. The least log-height ratio is 2187/2048 from lag 11, and ln(2187/2048)>0.06. Here are exact finite ratio checks; e^0.06 lies strictly between 256/243 and 17/16, as follows by the exponential series (for the upper bound use k!>=2 for k>=2).
```js
const sets=[[1,2,3,4,5,6,7],[8],[1,2,3,4,5,6,7,9,10,11,12,13,14,15,16]];
for(const A of sets){
 let a=4n,b=1n,k0,l0;
 for(const k of A)for(let l=0;l<=16;l++){
  let x=2n**BigInt(k),y=3n**BigInt(l);
  if(x<y)[x,y]=[y,x];
  if(x*b<a*y){a=x;b=y;k0=k;l0=l;}
 }
 console.log(String(a)+'/'+String(b),k0,l0);
}
```
This does not claim the 18-date layout is optimal for every finite W, or that an integer path ever realizes the abstract short-lag obstruction. Under just Plasma's internal exp(0.165) correction factor, the same reasoning gives K=6 nonconsecutive versus 3 consecutive dates, a weaker result independent of that sharper external premise.

## Archive and reading

- [Fixed-core dyadic trace coloring](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_cyclotomic_fixed_core_dyadic_trace_coloring_20261210.md): the same separation problem becomes better posed after choosing which marks may share a tag. Here the tags are date menus and the obstruction is a circular gap, not a divisibility edge.
- [Integral ghost-mark retractions](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_f1_ghost_mark_integral_split_artin_hasse_20261210.md): exact split recovery concerns the named weight slice. The menu decoder likewise recovers the entire named count pair, not merely the phase.
- [One-ray prime-cube additive criterion](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_f1_one_ray_prime_cube_additive_criterion_20261210.md): knowing a set size is insufficient without its literal cyclic support. The construction keeps the sorted phase addresses; sorting by date index instead gives the smaller contiguous budget.
- Fresh [Plasma conditional_starts.tex L701–764](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/conditional_starts.tex#L701-L764) cuts an actual cycle into arcs and tracks branches attached at named sites. The circular packing here cuts a different circle (date phases); it says nothing about which Collatz cycles exist.
