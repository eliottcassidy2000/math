# The exact fixed-linear seam spectrum, including mixed edit bands

**Status: PROVED for each fixed band at sufficiently large rank.** The [fixed linear stability theorem](https://github.com/eliottcassidy2000/math/blob/93590183c9cd414040cc2cf0dc54634d43cc47b0/research/additive_seam_fixed_linear_window_finite_edit_theorem_20261213.md) puts all assignments in a fixed linear window within bounded row distance of a pullback. This note replaces the resulting finite search by three small marginal lists, giving all integer costs in that window. It agrees with [Galois's concurrent pure cheap-edit formula](https://github.com/eliottcassidy2000/math/blob/9a999fb13e9920e01d4efab1622098061912d868/research/additive_seam_complete_cheap_edit_bands_20261213.md).

Let q=2^n, M₀=8 binom(q/8,2), and K be the common direction of the optimum's eight fibers. An edit is cheap if its covector is nonzero on K (solo cost 3q/8); it is expensive if it is nonzero but annihilates K (solo cost q/2). With k fixed edits, the only interaction is on their shared comparisons: if both endpoints would toggle a pair, its correction is +2 in the same fiber, −2 in different fibers. Otherwise it is zero.

## Exact bands

Fix a nonnegative integer w and look at bounded offsets from M₀+wq/8. Set b=w mod 3 in {0,1,2}, and a=(w−4b)/3. If a<0 there is no such band (this excludes w=1,2,5). Otherwise define T(a;s) to be the sum of the largest a entries in the eight decreasing lists

    s_i, s_i−1, s_i−2, …        i=1,…,8.

For a=0 the sum is zero. Define L=binom(a,2)+F by the following **three-list formula**:

- b=0: F=T(a;(0,0,0,0,0,0,0,0)).
- b=1: F=T(a;(1,1,1,1,0,0,0,0)).
- b=2: take the largest of
      T(a;(2,2,2,2,0,0,0,0)),
      1+T(a;(1,1,1,1,1,1,1,1)),
      1+T(a;(2,2,1,1,1,1,0,0)).

Then the exact offsets are **all even integers from −2L to 2 binom(a,2)**. For instance w=7 (one cheap and one expensive edit) gives −2,0; w=8 (two expensive) also gives −2,0; w=10 gives −6,−4,−2,0,2. The b=0 case has L=T₈(a), the balanced eight-partite Turán edge count.

Precisely, for any fixed real C, all costs in the range 0≤M−M₀≤Cq are, for sufficiently large n depending on C, the displayed finitely many bands intersected with that range. Equivalently for a fixed w all costs at a bounded offset from its center are as above. The exact formulas are rank-independent only in this fixed-window sense, not for k growing as a power of q.

## Why arbitrary interactions involving the cheap rows can be realized

Use a vector space splitting into K and three quotient coordinates. Fix any multiset of phases in F₂³ for the edited rows and choose their K-projections affinely independent. At row i, the k−1 K-projections of the differences to the other edited rows are independent. A cheap covector can prescribe independently every evaluation on those differences: take quotient part zero and solve on those K-directions. If all requested values are zero, make the form nonzero on one spare K direction. Thus for dim K≥k, this works for every chosen pattern. Expensive forms are simply fixed nonzero forms on the quotient.

For given expensive centers and forms, the expensive-expensive correction is −2J, with J the number of mutually toggled pairs among those rows (no same-fiber one can toggle). Between cheap rows any pair interaction can be chosen. For a mixed pair it can be chosen precisely when the expensive end evaluates to one on the phase difference; in particular no mixed pair within a fiber can contribute. All these choices are independent by the preceding linear prescription. This proves that every integer correction between the extreme sums of signs is realized for that profile. For arbitrary actual, possibly dependent, rows the same endpoints are upper and lower bounds, so using independent layouts loses no possible extreme.

## Why at most two expensive rows suffice and where the marginal lists come from

The leading coefficient is w=3a'+4b'. If b'≥3, replace three expensive edits by three cheap edits in the same phases and add one more cheap edit in any phase. The leading coefficient is unchanged. Reproduce all old mutually toggled comparisons involving replacements, and switch off every comparison to the extra edit. Keep those between remaining expensive rows. The construction on independent K coordinates makes this possible, including the asymmetric mixed pairs. Repeating removes batches of three expensive edits and proves that the attainable correction set is already realized at the smallest nonnegative b≡w mod 3. For the global classification, use the fixed-window stability theorem to bound row counts. Every shared comparison changes the offset by at most two, so the leading coefficients cannot alias once q is large.

For the reduced b≤2, put n_i cheap rows in phase i. The number of cheap-cheap cross pairs is binom(a,2)−Σ binom(n_i,2). Add J and Σ s_i n_i for the eligible mixed pairs; here s_i is the number of expensive rows whose translated one-set in the quotient contains phase i. The maximum over the cheap placements is exactly binom(a,2)+J+T(a;s): the next row put in phase i adds marginal s_i−n_i to the last two terms. The decreasing marginal lists make choosing the largest entries exact (ties can always select an initial segment of each list).

One expensive edit sees an affine half of the eight phases. With two expensive edits their visible halves either coincide, are complementary, or intersect in two phases. If they coincide both centers lie outside that common half, so J=0. If complementary each center lies in the other's half, so J=1. If crossing, the maximum J=1 is attainable by placing each center in the other's half and outside its own. These are exactly the three b=2 cases above.

For the positive endpoint put all cheap rows in one phase, with J=0 (take the expensive rows in the same phase if there are two). This gives precisely +2 binom(a,2). A pattern attaining the negative endpoint can switch off its variable interactions one by one, up to 0 or −2 according as its J is 0 or 1. The positive construction covers every nonnegative even offset. Hence there are no parity-respecting gaps between the endpoints.

## Finite controls

The replay checks the greedy marginal calculation against all small cheap-row distributions for every profile, then reproduces the first mixed bands. Rank and sharpness in the theorem use the construction above, not the small tables.

```js
const C=n=>n*(n-1)/2;
function top(a,s){return s.flatMap(v=>Array.from({length:a},(_,j)=>v-j)).sort((a,b)=>b-a).slice(0,a).reduce((x,y)=>x+y,0)}
function brute(a,s){let best=-Infinity;function rec(i,u,b){if(i===8){if(!u)best=Math.max(best,b);return;}for(let n=0;n<=u;n++)rec(i+1,u-n,b+s[i]*n-C(n));}rec(0,a,0);return best;}
const profiles=[Array(8).fill(0),[1,1,1,1,0,0,0,0],[2,2,2,2,0,0,0,0],[1,1,1,1,1,1,1,1],[2,2,1,1,1,1,0,0]];
for(const s of profiles)for(let a=0;a<=8;a++)if(top(a,s)!==brute(a,s))throw Error("marginal");
function endpoints(w){
 const b=w%3,a=(w-4*b)/3;if(a<0)return null;
 const F=b===0?top(a,profiles[0]):b===1?top(a,profiles[1]):
  Math.max(top(a,profiles[2]),1+top(a,profiles[3]),1+top(a,profiles[4]));
 return [-2*(C(a)+F),2*C(a)];
}
const ex=Array.from({length:14},(_,w)=>[w,endpoints(w)]);
if(JSON.stringify(ex.slice(6,13))!==JSON.stringify([[6,[-2,2]],[7,[-2,0]],[8,[-2,0]],[9,[-6,6]],[10,[-6,2]],[11,[-6,0]],[12,[-12,12]]]))throw Error(JSON.stringify(ex));
console.log(ex);
```
