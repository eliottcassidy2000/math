# Sharp total driver-error margin for a Gilbreath seam

Start with the [marked midpoint death clock](https://github.com/eliottcassidy2000/abstract-structures/blob/0efbef7c7d8a0d2d5f28877148ee00bc9cc05e34/abstract-concepts/gilbreath-periodic-marked-death-clocks.md) and [the signed perturbation test](https://github.com/eliottcassidy2000/math/commit/d7c0c9b89b30c6ae3311e248b562dd7cba4d8822). The latter retains a chosen fold itinerary. Here the drivers may change in any way; there is no assumption that the perturbed itinerary uses the same signs.

## Exact cost, no itinerary hypothesis

Fix a nonempty driver word e_0,…,e_(k−1) of nonnegative integers. Start at distinct nonnegative integers x,y of the same parity. Each shared fold sends h to |h−e_j|. Let c_j be the midpoint of the original pair immediately before fold j. For an integer r between 1 and half the initial distance, the minimum total driver edit cost Σ|e'_j−e_j| that makes the final distance **strictly less than 2r** is
```
       min_j max(0, |c_j − e_j| − r + 1).
```
The case r=1 is exact forced merger. The minimum always has a single-site realization (or no edit if the distance is already small). It remains exact when initial heights and all allowed drivers are in the same fixed cap [0,C].

Proof. With half-width ρ and midpoint c, the new half-width is min(ρ,|c−e|). Thus at the first perturbed contraction below r, the perturbed midpoint c'_j must satisfy |c'_j−e'_j|≤r−1. Running the same input height in both words gives pointwise deviation at most Σ_(i<j)|e'_i−e_i| by the inequality ||u−e|−|v−f||≤|u−v|+|e−f|. The average of the two height tracks obeys the same bound, even if their order flips. The triangle inequality now gives |c_j−e_j|−r+1≤Σ_(i≤j)|e'_i−e_i|. Conversely take a minimizing j and replace e_j by the closest integer in [c_j−r+1,c_j+r−1]; it lies on the segment from e_j to c_j when an edit is needed. Hence the replacement is nonnegative, also capped when all original heights and drivers were capped. Earlier folds are unedited, the replacement contracts as required, and all later common folds are nonexpansive.

For a finite bank, the minimum total cost of losing injectivity is the smallest pair-merger margin over all same-parity original pairs (infinity if there are none). Checking only original neighbors is insufficient: driver 2 merges 0 and 4 while leaving 2 distinct. This bank statement is about losing **one** distinction, not merging the whole bank simultaneously.

A periodic prescribed word with a surviving pair at distance two has an exact infinite-horizon lifetime margin: take the minimum clearance over the transient and the safe center cycle, scanning at most two words on the cycle. The midpoint clock gives a finite scan even if the perturbation is not periodic. If one only has per-site error bounds, sum them for a sufficient certificate; they need not allow the sharp one-site adversary. The result controls total absolute error on a shared suffix, not an error budget already proved for primes.

## Exhaustive replay

All nonnegative driver words of lengths 1–4 from {0,…,4}, all distinct same-parity pairs in [0,4], and all admissible target radii: 3,900 base cases and 2,034,500 comparisons with possible perturbed words under the same cap.
```js
const words=(n,B)=>Array.from({length:(B+1)**n},(_,u)=>
  Array.from({length:n},()=>{const z=u%(B+1);u=Math.floor(u/(B+1));return z;}));
for(let n=1;n<=4;n++){
 const ws=words(n,4);
 for(let x=0;x<=4;x++)for(let y=x+2;y<=4;y+=2)
 for(let r=1;r<=(y-x)/2;r++)for(const w of ws){
  let a=x,b=y,m=Infinity;
  for(const e of w){
   m=Math.min(m,Math.max(0,Math.abs((a+b)/2-e)-r+1));
   a=Math.abs(a-e);b=Math.abs(b-e);
  }
  let exact=Infinity;
  for(const v of ws){
   let a=x,b=y,cost=0;
   for(let i=0;i<n;i++){cost+=Math.abs(w[i]-v[i]);a=Math.abs(a-v[i]);b=Math.abs(b-v[i]);}
   if(Math.abs(a-b)<2*r)exact=Math.min(exact,cost);
  }
  if(exact!==m)throw Error([x,y,r,w,m,exact]);
 }
}
```
