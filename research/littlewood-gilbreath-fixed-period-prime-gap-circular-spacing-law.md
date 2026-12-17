# Fixed periodic prime gaps: the sharp coefficient is a circular-gap mean

The [fixed-ratio two-gap theorem](https://github.com/eliottcassidy2000/math/blob/6900042c4aa4cd7dc42de20be0fe2ee0e9c835b5/research/ramanujan-gilbreath-fixed-ratio-two-gap-logarithmic-constant.md) has a higher-track analogue. Fix positive integers a_0,…,a_(k−1), let S=sum a_i, and let U be the set of their k partial sums starting with zero and not including S. The full gaps at scale h are 2h a_i repeated in that order. Keep each full gap at most G. For b in (Z/S)× let δ_b be the largest circular spacing of the set bU in Z/S, **divided by S**. If S=1 use one class and δ=1. Then the sharp maximum admissible site count is
```
(C+o(1)) log G,    C = k / mean_(b units mod S) (1/δ_b).
```
The same expression is an unconditional upper bound for actual consecutive primes, uniformly in starting height. Matching the lower coefficient for actual consecutive primes is conditional on Dickson. Starting on another phase of the fixed word only translates U modulo S, so it leaves the coefficient unchanged.

## Exact circle rule and its asymptotic

Consider the km sites of m full blocks. For an odd prime q not dividing hS, divide offsets by 2hS modulo q. Track i is then the length-m residue interval starting at c_i, with S c_i≡U_i mod q. Those intervals cover Z/q exactly when the largest clockwise gap between the c_i is at most m (allow duplicate c_i if q is small). For q∤S write
```
S c_i = U_i + q t_i,   t_i ≡ −U_i q⁻¹ mod S,   0≤t_i<S.
```
For all q>S this is the representative 0≤c_i<q. Thus each normalized starting point differs from t_i/S by <1/q, and the largest gap in integer units is q δ_(−q⁻¹) + O(1), uniformly. The same bound with an enlarged constant covers the finitely many smaller q∤S. Therefore the product of odd primes q∤S for which the m-block intervals cover Z/q is forced to divide h, and the logarithm of that product is
```
m · (1/φ(S)) Σ_b 1/δ_b + o(m).
```
Indeed in each reduced residue class the prime cutoff is m/δ_(−q⁻¹)+O_S(1), so apply the [prime number theorem for arithmetic progressions](https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf) and note that inversion and negation permute the classes. For sufficiency take h equal to that product times the radical of the odd part of S; this masks the finitely many primes q|S as well. The factor 2 already handles q=2. The resulting h is the sharp exponential scale up to subexponential factors. Since G≥2h max a_i, taking integer m just below the asymptotic threshold proves the claimed coefficient. Partial last blocks add at most k−1 sites.

For actual primes one divisible entry could be q itself. The set of obstructing primes for m blocks lies below km, simply because there are km sites. Discard the first ceil(km/(2hS))+1 full blocks so that the remaining sites exceed km. If m tends to infinity, h tends to infinity: bounded h would allow a fixed q not dividing 2hS, and two q-point laps on one track would contain two multiples of q. Thus discarding costs o(m). Apply the forced product to the suffix: all its obstructing primes are now strictly below its site values. This proves the same upper bound without any dependence on starting height.

For the conditional lower bound, assign each omitted offset its own auxiliary prime larger than the whole span and choose a start residue by CRT so every omitted offset is forced composite and no marked offset is covered. Admissibility of the remaining linear forms follows at primes not used in that CRT from the original admissibility, and at the CRT primes from the span choice. Dickson then supplies simultaneous primes at the marked offsets.

## A Fano spacing coefficient

For gap ratio **1:2:4**, S=7 and U={0,1,3}, a Fano difference set. Every nonzero dilation has circular spacing multiset {1,2,4}. This follows by checking multipliers ±1, ±2, ±3. Hence δ=4/7 in every class and the coefficient is **12/7**, not 2 or 3. For ratio 1:2:2, S=5, the two spacing maxima are 2 and 3, each occurring in two classes, so the coefficient is **36/25**. The circular gaps, rather than the size of the difference set alone, are the input to the prime bound. This is a fixed periodic gap lane, not a theorem of periodicity for general Gilbreath rows.

```js
function maxima(S,U){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const out=[];
 for(let r=1;r<S;r++)if(gcd(r,S)===1){
   const W=U.map(a=>r*a%S).sort((a,b)=>a-b);
   out.push(Math.max(...W.map((a,i)=>(W[i+1]??W[0]+S)-a)));
 }
 return out;
}
if(maxima(7,[0,1,3]).join()!=="4,4,4,4,4,4"||
 maxima(5,[0,1,3]).join()!=="2,3,3,2")throw Error("spacing");
```
