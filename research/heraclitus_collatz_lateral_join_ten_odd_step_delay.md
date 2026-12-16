# Ten extra odd steps still cannot bypass the two-way Collatz delay

This strengthens [the two-way CRT delay](https://github.com/eliottcassidy2000/math/blob/794889c5d7d584ec3b41306689ab6b4360156392/research/collatz-reverse-receipt-haar-aperture-and-two-way-delay.md) and [the common-future odd budget](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/research/collatz-common-future-odd-budget-and-rising-prefix.md). Use the ordinary plus odd-to-odd map x↦(3x+1)/2^a with the exact valuation a≥1. Let n>1 have L initial valuations one, and also satisfy n≡1 mod 3^10. Such n exist with L arbitrarily large by CRT. If z_i is its i-th odd endpoint, i≤L, **no smaller positive odd integer reaches z_i in i+10 or fewer odd steps**. This is a lateral delay at the very same seed and every meeting point along the marked ascent. It does not rule out a join beyond that budget or after that ascent.

## 1. A small budget of nonminimal halvings

For a competing reverse word back from z_i, let j=i+q be the number of odd steps and S its sum of valuation exponents. For j≤i the earlier lower bound applies: in the shifted x+1 coordinate every inverse step is at least multiplication by 2/3, and the marked route attains equality. Thus take 1≤q≤10.

Unrolling the reverse affine maps gives the lower bound on its competing source x,
~~~
x ≥ (2^(S−i)/3^q) · [n+1−(3/2)^q].
~~~
Indeed the reverse subtractive sum before putting back the slope is Σ_(h=1..j) 3^(h−1)/2^(sum of first h exponents), at most (3/2)^j−1, and z_i+1=(3/2)^i(n+1). Since n≡1 mod 3^10 and n>1, n exceeds 573. The ten exact comparisons in the replay therefore force S−i≤floor(log₂(3^q)) for a source x<n. The budget of extra halvings over one per odd step is consequently
~~~
q        1  2  3  4  5  6  7  8  9  10
S−j ≤   0  1  1  2  2  3  4  4  5   5 .
~~~

## 2. A competing route can deviate at most two steps before retracing the ascent

Index reversed steps from 0 and write a_h for an exponent. In shifted coordinates m=x+1, a reverse step is m↦(2^a m+2−2^a)/3. Let h be the first place with a_h>1. In the full shifted source the initial-point term is 2^(S−i)(n+1)/3^q. The constant of the first deviation has denominator 3^(j−h) before factoring out powers of three; multiply all the deviation constants by that denominator. Their later numerator contributions carry factors 3^(l−h), with other factors powers of two.

With at most five extra halvings, the first modified exponent is from 2 to 6. If even, its constant is nonzero mod 3, so no later term cancels it. If odd (3 or 5), it has 3-adic valuation one and can tie only a modified *even* exponent at the immediately subsequent step. The possible tied pairs and their combined maps are
~~~
(3,2):  (32m−30)/9    constant numerator has valuation 1
(3,4): (128m−138)/9   constant numerator has valuation 1
(5,2): (128m−126)/9   constant numerator has valuation 2.
~~~
All later terms have valuation at least two in the scaled numerator; in the third case the pair exhausts the extra budget. It follows that the entire deviation correction has 3-adic valuation −(j−h)+v with v≤2, and v=2 occurs only for (5,2) with no additional deviations. If j−h−v>q, integrality is impossible because the initial-point term has denominator dividing 3^q. Hence h≥i−v.

If h≥i (or no deviation), the competing route actually passes through n; its leftover word of ≤10 odd steps is legal at target 1 since n≡1 mod 3^10. At 1 its positive odd source is at least 1. Its affine reverse slope must exceed 1 when nonempty: a slope less than 1, with strictly negative intercept, would give a source below 1 at target 1. Thus the source at n cannot be smaller than n. The same argument includes i=0.

## 3. Rule out the two remaining lateral seams

* **h=i−1.** The first deviation must have exponent 3 or 5. From z_1=(3n+1)/2 these give respectively 4n+1 and 16n+5. The latter is zero mod 3, so has no odd predecessor, while q further reversals are required. The former is 5 mod 3^10. The remaining q-step inverse word therefore has to be legal also at target 5, but with extra-halving budget at most S−j−2. From target 5 the exponent-one step ends at 3 and stalls. Any longer route must begin with exponent three (or at least five, over the remaining budget), reaching 13, then exponent two, reaching 17. With at most three extra halvings in total after the seam, the suffix can only continue 17→11→7 before stalling. Hence a suffix with budget ≤2 has at most one step; with budget 3 it has at most four. The first nonzero allowance for the original exponent-three deviation is q=4, and budget 3 after it is only possible at q=9,10, so none can fit.
* **h=i−2.** The pair (5,2) is forced. From z_2=(9n+5)/4 these steps give 24n+13 then 32n+17. This is 1 mod 3. There are still q reversals to take, all with exponent one because the pair spent all five extras. Such a step from residue one is not integral.

The modular argument throughout is an exact legality condition: a specified reverse word of length q is integral at precisely one residue class mod 3^q, and the full congruence implies every prefix congruence. It is therefore legitimate to test the short suffix at 1 or 5 even though the actual integer grows with the chosen ascent.

## Exact small-budget replay

~~~js
let out=[];
for(let q=1n;q<=10n;q++){
 const m=3n**q,t=2n**q;let f=0n;while(2n**(f+1n)<m)f++;
 const d=2n**(f+1n),a=(d-m)*t,b=d*(m-t);
 const cap=(a+b-1n)/a;
 if(cap>573n)throw "size";
 out.push(Number(f-q));
}
if(String(out)!=="0,1,1,2,2,3,4,4,5,5")throw out;
const go=(x,e)=>{
 let best=0;
 for(let a=1;a<=e+1;a++){
  const n=2**a*x-1;if(n%3===0)best=Math.max(best,1+go(n/3,e-a+1));
 }
 return best;
};
if(String([0,1,2,3].map(e=>go(5,e)))!=="1,1,1,4")throw "suffix";
~~~

The lower bound is a delay for this witness scheme, not a claim about all common-future joins. In tournament terms the repeated rising labels have a bounded same-side repair budget; the right obstruction is where a named reverse switch can first deviate, rather than how many extra vertices are available to record it.
