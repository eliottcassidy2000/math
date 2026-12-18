# Two reset coefficients already recover prime gap bins

The [all-log inverse theorem](https://github.com/eliottcassidy2000/math/blob/a5a75de1d8f5c02dff20dce533260197db0cb21d/research/gilbreath-finite-prefix-reset-all-log-orders-stieltjes.md) determines the complete histogram from sufficiently many exact coefficients. When the physical period is fixed, the first two slope-dependent coefficients alone have an exact arithmetic interpretation. They recover the weighted prime-factor register of the integer widths, in particular every prime-width bin above half the gap ceiling. Yet a dyadic trade shows that these two coefficients do not determine the full histogram.

## Exact register

Let n_d count the unit classes with projected gap width d, let b=A/k, and let F=φ(A). The two coefficients from the [finite-prefix expansion](https://github.com/eliottcassidy2000/math/blob/16f9c0abac13e480307f4d56e2e30765a9b1b6d5/research/gilbreath-finite-prefix-reset-all-inverse-log-orders.md) are
```
C = (b/F) Σ_d n_d/d,
J = (b/F) Σ_d (n_d/d) [log(b/d)+γ−1].
```
Hence knowing C,J exactly gives the total weight Σ n_d/d and
```
S = (F/b)(C(log b+γ−1)−J)
  = Σ_d (n_d/d) log d
  = Σ_p V_p log p,     V_p = Σ_d (n_d/d) v_p(d).
```
Distinct prime logarithms are linearly independent over Q: clear denominators, exponentiate, and use unique factorization. Thus the rational register V_p is uniquely determined. Explicitly for a known width ceiling U, use L=lcm(1,…,U). The number exp(L S) is an exact positive integer whose factorization gives L V_p. This is an identifiability result from exact coefficients, not a numerically stable recipe from rounded estimates.

If U/2<p≤U is prime, the only possible width divisible by p is p itself, so **n_p=p V_p**. More generally an allowed support can be peeled: once all but one width contributing to a prime register are known, that last width's count is determined too. Overall, equality of C and J is exactly equality of the rational total weight and every V_p. No unproved assertion about products of prime logarithms is used.

For the four [named packing witnesses](https://github.com/eliottcassidy2000/math/blob/82caef53152449b59a980bb22395b2b40fe455cd/research/heraclitus-gilbreath-periodic-universal-synchronized-reset-guards.md), the projected widths are at most 932. The bins for primes above 466 identify 480, 316, 108 and 106 unit classes' **multiplicities** in the respective histograms (not their residue labels). They occupy 20, 16, 14 and 13 nonempty bins. Width 467 alone occurs 110, 66, 28 and 22 times, respectively.

## Sharp obstruction to reading the whole histogram from two coefficients

On the four widths D,2D,4D,8D compare the two width histograms
```
A: ten at 2D, eight at 8D
B: two at D, sixteen at 4D.
```
Both have 18 entries. Their multiplicity difference is (-2,10,-16,8). Dividing coordinate j by the corresponding width gives (-2,5,-4,1)/D. These four coefficients kill both the constant and linear moments in j, so the histograms agree on C and J and every prime valuation register. The second log moment differs, because (-2)+5x−4x²+x³=(x−1)²(x−2) and the second power moment of its coefficients is -2. Thus the **next** inverse-log term distinguishes them. Taking D=100 places the trade entirely inside the numeric ceiling 932 and even respects even multiplicities. This is a collision of abstract histograms; no claim is made that both arise from legal physical tapes.

More generally let P(x)=(x−1)^r(x−2)=Σ_j c_j x^j. Take the positive and negative parts of the signed counts 2^j c_j at D·2^j. The two histograms have the same mass since P(2)=0. Their width-reciprocal weighted log moments agree through order r−1 and differ at order r: the first r power moments of the c_j vanish, and the order-r moment is P⁽ʳ⁾(1)=−r!. Thus a fixed number of logarithmic orders cannot determine all possible widening dyadic histograms.

The [atlas's periodic alphabet test](https://github.com/eliottcassidy2000/abstract-structures/blob/b31ed421b7d910dcf2a7f77e8bfc9926ba537ee2/abstract-concepts/gilbreath-periodic-hub-optimal-two-word-alphabet.md) separates a leading unmarked rate from marked optional slots. The [signed rounding guard](https://github.com/eliottcassidy2000/math/blob/ad313009ea922144b1802861707dc13112310212/research/weil-gilbreath-widest-gap-exact-one-return-rounding.md) is separately lost by the projected width histogram. The [Catalan transport compression](https://github.com/eliottcassidy2000/math/blob/e5a00387cc9de70c776ce837cde946e6d3cb1a59/research/littlewood-septenary-catalan-transport-basis-adjacent-modular-repair.md) is an analogous integral register with a different carrier, not a transfer to actual prime gaps.

## Census check

In the `price` replay of the [periodic Mertens law](https://github.com/eliottcassidy2000/math/blob/c5cc9602fbeee3c88bc795ef6d604477f7756199/research/gilbreath-periodic-hub-phase-reset-mertens-law.md), return `hist` itself rather than `hist.size`. With the three named tapes there and (29,39,17,31,77,75) as the fourth, run:

```js
function isPrime(p){for(let z=2;z*z<=p;z++)if(!(p%z))return false;return p>1;}
const actual=[...sampleWords,[29,39,17,31,77,75]].map(W=>{
 const H=price(W).hist;
 if(Math.max(...H.keys())!==932)throw Error("ceiling");
 const h=[...H].filter(([d])=>d>466&&isPrime(d));
 return [h.length,h.reduce((s,[,n])=>s+n,0),H.get(467)];
});
if(JSON.stringify(actual)!=="[[20,480,110],[16,316,66],[14,108,28],[13,106,22]]")throw Error("prime bins");
```
