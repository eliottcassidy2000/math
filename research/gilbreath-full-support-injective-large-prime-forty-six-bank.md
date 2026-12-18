# Large-prime marked support recovers the normalized drift residue exactly

[Euler’s bounded full-report bank](https://github.com/eliottcassidy2000/math/blob/ef8fea4e86b172a7c1c50b76f0f42f06b2079c11/research/gilbreath-height18-full-support-report-one-lie-bank.md) uses certified disjoint agreement fibers. There is also a uniform theorem, with no enumeration of drift candidates. For each prime p>18000, the map from D in F_p to its marked admissible-start set is injective in the depth-six mask-23/232 chart. Thus *one full named report at any p>18000 is exactly a read of D mod p*, even at residues with a collision among the five shifts. It does not assert sufficiency of a cardinality-only report or an unmarked translation class.

Let A(D) be the set of five shifts
```
{0, −7−8D, −12−16D, −15−24D, −16−16D}.
```
First the map D→A(D) is injective for p>18000. When all five entries are distinct the sum −50−64D recovers D. Any colliding D has form q/8 with q in the first column below (solve the ten affine equalities; the one parallel pair has intercept difference 4). The second column lists 8A(D):
```
−9   0,16,48,96
−8   0,8,32,72
−7   −16,0,16,48
−6   −32,−8,0,24
−5   −48,−16,0
−4   −64,−32,−24,0
−3   −80,−48,−32,0
 1   −144,−112,−64,0
```
The entries remain distinct and the sets remain pairwise distinct modulo p. A collision chart has at most four entries, so it cannot coincide with a noncollision chart.

For distinct shift sets A,B, exchange them if necessary and take β∈B\A. Prescribe χ(x+a)=−1 for all a∈A and χ(x+β)=+1. Expanding the signed indicator product over at most six distinct shifts and applying the [multiplicative Weil bound](https://fanchung.ucsd.edu/wp/sum.pdf) gives at least p−129√p before excluding zero inputs. Those inputs cost at most 6·2^5=192. This is strictly positive for p>18000. An accepted x for A is therefore rejected for B. This gives injectivity of the full named support.

**A deterministic CRT distance bound.** At initial height 18, let h₀ be a designated target drift with a specified mask, and suppose the candidate h and h₀ are both positive and at most H. At sampled primes not dividing h·h₀, a support match is equivalent to the congruence of the signed drifts, i.e. p | (s h−s₀ h₀) with s,s₀ in {+1,−1}. Smoothness guarantees the invertibility condition at our selected p. For a rival the signed difference is nonzero and has magnitude at most 2H. Consequently if the product of the m smallest sampled primes is >2H, every rival agrees on at most m−1 sampled reports. The fixed bank corrects t wrong whole-set reports and e flagged erasures as soon as N≥2t+e+m. This works without random-prime models or an exhaustive drift search. In particular if any two primes have product >2H the price is 2t+e+2 as long as enough distinct such primes are used. This theorem concerns the wheel verifier, not prime-run occurrence or the actual-prime Gilbreath conjecture.

## A 46-prime sharp bank through 4096

The smaller range has an exactly verified stronger construction than the uniform bound gives. The following 46 full reports have pairwise disjoint agreement fibers after removing the winner:
```
2113, 2371, 2551, 2621, 2777, 2797, 2903, 2963, 3011, 3067, 3217, 3251, 3299, 3323, 3407, 3461, 3491, 3517, 3527, 3533, 3593, 3613, 3659, 3709, 3719, 3727, 3733, 3739, 3767, 3803, 3851, 3853, 3863, 3911, 3929, 3931, 3943, 3989, 4001, 4007, 4021, 4049, 4057, 4073, 4079, 4093
```
To replay, reuse chart, maskReport, and win from the [two-support note](https://github.com/eliottcassidy2000/math/blob/58e3cf689423cff35a0363acd6513f80a347151a/research/gilbreath-height18-two-supports-four-marked-bits.md) and execute:
```js
const P=[2113,2371,2551,2621,2777,2797,2903,2963,3011,3067,3217,3251,3299,3323,3407,3461,3491,3517,3527,3533,3593,3613,3659,3709,3719,3727,3733,3739,3767,3803,3851,3853,3863,3911,3929,3931,3943,3989,4001,4007,4021,4049,4057,4073,4079,4093], seen=new Set();
for(const p of P){
 const R=maskReport(p);
 if(!R.delete(win))throw Error('winner '+p);
 for(const z of R){if(seen.has(z))throw Error('shared rival '+z);seen.add(z);}
}
```
Here maskReport asserts that exact winning support matches only the winning residue at each named prime. Every prime through 4096 nevertheless has at least one rival matching it, by the linked one-report lower bound.

Therefore the sharp fixed budget is 2t+e+2 for every 2t+e≤44. The same expression is the sharp adaptive budget with repeatable reports for t≤44 and any e: the clean multicover B(t+1)=t+2 follows from the disjoint bank and the single-prime rival lower bound. Applying the [singleton verification theorem](https://github.com/eliottcassidy2000/math/blob/79775b78b7478fdcda1b9d63d25ac763d76136fe/research/singleton-target-adaptive-multicover-errors-erasures.md) gives B(t+1)+t+e; the adversary can report the actual rival's set, so the binary match/no-match argument still applies to full alphabet reports. No maximum-clique claim is made.
