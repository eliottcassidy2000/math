# Exact classification of three even Gilbreath XOR seams

The [tetrahedral obstruction](https://github.com/eliottcassidy2000/math/blob/fb7a47fe6dc3b46cb74ddc6664c408f3b858507d/research/weil-selberg-sampling-gilbreath-tetrahedral-block-obstruction.md) is the only way three even seams can fail, at any even width m. In cumulative coordinates the obstruction is exact: the words cannot be lifted to four half-full blocks if and only if all used three-bit profiles have the *same parity* and every one of the four profiles of that parity occurs an odd number of times.

The width-m count of forbidden triples is 4^m/4−2^m, out of 2^(3m−3) triples of even seam masks (m≥2 even). For m=4,6,8 this gives 48,960,16128. Dyadic widths are the exact absolute-difference parity application; the seam theorem itself does not require dyadic width.

## Proof

Replacing seam masks by their successive XORs is a bijection on triples of even masks. Let n(e), n(−e) count a cumulative sign profile and its antipode, with e ranging over the four even-parity profiles written as sign vectors in {±1}³ (their signs have product +1). For the first block let a_e,b_e be the sign imbalances on those two marks. An imbalance z on a profile of size n is feasible exactly when |z|≤n and z≡n mod 2. The means of all four blocks vanish exactly when
```
sum_e (a_e+b_e)=0,     sum_e (a_e−b_e)e=0.
```
The tetrahedral sign vectors sum to zero and have rank three, so every difference a_e−b_e is a single common t.

Evenness of the three masks makes the total count of odd-parity profiles even. The four pair parities n(e)+n(−e) mod 2 are all equal: their mod-two sum is zero since m is even, and their weighted sum by the even three-bit profiles is zero since the three column sums are even and the number of odd profiles is even. The four even profiles form the binary two-plane; the only relation on their homogenized columns is the all-ones relation. Finally the sum of the even-profile counts is also even.

* If each pair parity is even, choose t=0. On even-sized pairs set a=b=0; on the odd-sized pairs set a=b=±1 equally often, possible because the number of those pairs is even.
* If each pair parity is odd, choose t=1. On an even-profile odd-size pair set (a,b)=(1,0), and on an odd-profile odd-size pair set (a,b)=(0,−1). The number of the first kind is 0,2 or 4. At 2 the total already vanishes. At 0 it is −4; any occupied even profile has size at least 2 and its partner odd size at least 1, so replacing (0,−1) there by (2,1) makes the total zero. If no even profile is occupied, every a is zero and each b=−t, so no nonzero odd t can work. At 4 the dual correction replaces (1,0) by (−1,−2) if any odd profile is occupied, and otherwise no t works.

This proves necessity and sufficiency without a search. For the count, fix one parity and apply the four-coordinate parity filter to words using its four profiles. For even m>0, the number with all four counts odd is (2·4^m−8·2^m)/16. Double for the two disjoint parity cases. Each counted word has even masks automatically. Thus an observer that additionally knows whether all cumulative profiles lie in one parity class and, if so, whether they all have odd multiplicity, can decide exact lift existence even as the width grows. This is a finite binary comparison. It does not turn block statistics into control of actual primes or arithmetic Frobenius.

The invariant lifted here is one signed coloring on all named sites, not independent lifts of pairs. It has the same “one common lift” requirement as the [group-fixed balanced-cut comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4c2bf57495d69061047fa050a1cdf3440cee4285/sources/balanced-cut-group-fixed-lift-obstruction.md), but the constraints here are a sharp bounded box and four mean conditions.
