# Sign-erased wheel reports: exact heights for three and four compatible amplitudes

Extend the [first pair collision](https://github.com/eliottcassidy2000/math/blob/1f3391ac0380401716714f8234e2a53b0c40dece/research/gilbreath-four-phase-crt-sign-erasure-sharp-height.md). The list-size threshold H_j is the least H for which one report is compatible with at least j positive amplitudes at most H. All amplitudes are units at the informed odd primes. We count possible amplitudes, not starting points or actual prime occurrences.

## Two odd primes with both signs erased

Take p<q and M=pq, with no outside unit condition. Each report supplies four distinct CRT classes with representatives x<y<M−y<M−x, where x,y<M/2. For j=1,2,3,4 the exact thresholds are
```
1,   (p+q)/2,   (M+1)/2,   (M+2p+q)/2.
```
The second is the balanced factor split. A third representative is always above M/2, and this is sharp: choose the sign class containing (M−1)/2 so that y takes its largest possible value.

To minimize the fourth representative, maximize x. Transform the two lower-half representatives to the positive odd values u=M−2y<v=M−2x; they have the same sign report as each other, and the fourth original representative is (M+v)/2. In any odd pair with equal reports write v−u=2Ar and v+u=2Bs, where AB=M and r,s positive of opposite parity. Then v≥A+B+min(A,B). The best split assigns 2 to the smaller prime and 1 to the larger: v=2p+q, u=|q−2p|. These are distinct positive units (q is odd), and v<M. This also constructs an attaining full list. For M=143 one full list at the earliest unfiltered height is {54,67,76,89}; the earliest triple height is 72 instead of the first pair height 12.

With one signed and one sign-erased prime each report has two representatives per M, the first triple height is M+1, and the fourth is M+H_2 for that mixed report system. With both signed H_j=1+(j−1)M. Generally if there are s sign-erased primes, each report has 2^s unit representatives per period M, and H_(j+2^s)=H_j+M. Adding coprimality to L with gcd(L,M)=1 makes the common period LM with 2^s φ(L) representatives per report. The same order-statistic shift then holds with those replacements; no symmetry between representatives and their complements is assumed under the filter.

## Filtered by 3 and 5, at the 11/13 wheel transition

For four-phase amplitudes retain the source's extra condition gcd(d,15)=1. Direct residue decoding now gives:

| Vertex count | Signed primes | First pair height | First triple height | First quadruple height |
|---:|---|---:|---:|---:|
| 25 | 11 | 49 | 166 | 244 |
| 26 | neither | 47 | 79 | 127 |
| 27 | 13 | 47 | 151 | 256 |
| 28 | 11 and 13 | 151 | 436 | 586 |

At 26 vertices the first triple is {53,64,79}, and the first quadruple is {16,49,94,127}. The newly signed 13 at 27 vertices leaves the first pair {8,47} unchanged but nearly doubles the triple height: the first triple there is {8,47,151}. The first quadruple becomes {74,113,217,256}. Thus the effect of the extra vertex is invisible if tested only at the first pair collision. These thresholds count unit amplitudes compatible with the *same* report, not multiple separate pair collisions.

Exact replay: for each signed subset S of {11,13}, scan d=1,…,586 with gcd(d,3·5·11·13)=1. Use key (d if p∈S else d²) mod p at each of the two primes. Append d to its key list and record the first time a list has sizes 2, 3, 4. All thresholds lie within the stated scan. The period law permits higher list sizes without extending the scan over all amplitudes.
