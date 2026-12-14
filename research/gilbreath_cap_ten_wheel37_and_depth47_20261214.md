# The cap-ten maximal window comes from one word and three deletions

A cap-ten window has consecutive odd primes with every physical gap ≤10. Divide offsets by 2 so gaps are at most 5. The [75-site result](https://github.com/eliottcassidy2000/math/commit/9039ef50ee8ac4d08151b8f1f779841e4d5137ac) can be proved with screens only through **37**, and 37 is the smallest largest screening prime for this conclusion using an initial interval of primes. Moreover the three maximum shapes are not unrelated: they are the same 76-site parent with a deletion at half-offset **106, 120, or 213**, up to translation and reversal. The physical span is 450 in all cases.

## A short sieve with a single last decision

Keep offset components joined across gaps at most 5, beginning with wheel units for 3 through 19. A CRT translation makes one omitted residue per prime zero, so every admissible offset set lies in a wheel component. For every further screened prime subdivide any saturated component by deleting one residue class, then break at gaps greater than 5. These operations preserve every possible admissible subset; keeping only sizes ≥75 is safe. If a component already misses a residue, its subsets automatically pass that prime. Normalize translations and reversals after each split.

The complete component-size trace at the size-75 threshold is:
```
end of wheel     component sizes
     19          84,84,77,77,76,76
     23          79
     29          77
     31          76,75
     37          75,75,75
```
This is the sequential ascending-prime schedule, not a branch-optimal ordering. Both components at 31 saturate 37. The 75-site component therefore cannot survive the next screen; any 75-site survivor must remove exactly one site from the 76-site component. Its normalized half-offsets are:
```
0,1,3,6,7,10,12,13,15,16,21,22,27,31,36,40,43,48,51,55,58,61,66,70,72,73,75,78,82,87,91,93,97,100,103,105,106,108,112,117,120,121,126,127,132,133,135,136,138,142,145,148,153,156,160,163,168,171,175,177,178,183,187,190,192,196,201,205,208,210,211,213,216,220,222,225
```
Among the residues that occur only once modulo 37, only deleting 106, 120, or 213 joins their neighbors with gap ≤5. The neighbor pairs are (105,108), (117,121), and (211,216). All three surviving words pass the remaining prime screens through 73 by direct residue counts; larger primes are automatic by cardinality. The 76-site parent itself passes every prime through 31, proving minimality of the initial cutoff. Its only failed screens among all primes are 37 and 41: 41 can replace 37 **for capacity** but then five, rather than three, 75-site components survive. Do not infer that 37 is mandatory in every noninitial choice of screens.

For actual primes above 37 all these screens apply. The early-start exceptions cannot be long: the odd-prime run beginning at 3 stops at 113 before the gap to 127 and contains only 29 primes, so every start at most 37 lies in that shorter initial run. Realization of a 75-site shape by actual primes remains conditional on Dickson with separate congruence guards for the skipped sites, as in the cited 75-site result.

## Independent binary cooling improvement

The previous [binary cooling proof and replay](https://github.com/eliottcassidy2000/math/commit/7f2d0da27f6188fa7528571b9f89811676d634dc) use the depth-31 height-two bound and the exact endpoint ancestry lemma. For a depth-47 height-two apex, each depth-31 ancestor is even. The all-odd 31st Pascal row then gives equal parity for half-offsets 32 sites apart. The 49-site case of the paired path replay checks **252,612 presentations**, with zero height-two apex. At the next smaller size, the 48-site case has **363,096 presentations** and again no height-two apex. Thus every actual cap-ten window is binary at depth **46** onward. This is an upper bound, not an optimality claim.

To replay the binary part, keep the quoted proof's definitions of sieve and pairScan (same screens through 41). Replace its last test by:
```js
for (const [n,count] of [[49,252612],[48,363096]]) {
  const out=pairScan(sieve(n).cs,n);
  if(out[1]!==count || out[2]!==0) throw Error(JSON.stringify(out));
}
```
The start ≤41 cases all lie in the initial 29-prime run. Once all cells at depth 46 are binary, later differences are binary. At depth 47 one may also verify this via the two endpoints of the row-31 ancestry line: dividing its even heights by two gives a binary row; 16 iterations of absolute differences then read the XOR of just the endpoints by the Pascal identity at a power of two. This is a bounded-window result and does not prove anything about the left wall of the unrestricted Gilbreath array.

## Sharpness at depth 45: exactly two admissible words up to reversal

The next scan, with 47 sites, visits **559,632 presentations** and finds exactly four oriented hot words, in two reversal pairs. Below are representatives, written as half-gaps rather than normalized gaps. Both span 292 physically, and both have height two at depth 45.
```
5 1 2 3 4 3 2 1 5 1 5 4 5 1 5 1 5 4 5 1 5 4 5 4 5 4 3 3 2 4 3 5 3 3 4 3 2 1 2 3 1 5 1 2 1 5
5 1 2 3 4 3 2 1 5 1 5 4 5 1 5 1 5 4 5 1 5 4 5 4 5 4 3 3 2 4 5 3 3 3 4 3 2 1 2 3 1 5 1 2 1 5
```
Re-run the linked pairScan with sieve(47).cs and n=47. Assert 559632 presentations and four distinct hot words, then compare the returned four words with the above two and their reversals. The actual absolute-difference operation (subtract one from each half-gap before starting) verifies their apex independently. To check full admissibility, form all 47 cumulative half-offsets and test the odd primes through 47; the numbers of **omitted** classes at (3,5,7,11,13,17,19,23,29,31,37,41,43,47) are
```
1 1 1 1 1 1 1 1 2 2 5 11 8 14
1 1 1 1 1 1 1 1 2 3 4 10 8 13
```
All subsequent primes are automatic. Therefore depth 46 is the exact universal binary cutoff in the **admissible-window model**. Dickson's conjecture, with separate CRT guards for each skipped interior position, would also make it the exact cutoff for actual prime windows; we have not exhibited actual occurrences of either depth-45 word. This is not a claim about unrestricted Gilbreath.
