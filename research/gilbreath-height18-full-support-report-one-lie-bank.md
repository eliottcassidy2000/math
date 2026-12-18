# Fault-tolerant full prime-support reports at the minimum height-18 drift

The [rich report model](https://github.com/eliottcassidy2000/math/blob/58e3cf689423cff35a0363acd6513f80a347151a/research/gilbreath-height18-two-supports-four-marked-bits.md) returns the entire normalized start set at a prime instead of only reporting whether it is empty. On the same bounded set of signed smooth drifts, four distinct full reports at primes **3203, 3209, 3217, 3221** have target-to-rival distance exactly three and hence classify the winning drift with one adversarial full-report error. Any three of the four tolerate one flagged erasure, and any two give clean verification. These fixed budgets are sharp among full reports at primes through 4096.

To see sharpness, every one prime in the permitted range has a rival agreeing even on the winning residue, by the linked census (at 2,3,5 all bounded candidates in the normalization have identical residue behavior). A fixed bank with N distinct reports therefore has a rival at distance at most N−1. Since error/erasure verification requires target-to-rival distance at least 2t+e+1, at least 2t+e+2 reports are necessary; the four-prime bank attains this whenever 2t+e≤2 by restriction. For distance exactly N−1, the linked single-coordinate fact already supplies equality.

Exact replay: take E, win, chart and maskReport from the linked note. For these four primes, maskReport's internal check confirms that equality of full support means equality of the winning discriminant parameter, so no different parameter is silently ignored. The rival fibers are pairwise disjoint:
```js
const ps=[3203,3209,3217,3221], nums=[287,284,289,287];
const seen=new Set();
for(let i=0;i<4;i++){
 const R=maskReport(ps[i]);
 if(!R.delete(win)||R.size!==nums[i])throw Error('fiber size '+ps[i]);
 for(const x of R){if(seen.has(x))throw Error('shared rival '+x);seen.add(x);}
}
```
Full-support faults are counted as corrupting one entire returned set, not a single bit within it. The result is fixed target verification on the bounded smooth-drift candidates, not decoding all drifts or checking an actual prime run.
