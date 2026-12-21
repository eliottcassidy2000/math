# Prime cap witnesses under missing interior checks

[Kaczynski's arithmetic witness cover](https://github.com/eliottcassidy2000/math/blob/9c77e7de03a911d4fbbb2e05d23a95b8d8b241bb/research/gilbreath-aligned-variable-height-cap-prime-witness-cover-million.md) certifies a finite gap cap by linking verified prime witnesses, without needing them to be consecutive. This note prices protection against unavailable witness checks. The endpoints are trusted and are never deleted. This protects only the cap witness list, not the separate raw parity or height observations.

## Exact optimum with up to e missing interior witnesses

Let A be the sorted finite ordered set of all allowed witness locations in a segment with endpoints s,t in A. Let D be the maximum full gap that the chain should certify. An interior sublist remains a valid chain after every deletion of at most e selected interior witnesses iff all windows
```
(x, x+D],  x in A, x+D<t,
```
contain at least e+1 selected internal locations. Necessity: if such a window contains at most e selected positions, delete them; its remaining surrounding witnesses have gap greater than D. Sufficiency: any failed chain has a surviving left endpoint x in A and a right witness beyond x+D. This would require deleting all e+1 selected locations of its window, impossible. This also explains why windows that already contain the trusted right endpoint impose no demand.

Scan the windows in order of increasing right endpoint. When the next window lacks its quota, add just enough of its rightmost unselected allowed sites to reach it. If there are too few such sites, no robust sublist exists. The greedy sublist is of minimum cardinality. For the exchange, extend the greedy positions already selected into an optimum. When the current interval is short of selected sites, the optimum contains the needed number of extras there. Swap these extras for the rightmost available greedy choices, leaving in place any already shared ones. Earlier intervals are already satisfied by the existing greedy subset. For any later interval containing a replaced point, its right endpoint is at least the current right endpoint, and moving the point to the right preserves its membership. Iterate to get an optimum containing the whole greedy choice. This is an interval-demand analogue of the [laminar parity accounting](https://github.com/eliottcassidy2000/math/blob/649852f5c1320673172b8b394bf1bed927a4fa57/research/hardy-gilbreath-laminar-driver-count-and-report-faults.md), but quotas here are ordinary counts in a different physical register.

Feasibility at any requested D can be read from the full allowed list itself. If A=(a_0,...,a_n) in order, the least D is
```
max_i [a_(min(n,i+e+1)) − a_i].
```
These are the largest jumps that deleting at most e interior locations can expose. No subset can improve on using the full list for feasibility. For e=0, this is the ordinary largest gap and the quota algorithm gives the original farthest-reachable cover. Exhaustive comparison with every subset checked 13,797 small ordered-set, bound and deletion-budget cases.

## Applied to the aligned million-gap witness segments

With all true consecutive primes available within each of the original eight trusted segments, the following are the **minimum certifiable half-gap caps** after adverse deletions, not the actual largest single prime gaps:
```
prime segment        original allowed B   e=1    e=2
37957–80603                        36       50     54
80603–168781                       43       57     59
168781–359783                      43       54     71
359783–767029                      57       69     76
767029–1663457                     66       80     89
1663457–3598319                    74       80     99
3598319–7659347                    77       95    104
7659347–16290089                   77      100    111
```
Independently sieved the prime list and reproduced the fault-free 119,743 witnesses, including the right endpoint of each segment and excluding the initial anchor. At the corresponding minimum robust caps, the optimal lists have 189,934 witnesses for one deletion and 252,283 for two, using the same endpoint accounting. Every original cap fails under even one deletion regardless of how many true primes are prelisted. For example in the last segment the ordered primes 8,917,463 and 8,917,663 are two steps apart, forcing full span 200 if the intermediate prime is unavailable as a witness, whereas the original full cap is 154.

This is a limitation of **witness-list deletion protection** for proving caps, not a claim that the true half-gaps reached those larger values. An independent deterministic check of a particular prime can keep it trusted. The larger certified caps were not substituted into the separate Gilbreath height and reset proof, and give no infinite bound on primes.

## Keeping the original caps: lock the vulnerable windows instead

Let some interior witnesses be **trusted**, meaning they cannot count toward the e missing checks. The window condition becomes: a window must contain either one trusted point or at least e+1 selected untrusted witnesses. A window with at most e allowed points therefore needs a trusted point. Conversely, with all allowed points present, protecting one point in each such scarce window is sufficient. Thus the smallest possible number of extra trusted points is the ordinary minimum interval-stabbing number for just the scarce windows. Scan them by right endpoint and choose the rightmost allowed point whenever a window is uncovered. This is the standard same-rightward-exchange argument. With the selected trusted points fixed, the remaining windows retain ordinary demand e+1; the earlier multicover greedy minimizes untrusted points for this fixed choice. It is not a claim that this greedy choice jointly minimizes both objectives.

At the original eight caps, the minimum numbers of extra trusted interior primes by segment are (2,4,27,8,5,8,14,50) for one missing untrusted check, and (23,22,124,49,33,49,106,371) for two: totals **118** and **777**, respectively. With the foregoing greedy trusted choices, the total lists contain 241,511 and 365,203 primes respectively with the same anchor accounting. This is a way to retain the original caps without treating every optional verification as indispensable, at the cost of bigger witness lists. The tagged primes must genuinely have separately trusted checks.
