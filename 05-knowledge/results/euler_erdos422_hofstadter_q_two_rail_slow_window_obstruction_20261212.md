# Erdős #422: the two parent addresses obstruct slow windows in Hofstadter Q

First proof step for [Erdős #422](https://www.erdosproblems.com/422), using the exact positive-index [formal statement](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/422.lean). A legal prefix of Q starts at 1,1 and obeys Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)) while both addresses are positive. The question is whether infinitely many values are missed. The results here hold for legal prefixes and do not prove existence or infinite omission unconditionally.

Put D_n=Q(n)−Q(n−1) and keep the addresses marked:
```
a_n=n−Q(n−1),  b_n=a_n+D_(n−1),
a_n−a_(n−1)=1−D_(n−1).
```
Thus the same previous difference controls *two* directions: the separation of the current pair and the advance of its marked left endpoint. Direct comparison of two consecutive recurrence rows, for n>=4, gives three exact transfer identities:
```
(D_(n−2),D_(n−1)) = (1,1) -> D_n=0.
(D_(n−2),D_(n−1)) = (0,0) -> D_n=2 D_(a_n).
(D_(n−2),D_(n−1)) = (1,0) -> D_n=D_(a_n).
```
For the first transition both addresses are unchanged. For the second the parents are coincident in both rows and their address advances by one. For the third the old parents were consecutive (a_n−1,a_n), while the new pair is (a_n,a_n). In the last two cases a_n>=2 because it advanced from a positive address.

## Forced faults in every slow window

Call a run slow if D_n is always zero or one. In a slow window starting at n>=4, three consecutive ones cannot occur. Once two consecutive zeros appear, the remaining differences in that window are all zero: the 00 identity produces an even integer, and the only even allowable output is zero.

In a window without 00, every interior zero has a one on either side. The 10 identity at its next step forces D_(a_n)=1. The consecutive interior zeros are consecutive advances of a_n, because a_n only advances when the immediately previous difference is zero. Three such interior zeros would force three consecutive parent differences equal to one, forbidden globally. Consequently a slow 00-free window has at most two interior zeros and at most two boundary zeros, with no run of three ones. Its length is at most ten: if it has both boundary zeros there are at most three separating blocks of ones, each of length at most two; if one or both boundaries are ones the bound is no larger.

A level plateau has an independent 2-adic budget. If Q is constantly c on indices [L,R] with R−L+1>=3, then for n=L+2,...,R the recurrence reads c=2Q(n−c). Consequently c is even and Q is constantly c/2 on a positive interval two sites shorter. Iterate until the value is odd. A plateau of height c has at most 2 v_2(c)+2 terms. This is the same kind of exact-address control as the Collatz branch budget, but here the legal operation halves the *value* and costs exactly two sites of plateau length.

Combining them, on a legal prefix up to N any slow window starting at n>=4 has length at most 11+2 floor(log_2 N): take the initial 00-free part of length at most ten, then the constant plateau of at most 2v_2(c)+1 zero differences. The trailing plateau's height is <=N by legality (it occurs before the last index). In particular, if Q is global, there are Omega(N/log N) indices up to N at which D_n is negative or exceeds one. Also, an eventually nondecreasing global solution would miss infinitely many integers: the forced faults would be jumps of size at least two and after a monotone tail such skipped values cannot be recovered except in the finite prefix.

The unresolved issue is precisely the repair: a nonmonotone trajectory can revisit a skipped value. As a metagraph problem the two parent rails certify local faults, but proving infinite omissions needs a global constraint on the later crossings that can fill those gaps. A useful next test is to keep a marked skipped interval and compare the first downward crossing against the same a_n,b_n pair; averaging the two rails would erase the 10 versus 00 distinction.
