# Every binary area deficit at a prescribed exact period

The [full coprime semigroup dictionary](https://github.com/eliottcassidy2000/math/blob/986f7b13e012969e1307e7ecee35de4c465d9e84/research/marked-smith-binary-discriminant-gap-numerical-semigroups.md) has an exact noncoprime counterpart that determines which deficits occur at each **exact period**, without enumerating the words.

Let a marked lightest-prefix binary word have length n and k ones, 0<k<n. Fix a repetition multiplicity h dividing gcd(n,k). Put N=n/h, K=k/h, G=gcd(N,K). Then the available deficits from mechanical area, for words of least period exactly N, are precisely
```
h times every integer from G−1 through ((K−1)(N−K−1)+G−1)/2.
```
Thus at coprime density the deficits fill one interval. At noncoprime density their union over h need not be an interval: at (n,k)=(6,3), the possible deficits are 0,2,3.

## Model with a finite degree-zero group

First work at (N,K) and require a primitive word. Use the group L=Z² / Z(N,K) with elements represented by (j,z), and degree d=Kj−Nz, unchanged by the period relation. For a prefix function S, put (j,z) into its monoid exactly when z≤S_j (extend S periodically with drift K). Superadditivity is closure under addition. The binary constraints are equivalent to including (1,0) and (−1,−1): adding these gives S_(j+1)≥S_j and S_(j+1)≤S_j+1. Their sum is (0,−1), which ensures all vertical fibers are downward rays. The mechanical monoid contains all elements of nonnegative degree, whereas the monoid of the sorted word 0^(N−K)1^K is contained in every legal word, since S_j≥max(0,j−(N−K)). These two containments also keep every vertical fiber nonempty with a finite tip.

Degree zero is the cyclic group of order G. A nonzero degree-zero element in the monoid gives equality of some prefix with the window average at a proper index j, hence forces period j (all same-length windows must equal their average). The converse follows by repeating a proper period. Thus primitivity is equivalent to retaining only the identity at degree zero.

The largest primitive monoid is obtained by removing the G−1 nonidentity elements from degree zero in the mechanical monoid. Closure holds because all other elements have positive degree, and the two binary generators have positive degree K,N−K. Its deficit is G−1. The sorted word is primitive (on the circle it has exactly one 0-to-1 transition) and has the largest deficit. By summing floor(Kj/N), its deficit from mechanical area is ((K−1)(N−K−1)+G−1)/2.

## A gap-free descent fixing the exact period

Start at the largest primitive monoid, and whenever it differs from the sorted-word monoid, remove an element of **smallest degree in their difference**. It has positive degree and cannot be a sum of two nonidentity retained elements: both would have smaller strictly positive degrees and hence already lie in the sorted-word monoid, which is closed. Removing this element therefore leaves a monoid, preserves both binary generators (they are in the sorted-word monoid), and keeps the degree-zero restriction. Exactly one prefix tip decreases by 1: downward closure makes removal of any element below a tip impossible. This walks through every integer deficit in the interval without ever changing the least period. Repeating a primitive block h times repeats its deficit list h times, so scales its deficit by h. Conversely every marked word of the specified least period arises this way.

This proof applies to the binary cyclic order discriminant index, not to the actual Project 11 quotient. An exhaustive check of all binary words through length 15 matched the claimed deficit sets in all 144 density/period buckets. The degree-zero restriction is why merely extrapolating the coprime semigroup distribution would miss real holes.
