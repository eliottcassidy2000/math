# One-rail Witt erasure without matching search at odd precision

This closes the odd-precision case of the [general one-rail matching reduction](https://github.com/eliottcassidy2000/math/blob/5eeb35a426468f6117aa5212c44f8c32128b3389/research/rh-witt-rail-erasure-resilience-and-one-rail-matching.md). It uses the same (p)-adic conflict graph and does not require a global RH estimate.

Let k=2a−1≥3, M=p^a, D=HM+R with 0≤R<M. A high tap is jM, j=1,...,H. Call its index safe when it has no low neighbor. The safe index set S is:
- all j≤H with p not dividing j;
- additionally H if p divides H and R<p^e, where e=max(1,k+1−min(k,v_p(HM))).
For H=0 the erasure cost is zero.

Let U be the number of safe indices strictly above H/2, s be the smallest such index when it exists, and l be the largest safe index at or below H/2 when it exists. Put ε=1 if l exists and either s does not exist or l+s>H, and ε=0 otherwise. Then
```
E(1) = H − U − ε.
```
This takes a fixed number of arithmetic tests: the count of indices not divisible by p in any interval is a difference of floor divisions, and either boundary nearest safe index requires skipping at most one multiple of p, with the terminal exception checked separately. In particular E(1)=(p+1)H/(2p)+O(1). At precision one, there are no low taps; for H≥1 the separate formula is E(1)=H−floor(H/2)−1.

## Why deleting an unsafe high can never do worse

If p does not divide j, then v_p(jM)=a, so adding any low valuation ≤a−1 cannot create a conflict. If p divides j and j<H, pair jM with the low (H−j−1)M+M/p. It has valuation a−1, its degree sum is at most D, and its partner is distinct from those of all other such highs. If the last high HM has a low neighbor and R≥M/p, instead use (H−j)M+M/p for every unsafe high, including the last. If HM has a low neighbor and R<M/p, choose any such neighbor; its valuation is below a−1, hence it is not used by the other pairs. For HM the smallest permissible low is p^e, giving the safe-index test. Thus every unsafe high can be matched injectively to a conflicting low.

For any one-rail survivor set, replace all its unsafe high taps by their matched low taps: those lows cannot already be present, so cardinality does not decrease, and safe high taps have no low conflict. All remaining low taps may then be included. Hence a maximum one-rail set keeps all lows and uses only safe highs. The proof also gives an erasure certificate rather than merely a count.

Among safe highs, two distinct indices conflict iff their sum is ≤H. All those above H/2 can coexist. Only one below or on H/2 can be added, and the largest candidate there fits with all of the upper group iff l+s>H. If it cannot be added without a deletion, it cannot improve cardinality. This proves the formula. At (p,k,D)=(2,3,80) the safe highs are the ten odd indices and the final index 20; above the midpoint one keeps six, and l+s=9+11=20, so E(1)=20−6=14. The formula was also checked against exhaustive choices of surviving high sets in 876 finite cases (four primes and precisions 3,5,7).

One useful limit of the observation: the one-rail survivor budget follows by exchanging named actuators, not by bounding treewidth or ruling out squares. The same graph can have large-width separators, as the [induced-square note](https://github.com/eliottcassidy2000/math/blob/6cc721807d02c77fb2f66af6f5a1af4b6d99bd6d/research/rh-witt-first-induced-square-and-clique-deletion-width.md) shows. Nor does the matching exchange automatically survive requiring one common routing across several primes.
