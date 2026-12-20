# A Gilbreath append interval can lose all but logarithmically many gaps in one more step

[Littlewood's finite prime check](https://github.com/eliottcassidy2000/math/blob/1ce0ae708a491a135ae47ae9de2bc758a729dd03/research/littlewood-gilbreath-full-append-interval-through-30-million.md) verifies both the appendix gap and the absence of holes among neighboring hypothetical gaps through 30 million. However, a hole-free interval for the current prefix alone need not propagate. A simple positive synthetic prefix has a full interval of **2^n+1** legal next gaps, but exactly **n+2** of them leave the enlarged prefix with a hole-free interval of its own. Every previous prefix in this family had leading half-gap apex one and its own full append interval.

Use the half-gap array after the special initial prime-2 entry, and call an appended gap legal if the new half-gap apex is 0 or 1. Start with half-gaps 1,2,4,…,2^(n−1). The rightmost column (c_n) consists of 2^(n−1),…,1: taking a difference moves one place back in this geometric row. Its sums are (2^n-1), and the no-hole condition c_j≤1+Σ_(i>j)c_i holds with equality at every entry. Thus its legal next gaps are exactly the integers 0,…,2^n. For actual strictly positive gaps simply delete 0 from the counts. In this synthetic family the corresponding odd labels need not be prime.

For a gap g in that interval the next column is the trace (d_0=g, d_{j+1}=|d_j-(c_n)_j|). Let A_n be the gaps for which this trace also satisfies the no-hole condition for a further append. Set A_0={0,1}. Then
```
A_n = {2^(n−1)−x : x in A_(n−1)} ∪ {2^n}.
```
For example A_4={0,4,5,6,8,16}. The cardinality claim follows. This is a two-append statement about a bounded difference triangle, not a statement about which gaps are realized by primes.

## Inductive proof

Let H_n(g)=1+sum of the trace (d) on (c_n). The useful extra invariants are:
- H_n(0)=2^n and H_n(2^n)=2^(n+1);
- for g∈A_n other than 2^n, H_n(g)≤2^n;
- for g∈A_n, H_n(g)≥2g, which is just the no-hole test at its first entry.

The base n=0 has trace (g) and all three assertions. Put m=2^(n−1). After the first fold, the remaining trace is exactly the trace on c_(n−1) started at x=|g−m|. Hence the full trace is hole-free iff x∈A_(n−1) and g≤H_(n−1)(x). Every lower choice g=m−x works: if x<m, the previous invariants together with the recurrence construction give the following stronger bound (H_{n-1}(x)≥m-x); the same bound trivially holds at x=m. To establish this stronger invariant in the same induction, note that on an accepted lower choice,
```
H_n(m−x)=(m−x)+H_(n−1)(x) ≥ m+x = 2m−(m−x)
```
by H_(n−1)(x)≥2x. It holds directly at the two base values and at the endpoint g=2m.

For an upper choice g=m+x with 0<x<m, the previous upper bound H_(n−1)(x)≤m excludes it. The degenerate x=0 gives the same middle choice m; x=m gives the upper endpoint 2m. On accepted lower choices with x<m the new upper bound is (m−x)+m≤2m; if x=m its new head is zero and H_n(0)=H_(n−1)(m)=2m. The upper endpoint contributes H_n(2m)=2m+H_(n−1)(m)=4m. This closes the induction.

The example separates an exact one-append certificate from a mechanism that stays valid across new appends. The large cap is only a current-state calculation. Any proof attempting to propagate the stronger prime no-hole property needs a constraint on the true successor, not just its membership in the current interval.
