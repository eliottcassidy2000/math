# The minimum multiplication-wedge column bank is the prime-power spine

The [first-42 divisor-zeta dictionary](https://github.com/eliottcassidy2000/numerology/blob/46a265188ecf8854df3a4cc3ed9f97152933acd6/papers/hardy-first-42-naturals-proof-atlas.md) compresses the product-zero mask into marked divisor classes. The full matrix has rank τ(n)−2. Recovering the *order* from all rows needs fewer columns, and the exact bank is forced.

Use the paired-address square 1≤a,b≤⌊n/2⌋ before identifying transpose. The row type is g=gcd(a,n) with 1≤g<n; the column threshold is e=n/gcd(b,n), and the output is 1 iff e divides g. Constant-zero columns e=n may be discarded.

**Theorem.** Retain all row types, including the zero row g=1. The unique minimum set of informative threshold types consists of all **proper prime powers** e=p^j<n with j≥1 dividing n. The minimum size is Ω(n) for n with at least two distinct primes, and k−1 for n=p^k (including zero for n prime). Each retained column may be represented by b=n/e. Distinct physical columns with the same threshold are interchangeable only in the clean order test.

**Proof.** For each proper prime power p^j, compare row p^j to row p^(j−1). The only threshold that outputs differently is p^j. Both rows occur at their own addresses b=g because every proper divisor is at most n/2. Thus every listed threshold is forced. Conversely g fails to divide h exactly when v_p(g)>v_p(h) for some prime. Choosing e=p^(v_p(h)+1) gives a retained bit that is 1 in row g and 0 in row h. Row inclusion therefore recovers precisely divisibility. For n=24 the forced thresholds are {2,3,4,8}, four instead of rank six. For n=42 they are {2,3,7}, three instead of rank six; columns at addresses {21,14,6} read the proper-support subsets of the three primes.

## Distinct-column noise budget

To distinguish every pair of distinct row types at Hamming distance at least d, take d columns of **each** forced type. These are necessary by the same adjacent-power witness, and sufficient by the same valuation comparison. Hence the exact fixed size is d times the clean size if that many physical columns exist in every forced type, and is otherwise impossible even with the full marked square.

The capacity for threshold e is φ(e)/2 for e>2 and one for e=2. Indeed b=(n/e)u, with 1≤u≤e/2 and gcd(u,e)=1. Pairing u with e−u splits units equally except for the unique self-opposite unit at e=2. In particular if there is more than one row type, the sharp minimum capacity is max(1,(p_min−1)/2), where p_min is the least prime divisor of n. Thus for n=42 one erasure is fatal to full row-type diagnosis in this binary column model. The pair of row types 1 and 2 differs only at b=21. This does not contradict higher noise budgets for numeric stop counts on a different carrier.

## Removing the zero row

If g=1 is deleted but all other proper divisor rows are still retained, the minimum for non-prime-power n is unchanged: to force the threshold p use rows p and q with q a different prime; only threshold p distinguishes them **in the direction** p-to-q. Other prime powers are forced by their immediately preceding powers as before. For n=p^k the threshold p becomes constant one, and the minimum drops to max(0,k−2). This paragraph concerns **order under inclusion**, not arbitrary Hamming diagnosis with the zero row removed.

The map here preserves row inclusion with named column types. It does not infer prime labels from an unmarked abstract poset, and is not a factorization algorithm on a symbolic input n: writing or querying a whole modular table changes the input model.
